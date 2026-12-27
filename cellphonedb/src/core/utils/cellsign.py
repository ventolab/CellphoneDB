import re
from typing import Tuple
import pandas as pd
import numpy as np


def _resolve_partner_key(gene_val, partner_val: str) -> str:
    """Resolve partner lookup key for receptor2tfs.

    Complex partners carry ``np.nan`` (not ``None``/``""``) in ``gene_a``/``gene_b``
    after the left-merge in ``build_results``. Handle both NaN/empty values and
    explicit ``complex:`` prefixes so heteromeric complex receptors are matched.
    """
    partner_str = "" if pd.isna(partner_val) else str(partner_val).strip()
    if partner_str.startswith("complex:"):
        return partner_str.split(":", 1)[1].strip()
    if pd.isna(gene_val) or str(gene_val).strip() == "":
        if ":" in partner_str:
            return partner_str.split(":", 1)[1].strip()
        return partner_str
    return str(gene_val).strip()


def _iter_receptor_tfs(receptor2tfs: dict, partner: str):
    """Yield ``(tf_name, effect)`` pairs for a receptor, supporting both legacy
    ``dict[str, list[str]]`` and signed ``dict[str, list[tuple[str, int]]]``.
    """
    for entry in receptor2tfs.get(partner, ()):
        if isinstance(entry, tuple):
            tf, effect = entry[0], int(entry[1])
        else:
            tf, effect = entry, 1
        yield str(tf).strip(), effect


def get_active_cts_tf_for_interaction(
    partner: str,
    receiver_ct: str,
    receptor2tfs: dict,
    active_tf2cell_types: dict,
) -> list:
    """Return all activating TFs downstream of ``partner`` that are active in ``receiver_ct``.

    Only checks ``receiver_ct`` (preserving sender/receiver orientation) and ignores
    inhibitory receptor->TF links (``Effect == -1``) when matching active TFs.
    """
    matched_tfs = []
    seen = set()
    for tf, effect in _iter_receptor_tfs(receptor2tfs, partner):
        if effect < 0:
            # Inhibitory receptor->TF edge: an *active* TF contradicts receptor activation.
            continue
        if tf in active_tf2cell_types and receiver_ct in active_tf2cell_types[tf]:
            if tf not in seen:
                seen.add(tf)
                matched_tfs.append(tf)
    return matched_tfs


def collect_active_interactions_across_cell_types(
    ct_pair_cols: list,
    significant_relevant_df: pd.DataFrame,
    receptor2tfs: dict,
    active_tf2cell_types: dict,
    separator: str,
    active_interactions_deconvoluted: list,
    active_interactions: pd.DataFrame,
) -> Tuple[pd.DataFrame, list]:
    # Pre-convert active_tf2cell_types values to sets for O(1) membership lookups
    active_tf_sets = {str(tf).strip(): set(map(str, cts)) for tf, cts in active_tf2cell_types.items()}
    # Normalize receptor2tfs keys (strip stray whitespace in curated tables)
    norm_receptor2tfs = {}
    for rec, entries in receptor2tfs.items():
        norm_receptor2tfs.setdefault(str(rec).strip(), []).extend(entries)

    base_cols = ['id_cp_interaction', 'interacting_pair', 'partner_a', 'partner_b', 'gene_a', 'gene_b']
    for col_name in ct_pair_cols:
        ct_parts = col_name.split(separator, 1)
        if len(ct_parts) != 2:
            continue
        # A cell is relevant/significant iff non-NaN AND non-zero (handles both
        # Method 2 significant_means [NaN vs >0] and Method 3 relevant_interactions [0 vs 1]).
        col_vals = significant_relevant_df[col_name]
        valid_mask = col_vals.notna() & (col_vals != 0)
        if not valid_mask.any():
            continue

        for row in significant_relevant_df.loc[valid_mask, base_cols].itertuples(index=False, name=None):
            id_cp_interaction, interacting_pair, partner_a, partner_b, gene_a, gene_b = row
            interaction_active = False
            partners = (
                (_resolve_partner_key(gene_a, partner_a), ct_parts[0]),
                (_resolve_partner_key(gene_b, partner_b), ct_parts[1]),
            )
            for partner_key, receiver_ct in partners:
                if not partner_key:
                    continue
                matched_tfs = get_active_cts_tf_for_interaction(
                    partner_key, receiver_ct, norm_receptor2tfs, active_tf_sets
                )
                if matched_tfs:
                    interaction_active = True
                    for tf in matched_tfs:
                        active_interactions_deconvoluted.append(
                            [id_cp_interaction, interacting_pair, partner_a, partner_b,
                             gene_a, gene_b, tf, col_name, receiver_ct]
                        )
            if interaction_active:
                active_interactions.at[id_cp_interaction, col_name] = 1
    return active_interactions, active_interactions_deconvoluted


def find_active_interactions(
    significant_relevant_df: pd.DataFrame,
    receptor2tfs: dict,
    active_tf2cell_types: dict,
    separator: str,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    if not active_tf2cell_types or significant_relevant_df is None or significant_relevant_df.empty:
        return pd.DataFrame(), pd.DataFrame()

    # Find active interactions by CellSign method:
    # A relevant/significant interaction between cell type A (expressing partner_a) and
    # cell type B (expressing partner_b) is active if partner_a has an activating TF active
    # in cell type A, or partner_b has an activating TF active in cell type B.
    ct_pair_cols = significant_relevant_df.filter(regex=re.escape(separator)).columns.tolist()
    if not ct_pair_cols:
        return pd.DataFrame(), pd.DataFrame()

    active_interactions_deconvoluted = []
    active_interactions = significant_relevant_df.copy()
    active_interactions.set_index('id_cp_interaction', inplace=True)

    # Initialize all pair columns to 0 (int); only confirmed directional CellSign hits become 1.
    for col in ct_pair_cols:
        active_interactions[col] = 0

    active_interactions, active_interactions_deconvoluted = (
        collect_active_interactions_across_cell_types(
            ct_pair_cols,
            significant_relevant_df,
            receptor2tfs,
            active_tf2cell_types,
            separator,
            active_interactions_deconvoluted,
            active_interactions,
        )
    )

    # Keep only interactions with at least one active cell-type pair
    active_interactions = active_interactions.loc[active_interactions[ct_pair_cols].sum(axis=1) > 0].copy()
    active_interactions.reset_index(drop=False, inplace=True)

    if active_interactions_deconvoluted:
        active_interactions_deconvoluted_df = pd.DataFrame(
            data=active_interactions_deconvoluted,
            columns=['id_cp_interaction', 'interacting_pair',
                     'partner_a', 'partner_b', 'gene_a', 'gene_b',
                     'active_TF', 'celltype_pairs', 'active_celltype'],
        )
    else:
        active_interactions_deconvoluted_df = pd.DataFrame()
    return active_interactions, active_interactions_deconvoluted_df
