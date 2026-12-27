"""Opt-in statistical modes (geometric, bivariate_z) and donor/compartment-stratified
permutations for CellphoneDB statistical analysis.

All new modes are strictly opt-in (default ``stat_mode="arithmetic"``, ``strata_key=None``
preserves exact CellphoneDB v5 behavior). Uses pure NumPy + SciPy sparse SpMM with
``SeedSequence`` per-iteration RNG, exact ``>=`` tie comparisons, and Phipson-Smyth
``(k + 1) / (B + 1)`` finite-sample p-values.
"""
from __future__ import annotations

from typing import Dict, List, Optional, Tuple
import numpy as np
import pandas as pd
from scipy import sparse

from cellphonedb.src.core.core_logger import core_logger

VALID_STAT_MODES = ("arithmetic", "geometric", "bivariate_z")


def _aggregate_cluster_means(codes: np.ndarray, values: np.ndarray, n_clusters: int) -> np.ndarray:
    """Compute per-cluster mean along axis=1 (genes x cells -> genes x clusters) via sparse SpMM."""
    n_cells = len(codes)
    counts_per_cluster = np.bincount(codes, minlength=n_clusters).astype(np.float32)
    inv_counts = np.divide(
        1.0, counts_per_cluster, out=np.zeros_like(counts_per_cluster), where=counts_per_cluster > 0
    )
    M = sparse.csr_matrix(
        (inv_counts[codes], (np.arange(n_cells, dtype=np.int32), codes)),
        shape=(n_cells, n_clusters),
        dtype=np.float32,
    )
    return np.asarray(values @ M, dtype=np.float32)


def compute_interaction_statistic(
    all_means: np.ndarray,
    gene1_idx: np.ndarray,
    gene2_idx: np.ndarray,
    c1_idx: np.ndarray,
    c2_idx: np.ndarray,
    stat_mode: str = "arithmetic",
) -> np.ndarray:
    """Compute (n_interactions x n_cluster_pairs) test statistic under ``stat_mode``.

    Parameters
    ----------
    stat_mode : {"arithmetic", "geometric", "bivariate_z"}
        - ``"arithmetic"``: legacy ``((x > 0) & (y > 0)) * (x + y) / 2``.
        - ``"geometric"``: ``((x > 0) & (y > 0)) * sqrt(x * y)`` (penalizes one-sided dominance).
        - ``"bivariate_z"``: ``min(z_x, z_y)`` after per-entity z-scoring across cell types
          (masked to ``-inf`` when either partner is 0), requiring joint specificity of both partners.
    """
    if stat_mode not in VALID_STAT_MODES:
        raise ValueError(f"Unsupported stat_mode={stat_mode!r}; expected one of {VALID_STAT_MODES}.")

    x = all_means[gene1_idx[:, None], c1_idx[None, :]]
    y = all_means[gene2_idx[:, None], c2_idx[None, :]]
    pos = (x > 0) & (y > 0)

    if stat_mode == "arithmetic":
        return np.where(pos, (x + y) * np.float32(0.5), np.float32(0.0)).astype(np.float32)

    if stat_mode == "geometric":
        return np.where(pos, np.sqrt(np.maximum(x * y, np.float32(0.0))), np.float32(0.0)).astype(np.float32)

    # bivariate_z: z-score each gene/complex across cell types, then take min(z_L, z_R)
    row_mean = all_means.mean(axis=1, keepdims=True)
    row_std = all_means.std(axis=1, keepdims=True)
    z_mat = np.divide(
        all_means - row_mean,
        row_std,
        out=np.zeros_like(all_means, dtype=np.float32),
        where=row_std > np.float32(1e-12),
    )
    zx = z_mat[gene1_idx[:, None], c1_idx[None, :]]
    zy = z_mat[gene2_idx[:, None], c2_idx[None, :]]
    return np.where(pos, np.minimum(zx, zy), np.float32(-np.inf)).astype(np.float32)


def build_strata_indices(meta: pd.DataFrame, strata_key: str) -> List[np.ndarray]:
    """Return list of integer cell-position index arrays, one per stratum."""
    if strata_key not in meta.columns:
        raise KeyError(
            f"strata_key={strata_key!r} not found in metadata columns {list(meta.columns)}."
        )
    strata_vals = meta[strata_key].astype(str).to_numpy()
    groups: List[np.ndarray] = []
    for s in pd.unique(strata_vals):
        idx = np.where(strata_vals == s)[0].astype(np.int32)
        if len(idx) > 0:
            groups.append(idx)
    return groups


def shuffle_codes_stratified(
    codes: np.ndarray,
    rng: np.random.Generator,
    strata_indices: Optional[List[np.ndarray]] = None,
) -> np.ndarray:
    """Permute cell-type codes either globally or strictly within each stratum."""
    if not strata_indices:
        return rng.permutation(codes)
    out = codes.copy()
    for idx in strata_indices:
        if len(idx) > 1:
            out[idx] = out[rng.permutation(idx)]
    return out


def attach_strata_column(
    meta: pd.DataFrame,
    meta_file_path,
    strata_key: str,
) -> pd.DataFrame:
    """Attach ``strata_key`` column from raw metadata DataFrame or file onto processed ``meta``."""
    if strata_key in meta.columns:
        return meta
    from cellphonedb.utils import file_utils

    raw = meta_file_path if isinstance(meta_file_path, pd.DataFrame) else file_utils.read_data_table_from_file(
        meta_file_path, index_column_first=False
    )
    col_map = {str(c).lower(): c for c in raw.columns}
    target_col = strata_key if strata_key in raw.columns else col_map.get(strata_key.lower())
    if target_col is None:
        raise KeyError(
            f"strata_key={strata_key!r} not found in metadata columns {list(raw.columns)}."
        )

    if raw.index.astype(str).isin(meta.index.astype(str)).any() and not isinstance(raw.index, pd.RangeIndex):
        series = pd.Series(raw[target_col].values, index=raw.index.astype(str))
    else:
        cell_col = col_map.get("cell", raw.columns[0])
        series = pd.Series(raw[target_col].values, index=raw[cell_col].astype(str))

    meta_out = meta.copy()
    meta_out[strata_key] = series.reindex(meta_out.index.astype(str)).to_numpy()
    if meta_out[strata_key].isna().any():
        raise ValueError(f"strata_key={strata_key!r} contains missing values after aligning to meta index.")
    return meta_out


def run_optin_stat_analysis(
    iterations: int,
    meta: pd.DataFrame,
    counts: pd.DataFrame,
    interactions: pd.DataFrame,
    cluster_combinations: np.ndarray,
    complex_to_protein_row_ids: Dict[int, List[int]],
    real_percents_analysis: pd.DataFrame,
    base_result: pd.DataFrame,
    separator: str,
    stat_mode: str = "arithmetic",
    strata_key: Optional[str] = None,
    debug_seed: int = -1,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Run opt-in ``stat_mode`` and/or ``strata_key`` permutation testing.

    Returns
    -------
    stat_df : pd.DataFrame
        Observed interaction statistic matrix (interactions x cluster_pairs).
    pvalues_df : pd.DataFrame
        Finite-sample Phipson-Smyth ``(k + 1) / (B + 1)`` empirical p-values using exact ``>=`` ties.
    """
    if stat_mode not in VALID_STAT_MODES:
        raise ValueError(f"Unsupported stat_mode={stat_mode!r}; expected one of {VALID_STAT_MODES}.")

    cat = meta["cell_type"].astype(str).astype("category")
    cluster_names = list(cat.cat.categories)
    ct_to_col = {name: i for i, name in enumerate(cluster_names)}
    codes = cat.cat.codes.to_numpy(dtype=np.int32)
    n_clusters = len(cluster_names)

    counts_arr = np.asarray(counts.values, dtype=np.float32)
    n_simple = counts_arr.shape[0]
    row_lookup = {mid: idx for idx, mid in enumerate(counts.index)}

    complex_ids = list(complex_to_protein_row_ids.keys())
    complex_specs = []
    for offset, cid in enumerate(complex_ids):
        row_lookup[cid] = n_simple + offset
        complex_specs.append(np.asarray(complex_to_protein_row_ids[cid], dtype=np.int32))

    gene1_idx = np.asarray([row_lookup[mid] for mid in interactions["multidata_1_id"].values], dtype=np.int32)
    gene2_idx = np.asarray([row_lookup[mid] for mid in interactions["multidata_2_id"].values], dtype=np.int32)
    c1_idx = np.asarray([ct_to_col[c] for c in cluster_combinations[:, 0]], dtype=np.int32)
    c2_idx = np.asarray([ct_to_col[c] for c in cluster_combinations[:, 1]], dtype=np.int32)

    def _build_all_means(c_codes: np.ndarray) -> np.ndarray:
        simple = _aggregate_cluster_means(c_codes, counts_arr, n_clusters)
        if not complex_specs:
            return simple
        out = np.empty((n_simple + len(complex_specs), n_clusters), dtype=np.float32)
        out[:n_simple] = simple
        for i_c, sub_rows in enumerate(complex_specs):
            out[n_simple + i_c] = simple[sub_rows].min(axis=0)
        return out

    obs_means = _build_all_means(codes)
    obs_stat = compute_interaction_statistic(obs_means, gene1_idx, gene2_idx, c1_idx, c2_idx, stat_mode=stat_mode)
    pos_mask = (obs_means[gene1_idx[:, None], c1_idx[None, :]] > 0) & (
        obs_means[gene2_idx[:, None], c2_idx[None, :]] > 0
    )
    active_mask = pos_mask & (real_percents_analysis.values > 0)

    strata_indices = build_strata_indices(meta, strata_key) if strata_key else None
    core_logger.info(
        f"[Opt-in Statistical Mode] stat_mode={stat_mode}, strata_key={strata_key} "
        f"({len(strata_indices) if strata_indices else 1} strata), iterations={iterations}"
    )

    master_seed = int(debug_seed) if (debug_seed is not None and debug_seed >= 0) else int(np.random.SeedSequence().entropy)
    exceed = np.zeros(obs_stat.shape, dtype=np.int32)
    for it in range(iterations):
        rng = np.random.default_rng(np.random.SeedSequence([master_seed, int(it)]))
        shuf_codes = shuffle_codes_stratified(codes, rng, strata_indices=strata_indices)
        shuf_means = _build_all_means(shuf_codes)
        shuf_stat = compute_interaction_statistic(shuf_means, gene1_idx, gene2_idx, c1_idx, c2_idx, stat_mode=stat_mode)
        exceed += (shuf_stat >= obs_stat)

    pvals = (exceed.astype(np.float64) + 1.0) / (float(iterations) + 1.0)
    pvals[~active_mask] = 1.0

    stat_df = pd.DataFrame(obs_stat, index=base_result.index, columns=base_result.columns)
    pvals_df = pd.DataFrame(pvals, index=base_result.index, columns=base_result.columns)
    return stat_df, pvals_df
