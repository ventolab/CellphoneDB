"""Opt-in donor-level pseudobulk differential Cell-Cell Communication (CCC) testing.

Eliminates single-cell pseudoreplication when comparing biological conditions (e.g. treated vs.
control, peak vs. baseline) by aggregating each (donor, cell_type) into one biological replicate,
computing heteromer-aware geometric interaction strength ``sqrt(L_donor * R_donor)``, and testing
between conditions via vectorized Welch's two-sample t-test with Benjamini-Hochberg FDR correction.
"""
from __future__ import annotations

from typing import Optional, Union
import numpy as np
import pandas as pd
from scipy import sparse, stats

from cellphonedb.utils import db_utils, file_utils


def _benjamini_hochberg(pvals: np.ndarray) -> np.ndarray:
    n = len(pvals)
    if n == 0:
        return np.array([], dtype=np.float64)
    order = np.argsort(pvals, kind="mergesort")
    ranked = pvals[order].astype(np.float64)
    ranks = np.arange(1, n + 1, dtype=np.float64)
    q = ranked * (n / ranks)
    q = np.minimum.accumulate(q[::-1])[::-1]
    q = np.clip(q, 0.0, 1.0)
    out = np.empty(n, dtype=np.float64)
    out[order] = q
    return out


def call(
    cpdb_file_path: str,
    counts_file_path,
    meta: Union[str, pd.DataFrame],
    condition_key: str,
    donor_key: str,
    group_a: str,
    group_b: str,
    counts_data: str = "hgnc_symbol",
    cell_type_key: str = "cell_type",
    microenvs: Optional[pd.DataFrame] = None,
    min_cells_per_donor_ct: int = 5,
    min_donors_per_group: int = 2,
) -> pd.DataFrame:
    """Run donor-level pseudobulk differential CCC testing between ``group_a`` and ``group_b``."""
    interactions, genes, complex_composition, _, _, _ = db_utils.get_interactions_genes_complex(cpdb_file_path)

    if isinstance(meta, pd.DataFrame):
        obs = meta.copy()
    else:
        obs = file_utils.read_data_table_from_file(meta, index_column_first=False)
    if isinstance(obs.index, pd.RangeIndex):
        cell_col = next((c for c in obs.columns if str(c).lower() == "cell"), obs.columns[0])
        obs = obs.set_index(obs[cell_col].astype(str))
    else:
        obs.index = obs.index.astype(str)

    key_col = counts_data if counts_data in genes.columns else "gene_name"
    key_to_mid = genes.dropna(subset=[key_col]).groupby(key_col)["id_multidata"].first().to_dict()

    if file_utils.is_anndata_type(counts_file_path):
        adata = counts_file_path
        var_names = adata.var_names.astype(str).to_numpy()
        keep_idx = [i for i, g in enumerate(var_names) if g in key_to_mid]
        mids = [int(key_to_mid[var_names[i]]) for i in keep_idx]
        sub = adata[:, keep_idx]
        if getattr(sub, "isbacked", False):
            sub = sub.to_memory()
        X_raw = sub.X
        X_csr = X_raw.tocsr().astype(np.float32, copy=False) if sparse.issparse(X_raw) else sparse.csr_matrix(
            np.asarray(X_raw, dtype=np.float32)
        )
        cell_barcodes = sub.obs_names.astype(str).to_numpy()
    elif isinstance(counts_file_path, pd.DataFrame):
        keep_genes = [g for g in counts_file_path.index.astype(str) if g in key_to_mid]
        mids = [int(key_to_mid[g]) for g in keep_genes]
        sub_df = counts_file_path.loc[keep_genes]
        X_csr = sparse.csr_matrix(np.asarray(sub_df.values, dtype=np.float32).T)
        cell_barcodes = sub_df.columns.astype(str).to_numpy()
    else:
        counts_df, _ = file_utils.read_counts(counts_file_path)
        keep_genes = [g for g in counts_df.index.astype(str) if g in key_to_mid]
        mids = [int(key_to_mid[g]) for g in keep_genes]
        sub_df = counts_df.loc[keep_genes]
        X_csr = sparse.csr_matrix(np.asarray(sub_df.values, dtype=np.float32).T)
        cell_barcodes = sub_df.columns.astype(str).to_numpy()

    if not mids:
        return pd.DataFrame()

    common_cells = [c for c in cell_barcodes if c in obs.index]
    bc_to_pos = {c: i for i, c in enumerate(cell_barcodes)}
    obs_aligned = obs.loc[common_cells].copy()
    obs_aligned[condition_key] = obs_aligned[condition_key].astype(str)
    obs_aligned[donor_key] = obs_aligned[donor_key].astype(str)
    obs_aligned[cell_type_key] = obs_aligned[cell_type_key].astype(str)
    keep_cond = obs_aligned[condition_key].isin([str(group_a), str(group_b)]).to_numpy()
    obs_aligned = obs_aligned.loc[keep_cond].copy()
    row_positions = np.asarray([bc_to_pos[c] for c in obs_aligned.index], dtype=np.int64)
    X_csr = X_csr[row_positions, :]

    unique_mids, inv = np.unique(np.asarray(mids, dtype=np.int64), return_inverse=True)
    if len(unique_mids) < len(mids):
        cnts = np.bincount(inv).astype(np.float32)
        proj = sparse.csc_matrix(
            (1.0 / cnts[inv], (np.arange(len(mids)), inv)),
            shape=(len(mids), len(unique_mids)),
            dtype=np.float32,
        )
        X_csr = (X_csr @ proj).tocsr()
    else:
        X_csr = X_csr[:, np.argsort(mids)].tocsr()

    donor_cond = obs_aligned.groupby(donor_key)[condition_key].first().to_dict()
    donors_a = sorted([d for d, c in donor_cond.items() if c == str(group_a)])
    donors_b = sorted([d for d, c in donor_cond.items() if c == str(group_b)])
    all_donors = donors_a + donors_b
    if len(donors_a) < min_donors_per_group or len(donors_b) < min_donors_per_group:
        return pd.DataFrame()

    donor_to_idx = {d: i for i, d in enumerate(all_donors)}
    idx_a = np.asarray([donor_to_idx[d] for d in donors_a], dtype=np.int32)
    idx_b = np.asarray([donor_to_idx[d] for d in donors_b], dtype=np.int32)

    protein_mid_to_row = {int(mid): i for i, mid in enumerate(unique_mids)}
    cc_in = complex_composition[complex_composition["protein_multidata_id"].isin(protein_mid_to_row)]
    if not cc_in.empty:
        cc_complete = cc_in[
            cc_in.groupby("complex_multidata_id")["protein_multidata_id"].transform("size") >= cc_in["total_protein"]
        ]
    else:
        cc_complete = cc_in

    complex_specs = []
    row_lookup = dict(protein_mid_to_row)
    n_simple = len(unique_mids)
    for cid, grp in cc_complete.groupby("complex_multidata_id"):
        row_lookup[int(cid)] = n_simple + len(complex_specs)
        complex_specs.append(
            np.asarray([protein_mid_to_row[int(p)] for p in grp["protein_multidata_id"].values], dtype=np.int32)
        )

    inter = interactions[
        interactions["multidata_1_id"].isin(row_lookup)
        & interactions["multidata_2_id"].isin(row_lookup)
    ].drop_duplicates(subset=["multidata_1_id", "multidata_2_id"]).reset_index(drop=True)
    if inter.empty:
        return pd.DataFrame()

    g1_idx = np.asarray([row_lookup[int(m)] for m in inter["multidata_1_id"].values], dtype=np.int32)
    g2_idx = np.asarray([row_lookup[int(m)] for m in inter["multidata_2_id"].values], dtype=np.int32)

    cell_types = sorted(obs_aligned[cell_type_key].unique())
    ct_to_idx = {ct: i for i, ct in enumerate(cell_types)}
    n_ct = len(cell_types)
    n_ent = n_simple + len(complex_specs)
    pb_tensor = np.full((len(all_donors), n_ent, n_ct), np.nan, dtype=np.float32)

    for d_name, d_idx in donor_to_idx.items():
        d_mask = obs_aligned[donor_key].values == d_name
        d_cts = obs_aligned.loc[d_mask, cell_type_key].values
        X_d = X_csr[d_mask, :]
        for ct_name, c_idx in ct_to_idx.items():
            c_rows = np.where(d_cts == ct_name)[0]
            if len(c_rows) < min_cells_per_donor_ct:
                continue
            s_mean = np.asarray(X_d[c_rows, :].mean(axis=0)).ravel().astype(np.float32)
            pb_tensor[d_idx, :n_simple, c_idx] = s_mean
            for ci, sub_rows in enumerate(complex_specs):
                pb_tensor[d_idx, n_simple + ci, c_idx] = s_mean[sub_rows].min()

    if microenvs is not None and not microenvs.empty:
        me_ct_col, me_env_col = microenvs.columns[0], microenvs.columns[1]
        pair_set = set()
        for _, grp in microenvs.groupby(me_env_col):
            cts = [str(c) for c in grp[me_ct_col].unique() if str(c) in ct_to_idx]
            for a in cts:
                for b in cts:
                    pair_set.add((a, b))
        pair_tuples = sorted(pair_set)
    else:
        pair_tuples = [(a, b) for a in cell_types for b in cell_types]

    rows_out = []
    eps = 1e-3
    inter_ids = inter["id_cp_interaction"].values
    name1 = inter["gene_name_1"].fillna(inter["name_1"]).astype(str).values if "gene_name_1" in inter.columns else inter["name_1"].astype(str).values
    name2 = inter["gene_name_2"].fillna(inter["name_2"]).astype(str).values if "gene_name_2" in inter.columns else inter["name_2"].astype(str).values
    inter_pairs = np.asarray([f"{a}_{b}" for a, b in zip(name1, name2)])
    inter_cls = inter["classification"].values if "classification" in inter.columns else np.full(len(inter), "")

    for ct_a, ct_b in pair_tuples:
        ia, ib = ct_to_idx[ct_a], ct_to_idx[ct_b]
        score = np.sqrt(np.maximum(pb_tensor[:, g1_idx, ia] * pb_tensor[:, g2_idx, ib], 0.0)).astype(np.float64)
        sa = score[idx_a, :]
        sb = score[idx_b, :]
        fa = np.isfinite(sa)
        fb = np.isfinite(sb)
        na = fa.sum(axis=0).astype(np.float64)
        nb = fb.sum(axis=0).astype(np.float64)
        valid = (na >= min_donors_per_group) & (nb >= min_donors_per_group)
        if not np.any(valid):
            continue

        sa_v, sb_v = sa[:, valid], sb[:, valid]
        na_v, nb_v = na[valid], nb[valid]
        fa_v, fb_v = fa[:, valid], fb[:, valid]

        ma = np.where(fa_v, sa_v, 0.0).sum(axis=0) / na_v
        mb = np.where(fb_v, sb_v, 0.0).sum(axis=0) / nb_v
        va = np.where(fa_v, (sa_v - ma) ** 2, 0.0).sum(axis=0) / np.maximum(na_v - 1.0, 1.0)
        vb = np.where(fb_v, (sb_v - mb) ** 2, 0.0).sum(axis=0) / np.maximum(nb_v - 1.0, 1.0)

        se_a = va / na_v
        se_b = vb / nb_v
        se2 = se_a + se_b
        nz = ((ma > 0) | (mb > 0)) & (se2 > 1e-18)
        if not np.any(nz):
            continue

        k_idx = np.where(valid)[0][nz]
        ma_f, mb_f = ma[nz], mb[nz]
        na_f, nb_f = na_v[nz], nb_v[nz]
        se_a_f, se_b_f, se2_f = se_a[nz], se_b[nz], se2[nz]

        t_stat = (ma_f - mb_f) / np.sqrt(se2_f)
        denom_df = (se_a_f ** 2) / np.maximum(na_f - 1.0, 1.0) + (se_b_f ** 2) / np.maximum(nb_f - 1.0, 1.0)
        df_welch = np.divide(se2_f ** 2, denom_df, out=np.full_like(se2_f, np.nan), where=denom_df > 0)
        p_vals = 2.0 * stats.t.sf(np.abs(t_stat), df_welch)
        lfc = np.log2((ma_f + eps) / (mb_f + eps))

        for pos in np.where(np.isfinite(p_vals))[0]:
            k = int(k_idx[pos])
            rows_out.append({
                "id_cp_interaction": inter_ids[k],
                "interacting_pair": inter_pairs[k],
                "sender": ct_a,
                "receiver": ct_b,
                "classification": inter_cls[k],
                f"mean_{group_a}": round(float(ma_f[pos]), 4),
                f"mean_{group_b}": round(float(mb_f[pos]), 4),
                "log2FC": round(float(lfc[pos]), 4),
                f"n_donors_{group_a}": int(na_f[pos]),
                f"n_donors_{group_b}": int(nb_f[pos]),
                "welch_t": round(float(t_stat[pos]), 4),
                "pvalue": float(p_vals[pos]),
            })

    res = pd.DataFrame(rows_out)
    if not res.empty:
        res["qvalue"] = _benjamini_hochberg(res["pvalue"].to_numpy())
        res = res.sort_values(["qvalue", "pvalue", "log2FC"], ascending=[True, True, False], ignore_index=True)
    return res
