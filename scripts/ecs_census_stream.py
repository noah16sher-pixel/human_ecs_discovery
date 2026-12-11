"""Fast contiguous TileDB-SOMA streamer using cached primary obs metadata."""

from __future__ import annotations

import pathlib
import time
from typing import Dict, List, Optional, Tuple

import cellxgene_census
import numpy as np
import pandas as pd
import tiledbsoma as soma
from scipy import sparse

ROOT = pathlib.Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
CENSUS_VERSION = "2025-11-08"


def load_primary_obs(columns: Optional[List[str]] = None) -> pd.DataFrame:
    path = RESULTS / "census_primary_obs.parquet"
    if columns is None:
        columns = [
            "soma_joinid",
            "organ_system",
            "tissue_general",
            "dataset_id",
            "donor_id",
            "disease",
            "assay",
            "suspension_type",
            "cell_type",
            "raw_sum",
        ]
    return pd.read_parquet(path, columns=columns)


def get_contiguous_runs(sorted_ids: np.ndarray, max_gap: int = 20_000, max_span: int = 120_000) -> List[Tuple[int, int]]:
    """Split sorted soma_joinids into contiguous [start, end] spans without large gaps."""
    if len(sorted_ids) == 0:
        return []
    runs: List[Tuple[int, int]] = []
    run_start = int(sorted_ids[0])
    prev = int(sorted_ids[0])
    for val in sorted_ids[1:]:
        v = int(val)
        if (v - prev > max_gap) or (v - run_start + 1 > max_span):
            runs.append((run_start, prev))
            run_start = v
        prev = v
    runs.append((run_start, prev))
    return runs


def stream_obs_subset_to_pseudobulk(
    census,
    obs_sub: pd.DataFrame,
    genes: List[str],
    min_cells_per_donor_ct: int = 15,
    label: str = "",
) -> pd.DataFrame:
    """Stream X['raw'] for obs_sub via contiguous soma_joinid slices and aggregate to donor-celltype pseudobulk."""
    if obs_sub.empty:
        return pd.DataFrame()

    t0 = time.time()
    human = census["census_data"]["homo_sapiens"]
    var_df = human.ms["RNA"].var.read(
        value_filter=f"feature_name in {genes}",
        column_names=["soma_joinid", "feature_name"],
    ).concat().to_pandas()

    var_joinids = sorted(var_df["soma_joinid"].tolist())
    vid_to_gene = dict(zip(var_df["soma_joinid"], var_df["feature_name"]))
    gene_order = [vid_to_gene[v] for v in var_joinids]
    vid_to_col = {v: i for i, v in enumerate(var_joinids)}
    n_var = len(var_joinids)

    obs_sub = obs_sub.sort_values("soma_joinid").reset_index(drop=True)
    all_ids = obs_sub["soma_joinid"].to_numpy(dtype=np.int64)
    runs = get_contiguous_runs(all_ids, max_gap=20_000, max_span=50_000)
    print(f"  [{label}] {len(obs_sub):,} cells across {len(runs)} contiguous SOMA slices...", flush=True)

    X_raw = human.ms["RNA"].X["raw"]
    grp_cols = ["organ_system", "tissue_general", "dataset_id", "donor_id", "disease", "assay", "suspension_type", "cell_type"]
    pb_parts = []

    for r_idx, (s_id, e_id) in enumerate(runs, 1):
        # Local obs slice matching [s_id, e_id]
        lo = int(np.searchsorted(all_ids, s_id, side="left"))
        hi = int(np.searchsorted(all_ids, e_id, side="right"))
        sub_obs = obs_sub.iloc[lo:hi].reset_index(drop=True)
        sub_ids = sub_obs["soma_joinid"].to_numpy(dtype=np.int64)
        n_sub = len(sub_ids)
        if n_sub == 0:
            continue

        # Stream X['raw'] for contiguous range [s_id, e_id]
        row_chunks, col_chunks, val_chunks = [], [], []
        for tbl in X_raw.read(coords=(slice(int(s_id), int(e_id)), var_joinids)).tables():
            d0 = tbl["soma_dim_0"].to_numpy()
            d1 = tbl["soma_dim_1"].to_numpy()
            vals = tbl["soma_data"].to_numpy()

            pos = np.searchsorted(sub_ids, d0)
            valid = (pos < n_sub) & (sub_ids[np.minimum(pos, n_sub - 1)] == d0)
            if not np.any(valid):
                continue
            row_chunks.append(pos[valid])
            v_d1 = d1[valid]
            col_chunks.append(np.fromiter((vid_to_col[int(x)] for x in v_d1), dtype=np.int32, count=len(v_d1)))
            val_chunks.append(vals[valid])

        if row_chunks:
            rows = np.concatenate(row_chunks)
            cols = np.concatenate(col_chunks)
            vals = np.concatenate(val_chunks).astype(np.float64)
            mat = sparse.csr_matrix((vals, (rows, cols)), shape=(n_sub, n_var))
            dense = mat.toarray()
        else:
            dense = np.zeros((n_sub, n_var), dtype=np.float64)

        denom = np.maximum(sub_obs["raw_sum"].to_numpy(dtype=np.float64), 1.0)[:, None]
        log_cp10k = np.log1p((dense / denom) * 1e4)
        expr_df = pd.DataFrame(log_cp10k, columns=gene_order)

        # Convert categoricals to strings locally before groupby to avoid empty-category Cartesian blowup
        meta = sub_obs[grp_cols].copy()
        for c in grp_cols:
            meta[c] = meta[c].astype(str)

        joined = pd.concat([meta, expr_df], axis=1)
        g_obj = joined.groupby(grp_cols, sort=False)
        sum_expr = g_obj[gene_order].sum()
        det_cnt = (joined[gene_order] > 0).groupby([joined[c] for c in grp_cols], sort=False).sum()
        det_cnt.columns = [f"{g}__det_cnt" for g in gene_order]
        cell_cnt = g_obj.size().rename("n_cells")
        pb_parts.append(pd.concat([cell_cnt, sum_expr, det_cnt], axis=1).reset_index())

        print(f"    [{label}] slice {r_idx}/{len(runs)} ({time.time()-t0:.1f}s)", flush=True)

    if not pb_parts:
        return pd.DataFrame()

    full = pd.concat(pb_parts, ignore_index=True)
    agg_dict = {"n_cells": "sum"}
    for g in gene_order:
        agg_dict[g] = "sum"
        agg_dict[f"{g}__det_cnt"] = "sum"
    pb = full.groupby(grp_cols, as_index=False).agg(agg_dict)
    pb = pb[pb["n_cells"] >= min_cells_per_donor_ct].copy()

    mean_cols = {g: pb[g] / pb["n_cells"] for g in gene_order}
    det_cols = {f"{g}__det": pb[f"{g}__det_cnt"] / pb["n_cells"] for g in gene_order}
    meta_part = pb[grp_cols + ["n_cells"]].reset_index(drop=True)
    pb = pd.concat([meta_part, pd.DataFrame(mean_cols).reset_index(drop=True), pd.DataFrame(det_cols).reset_index(drop=True)], axis=1)

    print(f"  [{label}] done -> {len(pb):,} pseudobulks in {time.time()-t0:.1f}s", flush=True)
    return pb
