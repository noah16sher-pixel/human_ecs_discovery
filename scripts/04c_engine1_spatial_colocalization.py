"""Engine 1C: Verify physical spatial co-localization of ECS Sender and Receiver genes in human spatial transcriptomics (Census)."""

from __future__ import annotations

import pathlib
import sys
import time
from typing import Dict, List

import cellxgene_census
import numpy as np
import pandas as pd
from scipy import sparse, spatial as sp_spatial, stats

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from ecs_manifest import (
    RECEIVER_RECEPTORS,
    SENDER_2AG_SYNTH,
    SENDER_NAE_SYNTH,
    TISSUE_GENERAL_TO_SYSTEM,
)
from ecs_utils import bh_fdr, compute_log1p_cpm
from ecs_census_stream import get_contiguous_runs

ROOT = pathlib.Path(__file__).resolve().parent.parent
E1_DIR = ROOT / "results" / "engine1"
CENSUS_VERSION = "2025-11-08"


def main():
    t0 = time.time()
    sp_genes = sorted(set(SENDER_2AG_SYNTH + SENDER_NAE_SYNTH + RECEIVER_RECEPTORS + ["MGLL", "FAAH", "FAAH2", "ABHD12", "FABP5", "SCP2"]))
    print(f"=== Engine 1C: Human Spatial Co-localization ({len(sp_genes)} genes) ===", flush=True)

    with cellxgene_census.open_soma(census_version=CENSUS_VERSION) as census:
        sp = census["census_spatial_sequencing"]["homo_sapiens"]
        var_df = sp.ms["RNA"].var.read(
            value_filter=f"feature_name in {sp_genes}",
            column_names=["soma_joinid", "feature_name"],
        ).concat().to_pandas()
        vids = sorted(var_df["soma_joinid"].tolist())
        vid_to_gene = dict(zip(var_df["soma_joinid"], var_df["feature_name"]))
        gene_order = [vid_to_gene[v] for v in vids]
        vid_to_col = {v: i for i, v in enumerate(vids)}

        # Read Visium V1 spatial spots (which carry explicit array_row, array_col, in_tissue coordinates in obs)
        obs = sp.obs.read(
            value_filter="is_primary_data == True and in_tissue == True",
            column_names=[
                "soma_joinid", "dataset_id", "donor_id", "assay",
                "tissue_general", "disease", "array_row", "array_col", "raw_sum",
            ],
        ).concat().to_pandas()

        obs["organ_system"] = obs["tissue_general"].map(TISSUE_GENERAL_TO_SYSTEM).fillna("00_regional_developmental")
        obs = obs.dropna(subset=["array_row", "array_col"]).sort_values("soma_joinid").reset_index(drop=True)
        print(f"Loaded {len(obs):,} in-tissue spatial spots across {obs['dataset_id'].nunique()} sections", flush=True)

        # Stream X['raw'] in large contiguous soma_joinid slices (~6-10 reads total instead of 282 separate reads!)
        X_raw = sp.ms["RNA"].X["raw"]
        all_ids = obs["soma_joinid"].to_numpy(dtype=np.int64)
        runs = get_contiguous_runs(all_ids, max_gap=40_000, max_span=150_000)
        print(f"Streaming {len(obs):,} spots via {len(runs)} contiguous SOMA slices...", flush=True)

        expr_full = np.zeros((len(obs), len(vids)), dtype=np.float32)
        for r_idx, (s_id, e_id) in enumerate(runs, 1):
            lo = int(np.searchsorted(all_ids, s_id, side="left"))
            hi = int(np.searchsorted(all_ids, e_id, side="right"))
            sub_ids = all_ids[lo:hi]
            n_sub = len(sub_ids)
            if n_sub == 0:
                continue
            row_c, col_c, val_c = [], [], []
            for tbl in X_raw.read(coords=(slice(int(s_id), int(e_id)), vids)).tables():
                d0 = tbl["soma_dim_0"].to_numpy()
                d1 = tbl["soma_dim_1"].to_numpy()
                vals = tbl["soma_data"].to_numpy()
                pos = np.searchsorted(sub_ids, d0)
                valid = (pos < n_sub) & (sub_ids[np.minimum(pos, n_sub - 1)] == d0)
                if not np.any(valid):
                    continue
                row_c.append(pos[valid])
                vd1 = d1[valid]
                col_c.append(np.fromiter((vid_to_col[int(x)] for x in vd1), dtype=np.int32, count=len(vd1)))
                val_c.append(vals[valid])
            if row_c:
                mat = sparse.csr_matrix(
                    (np.concatenate(val_c).astype(np.float64), (np.concatenate(row_c), np.concatenate(col_c))),
                    shape=(n_sub, len(vids)),
                )
                expr_full[lo:hi, :] = compute_log1p_cpm(mat, obs["raw_sum"].iloc[lo:hi].to_numpy()).astype(np.float32)
            print(f"  spatial slice {r_idx}/{len(runs)} ({time.time()-t0:.1f}s)", flush=True)

        results = []
        rng = np.random.default_rng(2026)

        for ds_id, ds_obs in obs.groupby("dataset_id", observed=True):
            n_sub = len(ds_obs)
            if n_sub < 200:
                continue
            edf = pd.DataFrame(expr_full[ds_obs.index.to_numpy(), :], columns=gene_order)

            # Build spatial neighbor graph (Visium nearest 6 neighbors within distance <= 2.5 grid units)
            coords = ds_obs[["array_row", "array_col"]].to_numpy(dtype=float)
            tree = sp_spatial.cKDTree(coords)
            dists, nbrs = tree.query(coords, k=7, distance_upper_bound=2.5)
            # Construct normalized neighbor adjacency matrix W (excluding self)
            w_rows, w_cols = [], []
            for i in range(n_sub):
                for j_pos in range(1, 7):
                    nbr = nbrs[i, j_pos]
                    if nbr < n_sub and np.isfinite(dists[i, j_pos]):
                        w_rows.append(i)
                        w_cols.append(nbr)
            if len(w_rows) < 100:
                continue
            W = sparse.csr_matrix((np.ones(len(w_rows)), (w_rows, w_cols)), shape=(n_sub, n_sub))
            row_sums = np.asarray(W.sum(axis=1)).ravel()
            row_sums[row_sums == 0] = 1.0
            W = sparse.diags(1.0 / row_sums) @ W

            # Test spatial cross-correlation (bivariate Moran's I-like z-score vs 200 coordinate permutations)
            s_2ag = edf[[g for g in SENDER_2AG_SYNTH if g in edf]].mean(axis=1).to_numpy()
            s_nae = edf[[g for g in SENDER_NAE_SYNTH if g in edf]].mean(axis=1).to_numpy()

            pairs = [
                ("2AG_synth", s_2ag, r) for r in RECEIVER_RECEPTORS if r in edf.columns
            ] + [
                ("NAE_synth", s_nae, r) for r in RECEIVER_RECEPTORS if r in edf.columns
            ]

            organ = str(ds_obs["organ_system"].iloc[0])
            tissue = str(ds_obs["tissue_general"].iloc[0])
            disease = str(ds_obs["disease"].iloc[0])
            donor = str(ds_obs["donor_id"].iloc[0])

            for axis_name, s_vec, rec in pairs:
                r_vec = edf[rec].to_numpy()
                if np.std(s_vec) < 1e-6 or np.std(r_vec) < 1e-6:
                    continue
                s_z = (s_vec - s_vec.mean()) / s_vec.std()
                r_z = (r_vec - r_vec.mean()) / r_vec.std()
                nbr_r = W @ r_z
                obs_stat = float(np.mean(s_z * nbr_r))

                # 200 spatial permutations of spot indices
                perm_stats = np.empty(200, dtype=float)
                for p in range(200):
                    perm_idx = rng.permutation(n_sub)
                    perm_stats[p] = float(np.mean(s_z * nbr_r[perm_idx]))
                perm_std = max(float(np.std(perm_stats)), 1e-6)
                z_perm = (obs_stat - float(np.mean(perm_stats))) / perm_std
                p_emp = (1.0 + np.sum(perm_stats >= obs_stat)) / 201.0

                results.append(
                    {
                        "organ_system": organ,
                        "tissue_general": tissue,
                        "dataset_id": str(ds_id),
                        "donor_id": donor,
                        "disease": disease,
                        "n_spots": int(n_sub),
                        "sender_axis": axis_name,
                        "receptor": rec,
                        "bivariate_moran_stat": obs_stat,
                        "spatial_perm_z": float(z_perm),
                        "p_emp": float(p_emp),
                    }
                )
        print(f"Computed {len(results)} spatial section-circuit tests in {time.time()-t0:.1f}s", flush=True)

    sp_df = pd.DataFrame(results)
    if not sp_df.empty:
        sp_df["q_value"] = bh_fdr(sp_df["p_emp"])
        sp_df.to_parquet(E1_DIR / "engine1_spatial_section_tests.parquet", index=False)

        # Aggregate by (organ_system, sender_axis, receptor) across sections
        agg = (
            sp_df.groupby(["organ_system", "sender_axis", "receptor"], as_index=False)
            .agg(
                n_sections=("dataset_id", "nunique"),
                n_donors=("donor_id", "nunique"),
                mean_spatial_z=("spatial_perm_z", "mean"),
                frac_positive_z=("spatial_perm_z", lambda x: float(np.mean(x > 0))),
                min_p=("p_emp", "min"),
            )
            .sort_values("mean_spatial_z", ascending=False)
        )
        agg.to_csv(E1_DIR / "engine1_spatial_organ_summary.csv", index=False)
        print("\nTop spatially co-localized Sender-Receiver axes:")
        print(agg.head(25).to_string(index=False))


if __name__ == "__main__":
    main()
