"""Phase 1B: Fast Pilot Organ Benchmark (Liver, Small Intestine, Colon, Brain subset) & Positive/Negative Controls."""

from __future__ import annotations

import json
import pathlib
import sys
import time
from typing import List

import cellxgene_census
import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from ecs_manifest import MANIFEST_SYMBOLS, NEGATIVE_CONTROL_GENES
from ecs_utils import bh_fdr, safe_get_json, safe_post_json
from ecs_census_stream import CENSUS_VERSION, load_primary_obs, stream_obs_subset_to_pseudobulk

ROOT = pathlib.Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
PILOT_DIR = RESULTS / "pilot"
PILOT_DIR.mkdir(parents=True, exist_ok=True)


def select_pilot_obs(obs_df: pd.DataFrame, tissue: str, max_datasets: int = 8, max_cells: int = 350_000) -> pd.DataFrame:
    """Select dense, high-donor, healthy-containing datasets with known cell types for pilot benchmarking."""
    sub = obs_df[
        (obs_df["tissue_general"] == tissue)
        & (obs_df["disease"] == "normal")
        & (obs_df["cell_type"] != "unknown")
    ].copy()
    ds_stats = (
        sub.groupby("dataset_id", observed=True)
        .agg(
            n_cells=("soma_joinid", "size"),
            n_donors=("donor_id", "nunique"),
            n_cts=("cell_type", "nunique"),
            min_id=("soma_joinid", "min"),
            max_id=("soma_joinid", "max"),
        )
        .reset_index()
    )
    ds_stats["density"] = ds_stats["n_cells"] / (ds_stats["max_id"] - ds_stats["min_id"] + 1)
    # Prefer compact dense multi-celltype datasets (<=80k cells, density>=0.8) so every dataset is 1 contiguous slice
    compact = ds_stats[(ds_stats["density"] >= 0.8) & (ds_stats["n_cts"] >= 4) & (ds_stats["n_cells"] <= 80_000)]
    if compact.empty:
        compact = ds_stats[(ds_stats["density"] >= 0.35) & (ds_stats["n_cts"] >= 3)]
    ds_stats = compact.sort_values(["n_donors", "n_cells"], ascending=False)
    chosen = []
    cum = 0
    for _, row in ds_stats.head(max_datasets).iterrows():
        if cum >= max_cells and len(chosen) >= 3:
            break
        chosen.append(row["dataset_id"])
        cum += row["n_cells"]
    out = sub[sub["dataset_id"].isin(chosen)].sort_values("soma_joinid").copy()
    if len(out) > max_cells:
        out = out.head(max_cells)
    return out


def test_celltype_enrichment(pb: pd.DataFrame, celltype_pattern: str, gene: str, healthy_only: bool = True) -> dict:
    """Within-(dataset_id, donor_id) centered one-sample t-test for cell-type enrichment."""
    df = pb[pb["cell_type"] != "unknown"].copy()
    if healthy_only:
        df = df[df["disease"] == "normal"].copy()
    df = df.groupby(["dataset_id", "donor_id", "cell_type"], observed=True, as_index=False)[gene].mean()
    # Keep donors with >=3 distinct cell types so within-donor centering is non-trivial
    ct_cnt = df.groupby(["dataset_id", "donor_id"], observed=True)["cell_type"].transform("nunique")
    df = df[ct_cnt >= 3].copy()
    df["centered"] = df[gene] - df.groupby(["dataset_id", "donor_id"], observed=True)[gene].transform("mean")

    mask = df["cell_type"].astype(str).str.contains(celltype_pattern, case=False, na=False)
    fg = df.loc[mask, gene].dropna().to_numpy()
    bg = df.loc[~mask, gene].dropna().to_numpy()
    # Average centered score per (dataset_id, donor_id) if pattern matches multiple subtypes
    fg_centered = (
        df.loc[mask]
        .groupby(["dataset_id", "donor_id"], observed=True)["centered"]
        .mean()
        .dropna()
        .to_numpy()
    )
    if len(fg_centered) < 3 or np.std(fg_centered) == 0:
        return {"gene": gene, "pattern": celltype_pattern, "n_fg": int(len(fg_centered)), "n_bg": int(len(bg)), "status": "INSUFFICIENT_N"}
    _, p_val = stats.ttest_1samp(fg_centered, 0.0, alternative="greater")
    return {
        "gene": gene,
        "pattern": celltype_pattern,
        "n_fg": int(len(fg_centered)),
        "n_bg": int(len(bg)),
        "mean_fg": float(np.mean(fg)),
        "mean_bg": float(np.mean(bg)),
        "mean_within_donor_delta": float(np.mean(fg_centered)),
        "p_value": float(p_val),
    }


def run_permutation_negative_control(pb: pd.DataFrame, n_perm: int = 500) -> dict:
    rng = np.random.default_rng(12345)
    df = pb[(pb["disease"] == "normal") & (pb["cell_type"] != "unknown")].copy()
    if df.empty or df["cell_type"].nunique() < 3:
        return {"status": "SKIPPED"}
    test_genes = [g for g in MANIFEST_SYMBOLS[:20] if g in df.columns]
    df = df.groupby(["dataset_id", "donor_id", "cell_type"], observed=True, as_index=False)[test_genes].mean()
    ct_cnt = df.groupby(["dataset_id", "donor_id"], observed=True)["cell_type"].transform("nunique")
    df = df[ct_cnt >= 3].copy()
    top_ct = df["cell_type"].value_counts().index[0]

    perm_pvals = []
    for p_idx in range(n_perm):
        shuf = df.groupby(["dataset_id", "donor_id"], observed=True)["cell_type"].transform(
            lambda s: rng.permutation(s.to_numpy())
        )
        g = test_genes[p_idx % len(test_genes)]
        tmp = df[["dataset_id", "donor_id", g]].copy()
        tmp["centered"] = tmp[g] - tmp.groupby(["dataset_id", "donor_id"], observed=True)[g].transform("mean")
        vals = tmp.loc[shuf == top_ct, "centered"].to_numpy()
        if len(vals) >= 5 and np.std(vals) > 0:
            _, pv = stats.ttest_1samp(vals, 0.0, alternative="two-sided")
            perm_pvals.append(pv)

    perm_pvals = np.asarray(perm_pvals)
    qvals = bh_fdr(perm_pvals)
    fp_fdr05 = int(np.sum(qvals < 0.05))
    nominal_lt05 = float(np.mean(perm_pvals < 0.05))
    return {
        "n_permutations": int(len(perm_pvals)),
        "target_cell_type": str(top_ct),
        "false_positives_fdr_0_05": fp_fdr05,
        "nominal_p_lt_0_05_rate": round(nominal_lt05, 4),
        "median_perm_p": round(float(np.median(perm_pvals)), 4),
        "passed": bool(fp_fdr05 == 0 and nominal_lt05 < 0.08),
    }


def main():
    t0 = time.time()
    all_genes = sorted(set(MANIFEST_SYMBOLS + NEGATIVE_CONTROL_GENES))
    print(f"=== Phase 1B Fast Pilot Validation (Census {CENSUS_VERSION}) ===", flush=True)
    # Use cached pilot parquets for liver/small_int/colon if present, and stream healthy brain slice
    p_liver = PILOT_DIR / "pilot_liver_pseudobulk.parquet"
    p_sint = PILOT_DIR / "pilot_small_intestine_pseudobulk.parquet"
    p_colon = PILOT_DIR / "pilot_colon_pseudobulk.parquet"
    p_brain = PILOT_DIR / "pilot_brain_healthy_pseudobulk.parquet"

    if p_liver.exists() and p_sint.exists() and p_colon.exists() and p_brain.exists():
        pb_liver = pd.read_parquet(p_liver)
        pb_sint = pd.read_parquet(p_sint)
        pb_colon = pd.read_parquet(p_colon)
        pb_brain = pd.read_parquet(p_brain)
    else:
        obs_df = load_primary_obs()
        with cellxgene_census.open_soma(census_version=CENSUS_VERSION) as census:
            pb_liver = pd.read_parquet(p_liver) if p_liver.exists() else stream_obs_subset_to_pseudobulk(census, select_pilot_obs(obs_df, "liver", 8, 350_000), all_genes, 15, "pilot_liver")
            pb_sint = pd.read_parquet(p_sint) if p_sint.exists() else stream_obs_subset_to_pseudobulk(census, select_pilot_obs(obs_df, "small intestine", 8, 350_000), all_genes, 15, "pilot_small_int")
            pb_colon = pd.read_parquet(p_colon) if p_colon.exists() else stream_obs_subset_to_pseudobulk(census, select_pilot_obs(obs_df, "colon", 8, 300_000), all_genes, 15, "pilot_colon")
            pb_brain = stream_obs_subset_to_pseudobulk(census, select_pilot_obs(obs_df, "brain", 5, 180_000), all_genes, 15, "pilot_brain_healthy")

        pb_liver.to_parquet(p_liver, index=False)
        pb_sint.to_parquet(p_sint, index=False)
        pb_colon.to_parquet(p_colon, index=False)
        pb_brain.to_parquet(p_brain, index=False)

    pos_controls = [
        {"name": "Brain_Neuron_CNR1", **test_celltype_enrichment(pb_brain, "neuron", "CNR1", healthy_only=True)},
        {"name": "Brain_Neuron_DAGLA", **test_celltype_enrichment(pb_brain, "neuron", "DAGLA", healthy_only=True)},
        {"name": "Brain_Microglia_ABHD12", **test_celltype_enrichment(pb_brain, "microglial", "ABHD12", healthy_only=True)},
        {"name": "Brain_Microglia_DAGLB", **test_celltype_enrichment(pb_brain, "microglial", "DAGLB", healthy_only=True)},
        {"name": "SmallIntestine_Enteroendocrine_GPR119", **test_celltype_enrichment(pb_sint, "enteroendocrine", "GPR119", healthy_only=True)},
        {"name": "SmallIntestine_Enterocyte_FAAH", **test_celltype_enrichment(pb_sint, "enterocyte", "FAAH", healthy_only=True)},
        {"name": "SmallIntestine_Enterocyte_CES2", **test_celltype_enrichment(pb_sint, "enterocyte", "CES2", healthy_only=True)},
        {"name": "Liver_Hepatocyte_FAAH", **test_celltype_enrichment(pb_liver, "hepatocyte", "FAAH", healthy_only=True)},
        {"name": "Liver_Hepatocyte_FAAH2", **test_celltype_enrichment(pb_liver, "hepatocyte", "FAAH2", healthy_only=True)},
        {"name": "Liver_Hepatocyte_CES1", **test_celltype_enrichment(pb_liver, "hepatocyte", "CES1", healthy_only=True)},
        {"name": "Liver_Macrophage_ABHD12", **test_celltype_enrichment(pb_liver, "macrophage|Kupffer", "ABHD12", healthy_only=True)},
        {"name": "Liver_Macrophage_ALOX5", **test_celltype_enrichment(pb_liver, "macrophage|Kupffer", "ALOX5", healthy_only=True)},
    ]

    neg_controls = {
        "Liver_Hepatocyte_HBB_neg": test_celltype_enrichment(pb_liver, "hepatocyte", "HBB", healthy_only=True),
        "Brain_Neuron_HBB_neg": test_celltype_enrichment(pb_brain, "neuron", "HBB", healthy_only=True),
        "Liver_Permutation_Control": run_permutation_negative_control(pb_liver, n_perm=500),
        "Colon_Permutation_Control": run_permutation_negative_control(pb_colon, n_perm=500),
    }

    report = {
        "census_version": CENSUS_VERSION,
        "positive_controls_sc": pos_controls,
        "negative_controls_sc": neg_controls,
        "elapsed_sec": round(time.time() - t0, 2),
    }
    with open(PILOT_DIR / "pilot_validation_report.json", "w") as f:
        json.dump(report, f, indent=2)

    print("\n=== Pilot Positive Controls (scRNA-seq) ===")
    print(pd.DataFrame(pos_controls).to_string(index=False))
    print("\n=== Pilot Negative Controls ===")
    print(json.dumps(neg_controls, indent=2))


if __name__ == "__main__":
    main()
