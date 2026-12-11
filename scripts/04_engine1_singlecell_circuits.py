"""Engine 1A: Stream all 11 major human organ systems from CZ CELLxGENE Census 2025-11-08 to donor-celltype pseudobulks."""

from __future__ import annotations

import pathlib
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from typing import List

import cellxgene_census
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from ecs_manifest import MANIFEST_SYMBOLS, NEGATIVE_CONTROL_GENES
from ecs_census_stream import CENSUS_VERSION, load_primary_obs, stream_obs_subset_to_pseudobulk

ROOT = pathlib.Path(__file__).resolve().parent.parent
E1_PB_DIR = ROOT / "results" / "engine1" / "pseudobulk"
E1_PB_DIR.mkdir(parents=True, exist_ok=True)

TARGET_SYSTEMS = [
    "01_nervous",
    "02_digestive",
    "03_respiratory",
    "04_cardiovascular",
    "05_immune",
    "06_urinary",
    "07_reproductive",
    "08_endocrine",
    "09_musculoskeletal",
    "10_integumentary_adipose",
    "11_sensory",
]


def select_organ_obs(obs_sys: pd.DataFrame, max_datasets: int = 18, per_dataset_cap: int = 40_000, max_total_cells: int = 500_000) -> pd.DataFrame:
    """Select dense, donor-rich, disease-diverse dataset slices within one organ system."""
    ds_meta = (
        obs_sys.groupby(["dataset_id", "tissue_general"], observed=True)
        .agg(
            n_cells=("soma_joinid", "size"),
            n_donors=("donor_id", "nunique"),
            n_diseases=("disease", "nunique"),
            has_non_normal=("disease", lambda s: int((s != "normal").any())),
            min_id=("soma_joinid", "min"),
            max_id=("soma_joinid", "max"),
        )
        .reset_index()
    )
    ds_meta["density"] = ds_meta["n_cells"] / (ds_meta["max_id"] - ds_meta["min_id"] + 1)
    # Prefer dense compact contiguous datasets (<=85k cells, density>=0.5) so each dataset streams in 1-2 slices
    dense = ds_meta[(ds_meta["density"] >= 0.5) & (ds_meta["n_cells"] <= 85_000)].copy()
    if len(dense) < 4:
        dense = ds_meta[ds_meta["density"] >= 0.35].copy()
    if dense.empty:
        dense = ds_meta.copy()

    # Balanced selection: top disease-containing datasets + top healthy multi-donor datasets
    dis_ds = dense[dense["has_non_normal"] == 1].sort_values(["n_diseases", "n_donors", "n_cells"], ascending=False)
    norm_ds = dense[dense["has_non_normal"] == 0].sort_values(["n_donors", "n_cells"], ascending=False)

    chosen_pairs = []
    seen_ds = set()
    for df_part, limit in [(dis_ds, max_datasets // 2 + 2), (norm_ds, max_datasets)]:
        for _, r in df_part.iterrows():
            if len(chosen_pairs) >= max_datasets:
                break
            key = (r["dataset_id"], r["tissue_general"])
            if r["dataset_id"] not in seen_ds:
                chosen_pairs.append(key)
                seen_ds.add(r["dataset_id"])
            if len(chosen_pairs) >= limit and df_part is dis_ds:
                break

    # Take contiguous slice per chosen (dataset_id, tissue_general) up to per_dataset_cap (never scatter!)
    parts = []
    cum = 0
    for ds_id, tg in chosen_pairs:
        if cum >= max_total_cells:
            break
        sub = obs_sys[(obs_sys["dataset_id"] == ds_id) & (obs_sys["tissue_general"] == tg)].sort_values("soma_joinid")
        if len(sub) > per_dataset_cap:
            sub = sub.head(per_dataset_cap)
        parts.append(sub)
        cum += len(sub)

    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()


def process_one_organ(organ_system: str) -> str:
    out_path = E1_PB_DIR / f"{organ_system}.parquet"
    if out_path.exists():
        return f"{organ_system}: skipped (already exists)"

    t0 = time.time()
    all_genes = sorted(set(MANIFEST_SYMBOLS + NEGATIVE_CONTROL_GENES))
    obs_all = load_primary_obs()
    obs_sys = obs_all[obs_all["organ_system"] == organ_system].copy()
    del obs_all

    obs_sel = select_organ_obs(obs_sys, max_datasets=12, per_dataset_cap=35_000, max_total_cells=320_000)
    del obs_sys

    if obs_sel.empty:
        return f"{organ_system}: empty selection"

    with cellxgene_census.open_soma(census_version=CENSUS_VERSION) as census:
        pb = stream_obs_subset_to_pseudobulk(census, obs_sel, all_genes, min_cells_per_donor_ct=15, label=organ_system)

    pb.to_parquet(out_path, index=False)
    return f"{organ_system}: {len(pb)} pseudobulks ({pb['dataset_id'].nunique()} datasets, {pb['donor_id'].nunique()} donors) in {time.time()-t0:.1f}s"


def main():
    t0 = time.time()
    pending = [s for s in TARGET_SYSTEMS if not (E1_PB_DIR / f"{s}.parquet").exists()]
    print(f"=== Engine 1A: 11-Organ Sweep ({len(pending)} pending of {len(TARGET_SYSTEMS)}) ===", flush=True)

    with ProcessPoolExecutor(max_workers=4) as pool:
        futs = {pool.submit(process_one_organ, s): s for s in pending}
        for fut in as_completed(futs):
            sys_name = futs[fut]
            try:
                msg = fut.result()
                print(f"[DONE] {msg}", flush=True)
            except Exception as exc:
                print(f"[ERROR] {sys_name}: {exc}", flush=True)
                raise

    # Combine all 11 organ pseudobulks into one master table
    all_pb = pd.concat([pd.read_parquet(E1_PB_DIR / f"{s}.parquet") for s in TARGET_SYSTEMS], ignore_index=True)
    all_pb.to_parquet(ROOT / "results" / "engine1" / "all_11_organs_pseudobulk.parquet", index=False)
    print(f"\nMaster 11-organ pseudobulk saved: {len(all_pb):,} rows in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
