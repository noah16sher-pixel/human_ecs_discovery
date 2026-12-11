"""Cache primary human obs metadata from CZ CELLxGENE Census 2025-11-08 once and backfill GTEx PLAAT1-5."""

from __future__ import annotations

import pathlib
import sys
import time

import cellxgene_census
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from ecs_manifest import TISSUE_GENERAL_TO_SYSTEM
from ecs_utils import safe_get_json

ROOT = pathlib.Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
CENSUS_VERSION = "2025-11-08"


def cache_obs():
    out_path = RESULTS / "census_primary_obs.parquet"
    if out_path.exists():
        print(f"Already exists: {out_path}")
        return
    t0 = time.time()
    print(f"Streaming primary human obs from Census {CENSUS_VERSION}...")
    with cellxgene_census.open_soma(census_version=CENSUS_VERSION) as census:
        human = census["census_data"]["homo_sapiens"]
        obs_df = human.obs.read(
            value_filter="is_primary_data == True",
            column_names=[
                "soma_joinid",
                "dataset_id",
                "donor_id",
                "assay",
                "suspension_type",
                "disease",
                "tissue",
                "tissue_general",
                "cell_type",
                "sex",
                "raw_sum",
            ],
        ).concat().to_pandas()

    obs_df["organ_system"] = obs_df["tissue_general"].map(TISSUE_GENERAL_TO_SYSTEM).fillna("00_regional_developmental")
    obs_df.to_parquet(out_path, index=False)
    print(f"Saved {len(obs_df):,} primary obs rows to {out_path} in {time.time()-t0:.1f}s")

    # Summarize dataset contiguity in soma_joinid
    ds_spans = (
        obs_df.groupby(["organ_system", "tissue_general", "dataset_id"], observed=True)
        .agg(
            n_cells=("soma_joinid", "size"),
            n_donors=("donor_id", "nunique"),
            min_id=("soma_joinid", "min"),
            max_id=("soma_joinid", "max"),
        )
        .reset_index()
    )
    ds_spans["span_len"] = ds_spans["max_id"] - ds_spans["min_id"] + 1
    ds_spans["density"] = ds_spans["n_cells"] / ds_spans["span_len"]
    ds_spans.to_parquet(RESULTS / "census_dataset_spans.parquet", index=False)
    print(f"Dataset spans saved ({len(ds_spans)} dataset-tissue entries); median density={ds_spans['density'].median():.3f}")


def backfill_gtex_plaat():
    eq_path = RESULTS / "engine2" / "gtex_v8_cis_eqtls.parquet"
    ex_path = RESULTS / "engine2" / "gtex_v8_median_expression.parquet"
    eq_df = pd.read_parquet(eq_path)
    ex_df = pd.read_parquet(ex_path)

    legacy = {
        "PLAAT1": "HRASLS",
        "PLAAT2": "HRASLS2",
        "PLAAT3": "PLA2G16",
        "PLAAT4": "RARRES3",
        "PLAAT5": "HRASLS5",
    }
    new_eq, new_ex = [], []
    for sym, old_sym in legacy.items():
        if sym in set(eq_df["symbol"]):
            continue
        gref = safe_get_json(
            "https://gtexportal.org/api/v2/reference/gene",
            params={"geneId": old_sym, "gencodeVersion": "v26", "genomeBuild": "GRCh38/hg38"},
        )
        glist = gref.get("data") or []
        if not glist:
            print(f"GTEx backfill still missing: {sym} ({old_sym})")
            continue
        gid = glist[0]["gencodeId"]
        eqs = safe_get_json(
            "https://gtexportal.org/api/v2/association/singleTissueEqtl",
            params={"gencodeId": gid, "datasetId": "gtex_v8", "itemsPerPage": 500},
        ).get("data") or []
        for r in eqs:
            r["symbol"] = sym
            r["gencodeId"] = gid
            new_eq.append(r)
        exs = safe_get_json(
            "https://gtexportal.org/api/v2/expression/medianGeneExpression",
            params={"gencodeId": gid, "datasetId": "gtex_v8", "itemsPerPage": 100},
        ).get("data") or []
        for r in exs:
            r["symbol"] = sym
            new_ex.append(r)
        print(f"GTEx backfilled {sym} via {old_sym} ({gid}): {len(eqs)} eQTLs, {len(exs)} tissues")

    if new_eq:
        eq_df = pd.concat([eq_df, pd.DataFrame(new_eq)], ignore_index=True)
        eq_df.to_parquet(eq_path, index=False)
    if new_ex:
        ex_df = pd.concat([ex_df, pd.DataFrame(new_ex)], ignore_index=True)
        ex_df.to_parquet(ex_path, index=False)
    print(f"GTEx final gene count: {eq_df['symbol'].nunique()} eQTL genes, {ex_df['symbol'].nunique()} expr genes")


if __name__ == "__main__":
    backfill_gtex_plaat()
    cache_obs()
