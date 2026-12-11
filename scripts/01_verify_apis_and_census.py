"""Phase 1A: Verify all APIs, pin dataset versions, resolve Ensembl IDs, and inventory Census human organs & spatial assays."""

from __future__ import annotations

import json
import pathlib
import sys
import time
import requests
import pandas as pd
import cellxgene_census

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from ecs_manifest import (
    ECBOME_MANIFEST,
    MANIFEST_SYMBOLS,
    NEGATIVE_CONTROL_GENES,
    TISSUE_GENERAL_TO_SYSTEM,
)

ROOT = pathlib.Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
RESULTS.mkdir(parents=True, exist_ok=True)


def check_census() -> dict:
    print("=== 1. Inspecting CZ CELLxGENE Census ===")
    directory = cellxgene_census.get_census_version_directory()
    stable_versions = [
        (k, v)
        for k, v in directory.items()
        if isinstance(v, dict) and v.get("release_build") and k not in ("latest", "stable")
    ]
    stable_tag = directory.get("stable", {}).get("release_build", "stable")
    latest_tag = directory.get("latest", {}).get("release_build", "latest")
    census_version = "2025-11-08"
    print(f"Census directory stable={stable_tag}, latest={latest_tag}; opening '{census_version}'")

    with cellxgene_census.open_soma(census_version=census_version) as census:
        print("Top-level census keys:", list(census.keys()))
        human = census["census_data"]["homo_sapiens"]
        print("obs columns:", list(human.obs.keys()))
        print("var columns:", list(human.ms["RNA"].var.keys()))
        var_df = human.ms["RNA"].var.read().concat().to_pandas()

        target_symbols = set(MANIFEST_SYMBOLS + NEGATIVE_CONTROL_GENES)
        matched = var_df[var_df["feature_name"].isin(target_symbols)].copy()
        found_symbols = set(matched["feature_name"])
        missing = sorted(target_symbols - found_symbols)
        print(f"Manifest + NegCtrl symbols: {len(target_symbols)} requested, {len(found_symbols)} found, missing={missing}")
        matched.to_csv(RESULTS / "manifest_ensembl_map.csv", index=False)

        # Check census_spatial_sequencing if present
        sp_summary_list = []
        if "census_spatial_sequencing" in census and "homo_sapiens" in census["census_spatial_sequencing"]:
            sp_human = census["census_spatial_sequencing"]["homo_sapiens"]
            sp_obs = sp_human.obs.read(
                column_names=["assay", "tissue_general", "tissue", "dataset_id", "is_primary_data", "donor_id"]
            ).concat().to_pandas()
            sp_summary = (
                sp_obs.groupby(["assay", "tissue_general", "is_primary_data"], observed=True)
                .agg(n_cells=("dataset_id", "size"), n_datasets=("dataset_id", "nunique"), n_donors=("donor_id", "nunique"))
                .reset_index()
                .sort_values("n_cells", ascending=False)
            )
            sp_summary.to_csv(RESULTS / "census_spatial_inventory.csv", index=False)
            print(f"\nSpatial records found in census_spatial_sequencing: {len(sp_summary)} groups, total spots/cells={len(sp_obs):,}")
            print(sp_summary.head(25).to_string(index=False))
            sp_summary_list = sp_summary.to_dict(orient="records")

        # Also query datasets table in census_info
        if "census_info" in census and "datasets" in census["census_info"]:
            ds_df = census["census_info"]["datasets"].read().concat().to_pandas()
            ds_df.to_csv(RESULTS / "census_datasets_catalog.csv", index=False)
            print(f"Saved census_datasets_catalog.csv ({len(ds_df)} datasets)")

        # Read already-saved tissue_general inventory to verify mapping
        tg_summary = pd.read_csv(RESULTS / "census_tissue_general_inventory.csv")
        tg_summary["organ_system"] = tg_summary["tissue_general"].map(TISSUE_GENERAL_TO_SYSTEM).fillna("UNMAPPED")
        tg_summary.to_csv(RESULTS / "census_tissue_general_inventory.csv", index=False)
        unmapped = tg_summary[tg_summary["organ_system"] == "UNMAPPED"]["tissue_general"].tolist()
        print("Remaining unmapped tissue_general:", unmapped)

    return {
        "census_version": census_version,
        "stable_build": stable_tag,
        "latest_build": latest_tag,
        "missing_symbols": missing,
        "unmapped_tissues": unmapped,
        "spatial_groups": len(sp_summary_list),
    }


def check_opentargets() -> dict:
    print("\n=== 2. Inspecting Open Targets GraphQL API ===")
    url = "https://api.platform.opentargets.org/graphql"
    q = """
    query {
      meta {
        name
        dataVersion { year month revision }
      }
      target(ensemblId: "ENSG00000117480") {
        id
        approvedSymbol
        associatedDiseases(page: {index: 0, size: 3}) {
          count
          rows { disease { id name } score }
        }
        credibleSets(page: {index: 0, size: 3}) {
          count
          rows {
            credibleSetId
            studyId
            studyType
            leadPValueMantissa
            leadPValueExponent
            l2GPredictions(page: {index: 0, size: 2}) {
              rows { target { approvedSymbol } score }
            }
          }
        }
      }
    }
    """
    r = requests.post(url, json={"query": q}, timeout=30)
    r.raise_for_status()
    data = r.json()
    if "errors" in data:
        print("Open Targets query errors:", data["errors"])
        # Introspect Target fields if needed
        iq = '{ __type(name: "Target") { fields { name } } }'
        ir = requests.post(url, json={"query": iq}, timeout=30).json()
        print("Target fields:", [f["name"] for f in ir["data"]["__type"]["fields"]])
    else:
        print("Open Targets meta:", data["data"]["meta"])
        print("Sample FAAH target:", json.dumps(data["data"]["target"], indent=2))
    return data


def check_external_apis() -> dict:
    print("\n=== 3. Testing GTEx, ChEMBL, IUPHAR, STRING, UniProt, EuropePMC, PubMed ===")
    checks = {}

    # GTEx v2
    r = requests.get(
        "https://gtexportal.org/api/v2/reference/gene",
        params={"geneId": "FAAH", "gencodeVersion": "v26", "genomeBuild": "GRCh38/hg38"},
        timeout=20,
    )
    checks["gtex_gene_status"] = r.status_code
    if r.ok:
        gdata = r.json().get("data", [])
        gencode_id = gdata[0]["gencodeId"] if gdata else None
        checks["gtex_faah_gencode"] = gencode_id
        if gencode_id:
            r2 = requests.get(
                "https://gtexportal.org/api/v2/association/singleTissueEqtl",
                params={"gencodeId": gencode_id, "datasetId": "gtex_v8", "itemsPerPage": 5},
                timeout=20,
            )
            checks["gtex_eqtl_status"] = r2.status_code
            checks["gtex_eqtl_sample_count"] = len(r2.json().get("data", [])) if r2.ok else 0

    # ChEMBL
    r = requests.get(
        "https://www.ebi.ac.uk/chembl/api/data/target/search.json",
        params={"q": "FAAH", "limit": 2},
        timeout=20,
    )
    checks["chembl_status"] = r.status_code

    # Pharos / IDG GraphQL (replaces API-key-gated GtoPdb REST)
    r = requests.post(
        "https://pharos-api.ncats.io/graphql",
        json={"query": '{ target(q: {sym: "FAAH"}) { sym name tdl fam } }'},
        timeout=20,
    )
    checks["pharos_status"] = r.status_code
    checks["pharos_faah"] = r.json().get("data", {}).get("target") if r.ok else None

    # STRING v12
    r = requests.get(
        "https://string-db.org/api/json/network",
        params={"identifiers": "FAAH\rNAPEPLD\rMGLL", "species": 9606, "required_score": 400},
        timeout=20,
    )
    checks["string_status"] = r.status_code
    checks["string_edges"] = len(r.json()) if r.ok else 0

    # UniProt
    r = requests.get(
        "https://rest.uniprot.org/uniprotkb/search",
        params={"query": "gene_exact:FAAH AND organism_id:9606 AND reviewed:true", "format": "json", "size": 1},
        timeout=20,
    )
    checks["uniprot_status"] = r.status_code

    # Europe PMC
    r = requests.get(
        "https://www.ebi.ac.uk/europepmc/webservices/rest/search",
        params={"query": '"FAAH2" AND "human"', "format": "json", "pageSize": 2},
        timeout=20,
    )
    checks["europepmc_status"] = r.status_code
    checks["europepmc_faah2_hits"] = r.json().get("hitCount") if r.ok else None

    # PubMed E-utilities
    r = requests.get(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
        params={"db": "pubmed", "term": "FAAH2[Title/Abstract] AND human", "retmode": "json"},
        timeout=20,
    )
    checks["pubmed_status"] = r.status_code
    checks["pubmed_faah2_hits"] = r.json().get("esearchresult", {}).get("count") if r.ok else None

    print(json.dumps(checks, indent=2))
    return checks


if __name__ == "__main__":
    t0 = time.time()
    out = {
        "census": check_census(),
        "opentargets": check_opentargets(),
        "external_apis": check_external_apis(),
        "elapsed_sec": round(time.time() - t0, 2),
    }
    with open(RESULTS / "api_verification_report.json", "w") as f:
        json.dump(out, f, indent=2, default=str)
    print(f"\nSaved api_verification_report.json in {out['elapsed_sec']}s")
