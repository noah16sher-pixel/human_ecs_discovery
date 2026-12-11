"""Engine 2: Full 61-Gene Human Causal Genetics & Colocalization Sweep (Open Targets 26.12 + GTEx v2)."""

from __future__ import annotations

import json
import pathlib
import sys
import time
from typing import Any, Dict, List

import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from ecs_manifest import ECBOME_MANIFEST, MANIFEST_BY_SYMBOL, MANIFEST_SYMBOLS
from ecs_utils import safe_get_json, safe_post_json

ROOT = pathlib.Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
E2_DIR = RESULTS / "engine2"
E2_DIR.mkdir(parents=True, exist_ok=True)

OT_URL = "https://api.platform.opentargets.org/graphql"
GTEX_BASE = "https://gtexportal.org/api/v2"


TARGET_INFO_QUERY = """
query TargetInfo($ensemblId: String!) {
  target(ensemblId: $ensemblId) {
    id
    approvedSymbol
    approvedName
    geneticConstraint { constraintType oe oeLower oeUpper score upperRank }
    tractability { label modality value }
    targetClass { id label level }
    mousePhenotypes(page: {index: 0, size: 50}) {
      count
      rows {
        targetInModel
        modelPhenotypeLabel
        modelPhenotypeClasses { label }
      }
    }
    associatedDiseases(page: {index: 0, size: 50}) {
      count
      rows {
        disease { id name therapeuticAreas { id name } }
        score
        datatypeScores { id score }
      }
    }
  }
}
"""

CREDIBLE_SETS_QUERY = """
query TargetCredibleSets($ensemblId: String!, $pageIndex: Int!, $pageSize: Int!) {
  target(ensemblId: $ensemblId) {
    id
    approvedSymbol
    credibleSets(page: {index: $pageIndex, size: $pageSize}) {
      count
      rows {
        credibleSetId
        studyId
        studyType
        chromosome
        leadVariantId
        leadPosition
        leadPValueMantissa
        leadPValueExponent
        leadBeta
        leadStandardError
        fineMappingMethod
        confidence
        isTransQtl
        study {
          id
          traitFromSource
          studyType
          projectId
          diseases { id name }
        }
        l2GPredictions(page: {index: 0, size: 5}) {
          rows {
            target { id approvedSymbol }
            score
          }
        }
        colocalisation(page: {index: 0, size: 25}) {
          count
          rows {
            otherCredibleSetId
            rightStudyType
            colocalisationMethod
            numberColocalisingVariants
            h3
            h4
            clpp
            betaRatioSignAverage
            otherCredibleSet {
              studyId
              studyType
              leadVariantId
              leadPValueMantissa
              leadPValueExponent
              study {
                id
                traitFromSource
                projectId
                diseases { id name }
              }
            }
          }
        }
      }
    }
  }
}
"""


def fetch_opentargets_all(ensg_map: Dict[str, str]) -> None:
    target_rows = []
    disease_rows = []
    mouse_rows = []
    cs_rows = []
    coloc_rows = []

    for idx, sym in enumerate(MANIFEST_SYMBOLS, 1):
        ensg = ensg_map.get(sym)
        if not ensg:
            print(f"[{idx}/{len(MANIFEST_SYMBOLS)}] Skipping {sym}: missing Ensembl ID")
            continue

        print(f"[{idx}/{len(MANIFEST_SYMBOLS)}] Querying Open Targets for {sym} ({ensg})...")
        info_resp = safe_post_json(OT_URL, {"query": TARGET_INFO_QUERY, "variables": {"ensemblId": ensg}})
        t_data = (info_resp.get("data") or {}).get("target")
        if not t_data:
            print(f"  No Open Targets record for {sym} ({ensg})")
            continue

        # Target summary
        gc_list = t_data.get("geneticConstraint") or []
        lof_oe = next((g.get("oe") for g in gc_list if g.get("constraintType") == "lof"), None)
        pli_score = next((g.get("score") for g in gc_list if g.get("constraintType") == "lof"), None)
        sm_tract = [tr["label"] for tr in (t_data.get("tractability") or []) if tr.get("modality") == "SM" and tr.get("value")]
        ab_tract = [tr["label"] for tr in (t_data.get("tractability") or []) if tr.get("modality") == "AB" and tr.get("value")]
        t_classes = [tc["label"] for tc in (t_data.get("targetClass") or [])]

        target_rows.append(
            {
                "symbol": sym,
                "ensembl_id": ensg,
                "approved_name": t_data.get("approvedName"),
                "category": MANIFEST_BY_SYMBOL[sym].category,
                "axis": MANIFEST_BY_SYMBOL[sym].axis,
                "lof_oe": lof_oe,
                "pli_or_lof_score": pli_score,
                "sm_tractability": "; ".join(sm_tract),
                "ab_tractability": "; ".join(ab_tract),
                "target_classes": "; ".join(t_classes),
                "ot_disease_count": (t_data.get("associatedDiseases") or {}).get("count", 0),
                "mouse_phenotype_count": (t_data.get("mousePhenotypes") or {}).get("count", 0),
            }
        )

        # Mouse phenotypes (for novelty/beyond-rodent check)
        for mp in (t_data.get("mousePhenotypes") or {}).get("rows") or []:
            classes = "; ".join(c["label"] for c in (mp.get("modelPhenotypeClasses") or []))
            mouse_rows.append(
                {
                    "symbol": sym,
                    "ensembl_id": ensg,
                    "phenotype_label": mp.get("modelPhenotypeLabel"),
                    "phenotype_classes": classes,
                }
            )

        # Disease associations (with genetic_association score separated)
        for drow in (t_data.get("associatedDiseases") or {}).get("rows") or []:
            d = drow.get("disease") or {}
            dt_map = {dt["id"]: dt["score"] for dt in (drow.get("datatypeScores") or [])}
            areas = "; ".join(ta["name"] for ta in (d.get("therapeuticAreas") or []))
            disease_rows.append(
                {
                    "symbol": sym,
                    "ensembl_id": ensg,
                    "disease_id": d.get("id"),
                    "disease_name": d.get("name"),
                    "therapeutic_areas": areas,
                    "overall_score": drow.get("score"),
                    "genetic_association_score": dt_map.get("genetic_association", 0.0),
                    "somatic_mutation_score": dt_map.get("somatic_mutation", 0.0),
                    "known_drug_score": dt_map.get("known_drug", 0.0),
                    "literature_score": dt_map.get("literature", 0.0),
                }
            )

        # Credible sets & colocalisations (paginate up to 300 credible sets per target)
        page_size = 50
        for page_idx in range(6):
            cs_resp = safe_post_json(
                OT_URL,
                {
                    "query": CREDIBLE_SETS_QUERY,
                    "variables": {"ensemblId": ensg, "pageIndex": page_idx, "pageSize": page_size},
                },
            )
            cs_block = ((cs_resp.get("data") or {}).get("target") or {}).get("credibleSets") or {}
            rows = cs_block.get("rows") or []
            if not rows:
                break
            for cs in rows:
                study = cs.get("study") or {}
                study_diseases = "; ".join(ds["name"] for ds in (study.get("diseases") or []))
                l2g_rows = (cs.get("l2GPredictions") or {}).get("rows") or []
                top_l2g_gene = l2g_rows[0]["target"]["approvedSymbol"] if l2g_rows else None
                top_l2g_score = l2g_rows[0]["score"] if l2g_rows else None
                self_l2g = next((r["score"] for r in l2g_rows if r["target"]["approvedSymbol"] == sym), None)

                cs_rows.append(
                    {
                        "symbol": sym,
                        "ensembl_id": ensg,
                        "credible_set_id": cs.get("credibleSetId"),
                        "study_id": cs.get("studyId"),
                        "study_type": cs.get("studyType"),
                        "project_id": study.get("projectId"),
                        "trait_from_source": study.get("traitFromSource"),
                        "study_diseases": study_diseases,
                        "lead_variant_id": cs.get("leadVariantId"),
                        "lead_p_mantissa": cs.get("leadPValueMantissa"),
                        "lead_p_exponent": cs.get("leadPValueExponent"),
                        "lead_beta": cs.get("leadBeta"),
                        "fine_mapping_method": cs.get("fineMappingMethod"),
                        "confidence": cs.get("confidence"),
                        "is_trans_qtl": cs.get("isTransQtl"),
                        "top_l2g_gene": top_l2g_gene,
                        "top_l2g_score": top_l2g_score,
                        "self_l2g_score": self_l2g,
                        "coloc_count": (cs.get("colocalisation") or {}).get("count", 0),
                    }
                )

                for col in (cs.get("colocalisation") or {}).get("rows") or []:
                    ocs = col.get("otherCredibleSet") or {}
                    ostudy = ocs.get("study") or {}
                    odiseases = "; ".join(ds["name"] for ds in (ostudy.get("diseases") or []))
                    coloc_rows.append(
                        {
                            "symbol": sym,
                            "ensembl_id": ensg,
                            "left_credible_set_id": cs.get("credibleSetId"),
                            "left_study_id": cs.get("studyId"),
                            "left_study_type": cs.get("studyType"),
                            "left_project_id": study.get("projectId"),
                            "left_trait": study.get("traitFromSource"),
                            "left_diseases": study_diseases,
                            "left_lead_variant": cs.get("leadVariantId"),
                            "left_p_exponent": cs.get("leadPValueExponent"),
                            "right_credible_set_id": col.get("otherCredibleSetId"),
                            "right_study_type": col.get("rightStudyType"),
                            "right_study_id": ocs.get("studyId"),
                            "right_project_id": ostudy.get("projectId"),
                            "right_trait": ostudy.get("traitFromSource"),
                            "right_diseases": odiseases,
                            "right_lead_variant": ocs.get("leadVariantId"),
                            "right_p_exponent": ocs.get("leadPValueExponent"),
                            "coloc_method": col.get("colocalisationMethod"),
                            "n_coloc_variants": col.get("numberColocalisingVariants"),
                            "h3": col.get("h3"),
                            "h4": col.get("h4"),
                            "clpp": col.get("clpp"),
                            "beta_ratio_sign_avg": col.get("betaRatioSignAverage"),
                        }
                    )
            if (page_idx + 1) * page_size >= cs_block.get("count", 0):
                break

    pd.DataFrame(target_rows).to_parquet(E2_DIR / "opentargets_targets.parquet", index=False)
    pd.DataFrame(disease_rows).to_parquet(E2_DIR / "opentargets_diseases.parquet", index=False)
    pd.DataFrame(mouse_rows).to_parquet(E2_DIR / "opentargets_mouse_phenotypes.parquet", index=False)
    pd.DataFrame(cs_rows).to_parquet(E2_DIR / "opentargets_credible_sets.parquet", index=False)
    coloc_df = pd.DataFrame(coloc_rows)
    coloc_df.to_parquet(E2_DIR / "opentargets_colocalisations.parquet", index=False)
    if not coloc_df.empty:
        high_coloc = coloc_df[coloc_df["h4"].fillna(0) >= 0.75].sort_values("h4", ascending=False)
        high_coloc.to_csv(E2_DIR / "opentargets_high_confidence_colocs.csv", index=False)
    print(f"Open Targets saved: {len(target_rows)} targets, {len(cs_rows)} credible sets, {len(coloc_rows)} colocalisations")


def fetch_gtex_all() -> None:
    print("\n=== Querying GTEx Portal v2 for 61 eCBome genes ===")
    eqtl_rows = []
    expr_rows = []

    for idx, sym in enumerate(MANIFEST_SYMBOLS, 1):
        try:
            gref = safe_get_json(
                f"{GTEX_BASE}/reference/gene",
                params={"geneId": sym, "gencodeVersion": "v26", "genomeBuild": "GRCh38/hg38"},
            )
            glist = gref.get("data") or []
            if not glist:
                print(f"[{idx}/{len(MANIFEST_SYMBOLS)}] GTEx gene not found: {sym}")
                continue
            gencode_id = glist[0]["gencodeId"]

            # Fetch significant single-tissue cis-eQTLs (paginate up to 500)
            eq_data = safe_get_json(
                f"{GTEX_BASE}/association/singleTissueEqtl",
                params={"gencodeId": gencode_id, "datasetId": "gtex_v8", "itemsPerPage": 500},
            ).get("data") or []
            for row in eq_data:
                row["symbol"] = sym
                row["gencodeId"] = gencode_id
                eqtl_rows.append(row)

            # Median tissue expression across all GTEx tissues
            m_data = safe_get_json(
                f"{GTEX_BASE}/expression/medianGeneExpression",
                params={"gencodeId": gencode_id, "datasetId": "gtex_v8", "itemsPerPage": 100},
            ).get("data") or []
            for row in m_data:
                row["symbol"] = sym
                expr_rows.append(row)

            if idx % 10 == 0:
                print(f"  GTEx progress: {idx}/{len(MANIFEST_SYMBOLS)} (eQTL rows so far: {len(eqtl_rows)})")
        except Exception as exc:
            print(f"  GTEx error for {sym}: {exc}")

    eqtl_df = pd.DataFrame(eqtl_rows)
    expr_df = pd.DataFrame(expr_rows)
    eqtl_df.to_parquet(E2_DIR / "gtex_v8_cis_eqtls.parquet", index=False)
    expr_df.to_parquet(E2_DIR / "gtex_v8_median_expression.parquet", index=False)

    if not eqtl_df.empty:
        summary = (
            eqtl_df.sort_values("pValue")
            .groupby(["symbol", "tissueSiteDetailId"], as_index=False)
            .first()
            .sort_values("pValue")
        )
        summary.to_csv(E2_DIR / "gtex_v8_top_eqtl_per_gene_tissue.csv", index=False)
    print(f"GTEx saved: {len(eqtl_df)} eQTL rows, {len(expr_df)} median expression rows")


def main():
    t0 = time.time()
    ensg_df = pd.read_csv(RESULTS / "manifest_ensembl_map.csv")
    ensg_map = dict(zip(ensg_df["feature_name"], ensg_df["feature_id"]))
    fetch_opentargets_all(ensg_map)
    fetch_gtex_all()
    print(f"\nEngine 2 complete in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
