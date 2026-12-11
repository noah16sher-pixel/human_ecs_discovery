"""Phase 5B: Automated PubMed + NCBI PMC Full-Text + Europe PMC Novelty Audit and Partner Genetics Check."""

from __future__ import annotations

import json
import pathlib
import sys
import time
from typing import Dict, List

import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from ecs_utils import safe_get_json, safe_post_json

# Wait: module names starting with digits cannot be imported with standard syntax; import inline cleanly
ROOT = pathlib.Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"


def run_novelty_query(query_id: str, terms_list: List[List[str]]) -> dict:
    """Run one or more term combinations across PubMed Title/Abstract, NCBI PMC Full-Text, and Europe PMC."""
    results = []
    for terms in terms_list:
        pm_term = " AND ".join(f'"{t}"[Title/Abstract]' for t in terms)
        time.sleep(0.35)
        pm = safe_get_json(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
            params={"db": "pubmed", "term": pm_term, "retmode": "json", "retmax": 10},
        )
        pm_res = pm.get("esearchresult", {})

        pmc_term = " AND ".join(f'"{t}"' for t in terms)
        time.sleep(0.35)
        pmc = safe_get_json(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
            params={"db": "pmc", "term": pmc_term, "retmode": "json", "retmax": 10},
        )
        pmc_res = pmc.get("esearchresult", {})

        epmc_query = " AND ".join(f'"{t}"' for t in terms)
        epmc_count = None
        epmc_status = "ok"
        try:
            epmc = safe_get_json(
                "https://www.ebi.ac.uk/europepmc/webservices/rest/search",
                params={"query": epmc_query, "format": "json", "pageSize": 5, "resultType": "lite"},
                retries=2,
                timeout=12,
            )
            epmc_count = int(epmc.get("hitCount", 0))
        except Exception as exc:
            epmc_status = str(exc)[:100]

        results.append(
            {
                "terms": terms,
                "pubmed_count": int(pm_res.get("count", 0)),
                "pubmed_ids": pm_res.get("idlist", []),
                "pmc_fulltext_count": int(pmc_res.get("count", 0)),
                "pmc_ids": pmc_res.get("idlist", []),
                "europepmc_count": epmc_count,
                "europepmc_status": epmc_status,
            }
        )
    return {"query_id": query_id, "checks": results}


def check_partner_genetics(partner_symbols: List[str]) -> pd.DataFrame:
    """Query Open Targets for human genetic disease associations on top Engine 3 partner genes."""
    url = "https://api.platform.opentargets.org/graphql"
    ann = pd.read_csv(RESULTS / "engine3" / "engine3_annotated_partners.csv")
    ensg_map = dict(zip(ann["candidate_gene"], ann["ensembl_id"]))
    rows = []
    for sym in partner_symbols:
        ensg = ensg_map.get(sym)
        if not isinstance(ensg, str) or not ensg.startswith("ENSG"):
            continue
        q = f"""
        {{
          target(ensemblId: "{ensg}") {{
            approvedSymbol
            geneticConstraint {{ constraintType oe score }}
            mousePhenotypes(page: {{index: 0, size: 1}}) {{ count }}
            associatedDiseases(page: {{index: 0, size: 10}}) {{
              count
              rows {{
                disease {{ name }}
                score
                datatypeScores {{ id score }}
              }}
            }}
          }}
        }}
        """
        td = (safe_post_json(url, {"query": q}).get("data") or {}).get("target") or {}
        gc = td.get("geneticConstraint") or []
        lof_oe = next((g.get("oe") for g in gc if g.get("constraintType") == "lof"), None)
        dis_rows = (td.get("associatedDiseases") or {}).get("rows") or []
        top_gen = []
        for d in dis_rows:
            gscore = next((dt["score"] for dt in (d.get("datatypeScores") or []) if dt["id"] == "genetic_association"), 0.0)
            if gscore >= 0.15:
                top_gen.append(f"{d['disease']['name']}({gscore:.2f})")
        rows.append(
            {
                "partner_gene": sym,
                "ensembl_id": ensg,
                "lof_oe": lof_oe,
                "mouse_phenotypes": (td.get("mousePhenotypes") or {}).get("count", 0),
                "ot_disease_count": (td.get("associatedDiseases") or {}).get("count", 0),
                "top_genetic_diseases": "; ".join(top_gen[:4]),
            }
        )
    return pd.DataFrame(rows)


def main():
    candidates = [
        # Engine 2 + Engine 3 / 1 candidates
        ("ABHD6_liver_transaminase_statin", [["ABHD6", "aminotransferase"], ["ABHD6", "AST", "ALT"], ["ABHD6", "statin"]]),
        ("DAGLB_HDL_cholesterol", [["DAGLB", "HDL"], ["DAGLB", "apolipoprotein A1"], ["DAGLB", "ulcerative colitis"]]),
        ("DAGLB_ABCC4_microglia", [["DAGLB", "ABCC4"], ["DAGLB", "MRP4"], ["DAGLB", "VPS13D"]]),
        ("ABHD6_GPR155_LYCHOS", [["ABHD6", "GPR155"], ["ABHD6", "LYCHOS"]]),
        ("ABHD12_SLC22A23_brain", [["ABHD12", "SLC22A23"], ["ABHD12", "C1orf115"], ["ABHD12", "RAB12"]]),
        ("ABHD12_SLC45A4_ACOT7", [["ABHD12", "SLC45A4"], ["ABHD12", "ACOT7"], ["ABHD12", "PNPLA6"]]),
        ("FAAH_SLC38A10", [["FAAH", "SLC38A10"]]),
        ("GDE1_ABHD15_FAM20B", [["GDE1", "ABHD15"], ["GDE1", "FAM20B"], ["GDE1", "SLCO3A1"]]),
        ("NAPEPLD_NAAA_GRAMD", [["NAPEPLD", "GRAMD2B"], ["NAAA", "GRAMD1C"], ["NAAA", "GPR155"]]),
        ("ABHD12B_sodium_CRC", [["ABHD12B", "sodium"], ["ABHD12B", "colorectal"]]),
        ("GPR6_cystatin_C_renal", [["GPR6", "cystatin C"], ["GPR6", "kidney"]]),
        ("FAAH2_hypertension_hemoglobin", [["FAAH2", "hypertension"], ["FAAH2", "hemoglobin"], ["FAAH2", "erythrocyte"]]),
        ("GDPD1_ether_phospholipid_leukocyte", [["GDPD1", "plasmalogen"], ["GDPD1", "ether phospholipid"], ["GDPD1", "leukocyte"]]),
        ("CYP2J2_hemolytic_anemia", [["CYP2J2", "hemolytic anemia"], ["CYP2J2", "erythrocyte"]]),
        ("Podocyte_NAE_TRPV1_PPARA", [["podocyte", "NAPEPLD"], ["podocyte", "TRPV1", "PPARA"], ["podocyte", "anandamide"]]),
        ("AD_artery_endothelial_NAE", [["Alzheimer", "endothelial", "NAPEPLD"], ["Alzheimer", "endothelial", "FAAH"]]),
        ("Myeloma_plasma_GPR55", [["myeloma", "GPR55"], ["plasma cell", "GPR55"]]),
        # Negative novelty benchmark (should have MANY papers -> rejected by Gate 4!)
        ("CNR1_obesity_benchmark", [["CNR1", "obesity"], ["FAAH", "anxiety"]]),
    ]

    audit_results = []
    for qid, tlist in candidates:
        res = run_novelty_query(qid, tlist)
        audit_results.append(res)
        summary = " | ".join(f"{c['terms']}: PM={c['pubmed_count']}, PMC={c['pmc_fulltext_count']}, EPMC={c['europepmc_count']}" for c in res["checks"])
        print(f"[{qid}] {summary}", flush=True)

    with open(RESULTS / "novelty_audit_log.json", "w") as f:
        json.dump(audit_results, f, indent=2)

    partner_syms = [
        "ABCC4", "GPR155", "SLC22A23", "SLC38A10", "SLC45A4", "C1orf115",
        "RAB12", "VPS13D", "ABHD15", "GRAMD2B", "GRAMD1C", "FAM20B", "ACOT7", "PNPLA6", "SLCO3A1"
    ]
    p_gen = check_partner_genetics(partner_syms)
    p_gen.to_csv(RESULTS / "engine3" / "engine3_partner_opentargets_genetics.csv", index=False)
    print("\n=== Engine 3 Partner Open Targets Genetics ===")
    print(p_gen.to_string(index=False))


if __name__ == "__main__":
    main()
