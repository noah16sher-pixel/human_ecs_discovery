"""Phase 5C: Inspect exact human full-text novelty counts (PubMed + NCBI PMC + Europe PMC) and retrieve paper titles."""

from __future__ import annotations

import json
import pathlib
import sys
import time
from typing import Dict, List

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from ecs_utils import safe_get_json

ROOT = pathlib.Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"


def inspect_query(qid: str, terms: List[str]) -> Dict:
    # 1. PubMed Title/Abstract
    pm_term = " AND ".join(f'"{t}"[Title/Abstract]' for t in terms)
    time.sleep(0.35)
    pm = safe_get_json(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
        params={"db": "pubmed", "term": pm_term, "retmode": "json", "retmax": 5},
    )
    pm_es = pm.get("esearchresult", {})

    # 2. NCBI PMC Full-Text
    pmc_term = " AND ".join(f'"{t}"' for t in terms)
    time.sleep(0.35)
    pmc = safe_get_json(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
        params={"db": "pmc", "term": pmc_term, "retmode": "json", "retmax": 5},
    )
    pmc_es = pmc.get("esearchresult", {})
    pmc_ids = pmc_es.get("idlist", [])
    pmc_titles = []
    if pmc_ids:
        time.sleep(0.35)
        try:
            summ = safe_get_json(
                "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi",
                params={"db": "pmc", "id": ",".join(pmc_ids), "retmode": "json"},
            ).get("result", {})
            for pid in pmc_ids:
                if pid in summ:
                    pmc_titles.append(f"PMC{pid}: {summ[pid].get('title', '')[:90]}")
        except Exception:
            pass

    # 3. Europe PMC Full-Text/Abstract
    epmc_q = " AND ".join(f'"{t}"' for t in terms)
    epmc_count = None
    epmc_titles = []
    try:
        epmc = safe_get_json(
            "https://www.ebi.ac.uk/europepmc/webservices/rest/search",
            params={"query": epmc_q, "format": "json", "pageSize": 5, "resultType": "lite"},
            retries=3,
            timeout=15,
        )
        epmc_count = int(epmc.get("hitCount", 0))
        for r in (epmc.get("resultList") or {}).get("result") or []:
            epmc_titles.append(f"{r.get('pmid') or r.get('pmcid')}: {str(r.get('title', ''))[:90]}")
    except Exception as exc:
        epmc_titles = [f"EPMC_ERR: {exc}"]

    return {
        "query_id": qid,
        "terms": terms,
        "pubmed_count": int(pm_es.get("count", 0)),
        "pubmed_ids": pm_es.get("idlist", []),
        "pmc_fulltext_count": int(pmc_es.get("count", 0)),
        "pmc_titles": pmc_titles,
        "europepmc_count": epmc_count,
        "europepmc_titles": epmc_titles,
    }


def main():
    queries = [
        ("01_NAPEPLD_GRAMD2B_human", ["NAPEPLD", "GRAMD2B", "human"]),
        ("02_ABHD12_C1orf115_human", ["ABHD12", "C1orf115", "human"]),
        ("03_FAAH_SLC38A10_human", ["FAAH", "SLC38A10", "human"]),
        ("04_GDPD1_ether_phospholipid_human", ["GDPD1", "ether phospholipid", "human"]),
        ("04b_GDPD1_plasmalogen_human", ["GDPD1", "plasmalogen", "human"]),
        ("05_DAGLB_apolipoproteinA1_human", ["DAGLB", "apolipoprotein A1", "human"]),
        ("05b_DAGLB_ABCC4_microglia", ["DAGLB", "ABCC4", "microglia"]),
        ("06_ABHD6_GPR155_human", ["ABHD6", "GPR155", "human"]),
        ("06b_ABHD6_aminotransferase_human", ["ABHD6", "aminotransferase", "human"]),
        ("07_GPR6_cystatinC_human", ["GPR6", "cystatin C", "human"]),
        ("08_ABHD12_SLC22A23_human", ["ABHD12", "SLC22A23", "human"]),
        ("09_ABHD12_SLC45A4_human", ["ABHD12", "SLC45A4", "human"]),
        ("10_GDE1_ABHD15_human", ["GDE1", "ABHD15", "human"]),
        ("11_GDE1_FAM20B_human", ["GDE1", "FAM20B", "human"]),
        ("12_FAAH2_erythrocyte_human", ["FAAH2", "erythrocyte", "human"]),
        ("13_Podocyte_NAPEPLD_TRPV1", ["podocyte", "NAPEPLD", "TRPV1"]),
        ("14_Skin_NAPEPLD_TRPV3", ["NAPEPLD", "TRPV3", "skin", "human"]),
        ("15_ABHD12B_sodium_human", ["ABHD12B", "sodium", "human"]),
    ]
    out = []
    for qid, terms in queries:
        res = inspect_query(qid, terms)
        out.append(res)
        print(
            f"[{qid}] PM={res['pubmed_count']} | PMC={res['pmc_fulltext_count']} | EPMC={res['europepmc_count']} | {res['pmc_titles'][:2]}",
            flush=True,
        )
    with open(RESULTS / "novelty_human_fulltext_audit.json", "w") as f:
        json.dump(out, f, indent=2)


if __name__ == "__main__":
    main()
