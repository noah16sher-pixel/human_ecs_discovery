"""Phase 5 Synthesis: Multi-Engine Convergence, Falsification Audit, and Automated Literature Novelty Verification."""

from __future__ import annotations

import json
import pathlib
import sys
import time
from typing import Any, Dict, List

import numpy as np
import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from ecs_utils import safe_get_json

ROOT = pathlib.Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"


def query_literature_novelty(query_id: str, terms: List[str]) -> Dict[str, Any]:
    """Run automated Europe PMC + NCBI PubMed + NCBI PMC full-text novelty queries."""
    # 1. PubMed Title/Abstract
    pm_term = " AND ".join(f'"{t}"[Title/Abstract]' for t in terms)
    time.sleep(0.35)
    pm = safe_get_json(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
        params={"db": "pubmed", "term": pm_term, "retmode": "json", "retmax": 10},
    )
    pm_res = pm.get("esearchresult", {})
    pm_count = int(pm_res.get("count", 0))
    pm_ids = pm_res.get("idlist", [])

    # 2. NCBI PMC Full-Text (exact full-text match across open-access human biomedical literature)
    pmc_term = " AND ".join(f'"{t}"' for t in terms)
    time.sleep(0.35)
    pmc = safe_get_json(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
        params={"db": "pmc", "term": pmc_term, "retmode": "json", "retmax": 10},
    )
    pmc_res = pmc.get("esearchresult", {})
    pmc_count = int(pmc_res.get("count", 0))
    pmc_ids = pmc_res.get("idlist", [])

    # 3. Europe PMC Full-Text/Abstract (with graceful handling if EBI returns 503)
    epmc_query = " AND ".join(f'"{t}"' for t in terms)
    epmc_count = None
    epmc_ids: List[str] = []
    epmc_status = "ok"
    try:
        epmc = safe_get_json(
            "https://www.ebi.ac.uk/europepmc/webservices/rest/search",
            params={"query": epmc_query, "format": "json", "pageSize": 5, "resultType": "lite"},
            retries=2,
            timeout=15,
        )
        epmc_count = int(epmc.get("hitCount", 0))
        epmc_ids = [
            str(r.get("pmid") or r.get("pmcid") or r.get("id"))
            for r in epmc.get("resultList", {}).get("result", [])
        ]
    except Exception as exc:
        epmc_status = f"unavailable ({exc})"

    return {
        "query_id": query_id,
        "terms": terms,
        "pubmed_query": pm_term,
        "pubmed_count": pm_count,
        "pubmed_ids": pm_ids,
        "pmc_fulltext_query": pmc_term,
        "pmc_fulltext_count": pmc_count,
        "pmc_ids": pmc_ids,
        "europepmc_query": epmc_query,
        "europepmc_count": epmc_count,
        "europepmc_ids": epmc_ids,
        "europepmc_status": epmc_status,
    }


def build_convergence_matrix() -> pd.DataFrame:
    """Intersect gene-level signals across Engines 1, 2, and 3."""
    e1_send = pd.read_csv(RESULTS / "engine1" / "engine1_enriched_senders.csv") if (RESULTS / "engine1" / "engine1_enriched_senders.csv").exists() else pd.DataFrame()
    e1_rec = pd.read_csv(RESULTS / "engine1" / "engine1_enriched_receivers.csv") if (RESULTS / "engine1" / "engine1_enriched_receivers.csv").exists() else pd.DataFrame()
    e1_rw = pd.read_csv(RESULTS / "engine1" / "engine1_disease_rewiring.csv") if (RESULTS / "engine1" / "engine1_disease_rewiring.csv").exists() else pd.DataFrame()
    e2_coloc = pd.read_csv(RESULTS / "engine2" / "engine2_ranked_human_colocs.csv")
    e2_gene = pd.read_csv(RESULTS / "engine2" / "engine2_gene_summary.csv")
    e3_ann = pd.read_csv(RESULTS / "engine3" / "engine3_annotated_partners.csv") if (RESULTS / "engine3" / "engine3_annotated_partners.csv").exists() else pd.DataFrame()

    rows = []
    # Summarize multi-engine convergence per eCBome gene and per Engine 3 candidate partner
    for _, g in e2_gene.iterrows():
        sym = g["symbol"]
        n_colocs = int(g["n_coloc_traits_h4_80"]) if pd.notna(g["n_coloc_traits_h4_80"]) else 0
        n_mouse = int(g["n_mouse_phenotypes"])
        n_rec_organs = 0
        if not e1_rec.empty:
            sub_r = e1_rec[(e1_rec["receptor"] == sym) & (e1_rec["q_value"] < 0.05) & (e1_rec["n_replicated_datasets"] >= 2)]
            n_rec_organs = int(sub_r["organ_system"].nunique())
        n_rw_hits = 0
        if not e1_rw.empty:
            sub_w = e1_rw[(e1_rw["metric"] == f"rec_z__{sym}") & (e1_rw["q_value"] < 0.05)]
            n_rw_hits = int(len(sub_w))
        n_e3_partners = 0
        if not e3_ann.empty:
            n_e3_partners = int((e3_ann["ecs_bait_gene"] == sym).sum())

        rows.append(
            {
                "symbol": sym,
                "axis": g["axis"],
                "n_mouse_phenotypes": n_mouse,
                "gtex_n_eqtl_tissues": g["gtex_n_eqtl_tissues"],
                "gtex_top_eqtl_tissue": g["gtex_top_eqtl_tissue"],
                "n_coloc_traits_h4_80": n_colocs,
                "top_coloc_trait": g["top_coloc_trait"],
                "e1_replicated_rec_organs": n_rec_organs,
                "e1_disease_rewiring_hits": n_rw_hits,
                "e3_replicated_partner_count": n_e3_partners,
            }
        )

    conv = pd.DataFrame(rows).sort_values(["n_coloc_traits_h4_80", "e1_replicated_rec_organs", "e3_replicated_partner_count"], ascending=False)
    conv.to_csv(RESULTS / "multi_engine_gene_convergence.csv", index=False)
    return conv


def main():
    conv = build_convergence_matrix()
    print("Saved multi_engine_gene_convergence.csv:", len(conv))
    print(conv.head(25).to_string(index=False))


if __name__ == "__main__":
    main()
