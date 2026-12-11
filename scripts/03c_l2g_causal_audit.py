"""Engine 2C: Batch-query Open Targets L2G predictions on all H4>=0.80 colocalized GWAS credible sets to separate #1 causal genes from LD hitchhikers."""

from __future__ import annotations

import pathlib
import sys
import time

import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from ecs_utils import safe_post_json

ROOT = pathlib.Path(__file__).resolve().parent.parent
E2_DIR = ROOT / "results" / "engine2"
OT_URL = "https://api.platform.opentargets.org/graphql"


def main():
    t0 = time.time()
    colocs = pd.read_parquet(E2_DIR / "opentargets_colocalisations.parquet")
    hc = colocs[(colocs["h4"].fillna(0) >= 0.80) & (colocs["right_study_type"] == "gwas")].copy()
    unique_cs_ids = sorted(hc["right_credible_set_id"].dropna().unique().tolist())
    print(f"Auditing {len(unique_cs_ids)} unique colocalized GWAS credible sets for L2G causal rank...")

    cs_l2g = {}
    batch_size = 50
    for i in range(0, len(unique_cs_ids), batch_size):
        batch = unique_cs_ids[i : i + batch_size]
        q = """
        query BatchCS($ids: [String!]!) {
          credibleSets(credibleSetIds: $ids, page: {index: 0, size: 50}) {
            rows {
              credibleSetId
              chromosome
              locusStart
              locusEnd
              l2GPredictions(page: {index: 0, size: 5}) {
                rows {
                  target { approvedSymbol }
                  score
                }
              }
            }
          }
        }
        """
        resp = safe_post_json(OT_URL, {"query": q, "variables": {"ids": batch}})
        rows = ((resp.get("data") or {}).get("credibleSets") or {}).get("rows") or []
        for r in rows:
            preds = (r.get("l2GPredictions") or {}).get("rows") or []
            top_sym = preds[0]["target"]["approvedSymbol"] if preds else None
            top_score = float(preds[0]["score"]) if preds else None
            pred_map = {p["target"]["approvedSymbol"]: float(p["score"]) for p in preds}
            cs_l2g[r["credibleSetId"]] = {
                "chr": r.get("chromosome"),
                "locus_start": r.get("locusStart"),
                "locus_end": r.get("locusEnd"),
                "top_l2g_gene": top_sym,
                "top_l2g_score": top_score,
                "pred_map": pred_map,
            }
        if (i // batch_size + 1) % 10 == 0:
            print(f"  audited {min(i + batch_size, len(unique_cs_ids))}/{len(unique_cs_ids)}")

    # Annotate every colocalization row
    top_genes, top_scores, self_scores, is_rank1, l2g_summaries = [], [], [], [], []
    for _, r in hc.iterrows():
        info = cs_l2g.get(r["right_credible_set_id"], {})
        sym = r["symbol"]
        pm = info.get("pred_map", {})
        tg = info.get("top_l2g_gene")
        ts = info.get("top_l2g_score")
        ss = pm.get(sym, 0.0)
        top_genes.append(tg)
        top_scores.append(ts)
        self_scores.append(ss)
        is_rank1.append(tg == sym and ss > 0)
        l2g_summaries.append(", ".join(f"{k}:{v:.2f}" for k, v in list(pm.items())[:3]))

    hc["top_l2g_gene"] = top_genes
    hc["top_l2g_score"] = top_scores
    hc["self_l2g_score"] = self_scores
    hc["is_l2g_rank1"] = is_rank1
    hc["l2g_top3"] = l2g_summaries
    hc["trait_or_disease"] = hc["right_diseases"].where(hc["right_diseases"].astype(str).str.len() > 0, hc["right_trait"])

    hc.to_parquet(E2_DIR / "opentargets_colocs_l2g_audited.parquet", index=False)

    rank1 = hc[hc["is_l2g_rank1"]].copy()
    rank1_sum = (
        rank1.sort_values(["self_l2g_score", "h4"], ascending=False)
        .groupby(["symbol", "trait_or_disease"], as_index=False)
        .agg(
            max_h4=("h4", "max"),
            max_self_l2g=("self_l2g_score", "max"),
            n_coloc_loci=("left_credible_set_id", "nunique"),
            qtl_contexts=("left_study_id", lambda x: " | ".join(list(dict.fromkeys(x))[:3])),
            l2g_top3=("l2g_top3", "first"),
        )
        .sort_values(["max_self_l2g", "max_h4"], ascending=False)
    )
    rank1_sum.to_csv(E2_DIR / "engine2_l2g_rank1_causal_colocs.csv", index=False)

    ld_hitch = hc[(~hc["is_l2g_rank1"]) & (hc["top_l2g_score"].fillna(0) >= 0.35)].copy()
    ld_hitch.groupby(["symbol", "trait_or_disease", "top_l2g_gene"], as_index=False).agg(
        max_h4=("h4", "max"), max_top_l2g=("top_l2g_score", "max"), max_self_l2g=("self_l2g_score", "max")
    ).sort_values("max_h4", ascending=False).to_csv(E2_DIR / "engine2_ld_hitchhiking_rejected.csv", index=False)

    print(f"L2G audit finished in {time.time()-t0:.1f}s")
    print(f"  Rank-1 L2G causal colocalizations: {len(rank1_sum)} unique (gene, trait) pairs across {rank1_sum['symbol'].nunique()} genes")
    print("\nTop 30 Rank-1 L2G Causal Colocalizations:")
    print(rank1_sum.head(30)[["symbol", "trait_or_disease", "max_h4", "max_self_l2g", "n_coloc_loci", "l2g_top3"]].to_string(index=False))


if __name__ == "__main__":
    main()
