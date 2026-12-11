"""Analyze Engine 2 Open Targets & GTEx outputs for high-confidence human colocalizations and beyond-rodent signals."""

from __future__ import annotations

import pathlib
import sys

import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from ecs_manifest import MANIFEST_BY_SYMBOL

ROOT = pathlib.Path(__file__).resolve().parent.parent
E2_DIR = ROOT / "results" / "engine2"


def main():
    targets = pd.read_parquet(E2_DIR / "opentargets_targets.parquet")
    diseases = pd.read_parquet(E2_DIR / "opentargets_diseases.parquet")
    mouse = pd.read_parquet(E2_DIR / "opentargets_mouse_phenotypes.parquet")
    colocs = pd.read_parquet(E2_DIR / "opentargets_colocalisations.parquet")
    cs = pd.read_parquet(E2_DIR / "opentargets_credible_sets.parquet")
    eqtls = pd.read_parquet(E2_DIR / "gtex_v8_cis_eqtls.parquet")
    gtex_expr = pd.read_parquet(E2_DIR / "gtex_v8_median_expression.parquet")

    # 1. Deduplicate and rank high-confidence QTL-GWAS colocalizations (H4 >= 0.80)
    hc = colocs[(colocs["h4"].fillna(0) >= 0.80) & (colocs["right_study_type"] == "gwas")].copy()
    # Extract QTL tissue/cell context from left_study_id
    hc["qtl_context"] = hc["left_study_id"].astype(str).str.replace(r"^qts\d+_qtd\d+_", "", regex=True)
    hc["trait_or_disease"] = hc["right_diseases"].where(hc["right_diseases"].astype(str).str.len() > 0, hc["right_trait"])

    # Summarize per (symbol, trait_or_disease)
    ranked = (
        hc.sort_values("h4", ascending=False)
        .groupby(["symbol", "trait_or_disease"], as_index=False)
        .agg(
            max_h4=("h4", "max"),
            max_clpp=("clpp", "max"),
            n_coloc_loci=("left_credible_set_id", "nunique"),
            qtl_contexts=("qtl_context", lambda x: " | ".join(list(dict.fromkeys(x))[:4])),
            right_studies=("right_study_id", lambda x: " | ".join(list(dict.fromkeys(x))[:3])),
            lead_variants=("left_lead_variant", lambda x: " | ".join(list(dict.fromkeys(x))[:3])),
            beta_sign_avg=("beta_ratio_sign_avg", "mean"),
        )
        .sort_values(["max_h4", "n_coloc_loci"], ascending=[False, False])
    )

    # Attach mouse phenotype count & labels for comparison
    mouse_sum = (
        mouse.groupby("symbol", as_index=False)
        .agg(
            n_mouse_phenotypes=("phenotype_label", "count"),
            mouse_classes=("phenotype_classes", lambda x: "; ".join(sorted(set(p.strip() for s in x.dropna() for p in s.split(";") if p.strip())))),
        )
    )
    ranked = ranked.merge(mouse_sum, on="symbol", how="left")
    ranked["n_mouse_phenotypes"] = ranked["n_mouse_phenotypes"].fillna(0).astype(int)
    ranked["category"] = ranked["symbol"].map(lambda s: MANIFEST_BY_SYMBOL[s].category if s in MANIFEST_BY_SYMBOL else "")
    ranked["axis"] = ranked["symbol"].map(lambda s: MANIFEST_BY_SYMBOL[s].axis if s in MANIFEST_BY_SYMBOL else "")
    ranked["human_specific_note"] = ranked["symbol"].map(lambda s: MANIFEST_BY_SYMBOL[s].human_specific_note if s in MANIFEST_BY_SYMBOL else "")

    ranked.to_csv(E2_DIR / "engine2_ranked_human_colocs.csv", index=False)

    # 2. Also summarize L2G GWAS credible sets (self_l2g_score >= 0.5)
    gwas_l2g = cs[(cs["study_type"] == "gwas") & (cs["self_l2g_score"].fillna(0) >= 0.5)].copy()
    gwas_l2g.to_csv(E2_DIR / "engine2_gwas_l2g_credible_sets.csv", index=False)

    # 3. Gene-level summary combining Open Targets + GTEx v8 + mouse comparison
    eqtl_sum = (
        eqtls.sort_values("pValue")
        .groupby("symbol", as_index=False)
        .agg(
            gtex_n_eqtl_tissues=("tissueSiteDetailId", "nunique"),
            gtex_top_eqtl_tissue=("tissueSiteDetailId", "first"),
            gtex_min_eqtl_p=("pValue", "min"),
            gtex_top_eqtl_nes=("nes", "first"),
        )
    )
    coloc_gene_sum = (
        ranked.groupby("symbol", as_index=False)
        .agg(
            n_coloc_traits_h4_80=("trait_or_disease", "nunique"),
            top_coloc_trait=("trait_or_disease", "first"),
            max_coloc_h4=("max_h4", "max"),
        )
    )
    gene_summary = (
        targets.merge(mouse_sum, on="symbol", how="left")
        .merge(eqtl_sum, on="symbol", how="left")
        .merge(coloc_gene_sum, on="symbol", how="left")
    )
    gene_summary["n_mouse_phenotypes"] = gene_summary["n_mouse_phenotypes"].fillna(0).astype(int)
    gene_summary.to_csv(E2_DIR / "engine2_gene_summary.csv", index=False)

    print(f"Unique (gene, trait) colocalizations with H4>=0.80: {len(ranked)} across {ranked['symbol'].nunique()} genes")
    print(f"GWAS credible sets with self L2G>=0.50: {len(gwas_l2g)}")
    print("\nTop 25 genes by number of colocalized traits (H4>=0.80):")
    print(gene_summary.sort_values("n_coloc_traits_h4_80", ascending=False)[
        ["symbol", "axis", "n_mouse_phenotypes", "gtex_n_eqtl_tissues", "gtex_top_eqtl_tissue", "n_coloc_traits_h4_80", "top_coloc_trait", "max_coloc_h4"]
    ].head(30).to_string(index=False))


if __name__ == "__main__":
    main()
