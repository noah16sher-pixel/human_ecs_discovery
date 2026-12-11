"""Generate publication-quality multi-panel figures for the Human Endocannabinoidome manuscript."""

from __future__ import annotations

import json
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parent.parent
RESULTS = ROOT / "results"
FIG_DIR = ROOT / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 9,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 300,
})


def make_fig1():
    circ = pd.read_csv(RESULTS / "engine1" / "engine1_replicated_circuits.csv")
    circ = circ[circ["sender_cell_vs_nuc_consistent"] & circ["receiver_cell_vs_nuc_consistent"]].copy()
    rw = pd.read_csv(RESULTS / "engine1" / "engine1_disease_rewiring.csv")
    sp = pd.read_csv(RESULTS / "engine1" / "engine1_spatial_organ_summary.csv")

    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.2), gridspec_kw={"width_ratios": [1.25, 1.0, 1.1]})

    # Panel A: Top consistent circuit per organ system (plus top kidney podocyte->PT)
    top_org = (
        circ.sort_values("circuit_score", ascending=False)
        .groupby("organ_system", as_index=False)
        .first()
        .sort_values("circuit_score", ascending=True)
    )
    labels = [
        f"{r['organ_system'][3:]}: {r['cell_type_sender'][:16]} ({r['lipid_axis']}) → {r['cell_type_receiver'][:16]} ({r['receptor']})"
        for _, r in top_org.iterrows()
    ]
    colors = ["#2b5c8f" if ax == "NAE" else "#c95b3c" for ax in top_org["lipid_axis"]]
    y = np.arange(len(top_org))
    axes[0].barh(y, top_org["circuit_score"], color=colors, edgecolor="none", height=0.68)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(labels, fontsize=8)
    axes[0].set_xlabel("Composite Circuit Enrichment Score (Δz_sender + Δz_receiver)")
    axes[0].set_title("A. Top Replicated Circuits Across Organ Systems")
    for i, (_, r) in enumerate(top_org.iterrows()):
        axes[0].text(r["circuit_score"] + 0.06, i, f"q={r['combined_fdr']:.1e}", va="center", fontsize=7.5)
    axes[0].set_xlim(0, top_org["circuit_score"].max() + 1.1)

    # Panel B: Within-dataset matched disease rewiring (strict_pass)
    wm = rw[rw["strict_pass"] & (rw["design_type"] == "within_dataset_matched")].sort_values("delta_disease_minus_normal")
    y2 = np.arange(len(wm))
    lbl2 = [
        f"{r['disease']}\n{r['cell_type'].replace('endothelial cell of artery', 'arterial endothelial')} [{r['metric'].replace('rec_z__', '').replace('_z', '')}]"
        for _, r in wm.iterrows()
    ]
    c2 = ["#b83a2d" if d < 0 else "#2a7b5c" for d in wm["delta_disease_minus_normal"]]
    axes[1].barh(y2, wm["delta_disease_minus_normal"], color=c2, height=0.62)
    axes[1].axvline(0, color="#444444", lw=0.8, ls="--")
    axes[1].set_yticks(y2)
    axes[1].set_yticklabels(lbl2, fontsize=7.8)
    axes[1].set_xlabel("Disease − Normal Δz (within-dataset matched)")
    axes[1].set_title("B. Strict-Pass Human Disease Rewiring (FDR < 0.05)")
    for i, (_, r) in enumerate(wm.iterrows()):
        d = r["delta_disease_minus_normal"]
        offset = 0.06 if d >= 0 else -0.06
        ha = "left" if d >= 0 else "right"
        axes[1].text(d + offset, i, f"q={r['q_value']:.3f}", va="center", ha=ha, fontsize=7.5)
    axes[1].set_xlim(-2.65, 2.35)

    # Panel C: Spatial co-localization across 281 human Visium sections
    sp_f = sp[sp["n_sections"] >= 4].copy()
    axes[2].scatter(
        sp_f["frac_positive_z"] * 100,
        sp_f["mean_spatial_z"],
        s=np.clip(sp_f["n_sections"] * 3.5, 20, 260),
        c=["#2b5c8f" if "NAE" in s else "#c95b3c" for s in sp_f["sender_axis"]],
        alpha=0.75,
        edgecolors="white",
        linewidth=0.6,
    )
    axes[2].axhline(0, color="#888888", lw=0.7, ls="--")
    axes[2].set_xlabel("% Human Visium Sections with Positive Spatial Z")
    axes[2].set_ylabel("Mean Spatial Permutation Z-Score")
    axes[2].set_title("C. Spatial Co-Localization (281 Sections)")
    highlights = [
        ("10_integumentary_adipose", "NAE_synth", "TRPV3", "Skin NAE→TRPV3 (n=25)", (54, 8.15)),
        ("10_integumentary_adipose", "NAE_synth", "PPARA", "Skin NAE→PPARA (n=25)", (50, 4.45)),
        ("02_digestive", "NAE_synth", "PPARG", "Gut NAE→PPARG (n=33)", (43, 3.35)),
        ("03_respiratory", "NAE_synth", "TRPV1", "Lung NAE→TRPV1 (n=27)", (41, 2.55)),
        ("04_cardiovascular", "NAE_synth", "PPARA", "Heart NAE→PPARA (n=70)", (39, 1.85)),
        ("06_urinary", "2AG_synth", "TRPV2", "Kidney 2AG→TRPV2 (n=16)", (39, 1.15)),
    ]
    for org, ax_name, rec, txt, (tx, ty) in highlights:
        m = sp_f[(sp_f["organ_system"] == org) & (sp_f["sender_axis"] == ax_name) & (sp_f["receptor"] == rec)]
        if not m.empty:
            r0 = m.iloc[0]
            axes[2].annotate(
                txt,
                xy=(r0["frac_positive_z"] * 100, r0["mean_spatial_z"]),
                xytext=(tx, ty),
                fontsize=7.3,
                arrowprops=dict(arrowstyle="-", color="#444444", lw=0.6),
            )
    axes[2].set_xlim(35, 108)
    axes[2].set_ylim(-1.0, 9.2)

    plt.tight_layout()
    fig.savefig(FIG_DIR / "fig1_11organ_circuits_spatial.png", dpi=300)
    fig.savefig(FIG_DIR / "fig1_11organ_circuits_spatial.pdf")
    plt.close(fig)


def make_fig2():
    aud = pd.read_parquet(RESULTS / "engine2" / "opentargets_colocs_l2g_audited.parquet")
    gs = pd.read_csv(RESULTS / "engine2" / "engine2_gene_summary.csv")
    r1 = pd.read_csv(RESULTS / "engine2" / "engine2_l2g_rank1_causal_colocs.csv")

    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2))

    # Panel A: Self L2G vs Top L2G at H4>=0.80 colocalized loci (separating Rank-1 causal vs LD hitchhikers)
    sub = aud.dropna(subset=["top_l2g_score"]).copy()
    # Deduplicate by (symbol, trait_or_disease) taking max_h4 row
    sub_u = sub.sort_values("h4", ascending=False).drop_duplicates(subset=["symbol", "trait_or_disease"])
    causal = sub_u[sub_u["is_l2g_rank1"]]
    hitch = sub_u[~sub_u["is_l2g_rank1"]]

    axes[0].scatter(hitch["top_l2g_score"], hitch["self_l2g_score"], s=14, color="#c95b3c", alpha=0.35, label=f"LD-hitchhiking / trans rejected (n={len(hitch)})")
    axes[0].scatter(causal["top_l2g_score"], causal["self_l2g_score"], s=18, color="#2b5c8f", alpha=0.55, label=f"Rank-1 L2G causal eCBome (n={len(causal)})")
    axes[0].plot([0, 1], [0, 1], ls="--", color="#333333", lw=0.8)
    axes[0].set_xlabel("Top Locus L2G Causal Score (Any Gene)")
    axes[0].set_ylabel("eCBome Gene L2G Score")
    axes[0].set_title("A. L2G Deconvolution of 1,904 Colocalized Pairs (H4 ≥ 0.80)")
    axes[0].legend(frameon=False, fontsize=8, loc="upper left")

    ann_pts = [
        ("ABHD6", "aspartate aminotransferase", "ABHD6→AST/ALT", (0.28, 0.94)),
        ("GPR6", "cystatin C", "GPR6→Cystatin C", (0.44, 0.85)),
        ("DAGLB", "high density lipoprotein", "DAGLB→HDL", (0.18, 0.76)),
        ("ABHD12B", "sodium measurement", "ABHD12B→Sodium", (0.42, 0.68)),
        ("GDPD1", "leukocyte quantity", "GDPD1→Leukocyte", (0.12, 0.56)),
    ]
    for sym, pat, lbl, (tx, ty) in ann_pts:
        m = causal[(causal["symbol"] == sym) & (causal["trait_or_disease"].str.contains(pat, case=False, na=False))]
        if not m.empty:
            r0 = m.iloc[0]
            axes[0].annotate(lbl, xy=(r0["top_l2g_score"], r0["self_l2g_score"]),
                             xytext=(tx, ty),
                             fontsize=7.5, fontweight="bold",
                             arrowprops=dict(arrowstyle="-", color="#222222", lw=0.6))
    h_ann = [
        ("GPR18", "Crohn", "GPR18/UBAC2 (Crohn)", (0.04, 0.14)),
        ("ABHD6", "glaucoma", "ABHD6/FLNB (Glaucoma)", (-0.15, 0.18)),
        ("SLC27A4", "hypothyroidism", "SLC27A4/HABP2", (-0.25, 0.08)),
    ]
    for sym, pat, lbl, (dx, dy) in h_ann:
        m = hitch[(hitch["symbol"] == sym) & (hitch["trait_or_disease"].str.contains(pat, case=False, na=False))]
        if not m.empty:
            r0 = m.iloc[0]
            axes[0].annotate(lbl, xy=(r0["top_l2g_score"], r0["self_l2g_score"]),
                             xytext=(r0["top_l2g_score"] + dx, r0["self_l2g_score"] + dy),
                             fontsize=7.2, color="#8f2414",
                             arrowprops=dict(arrowstyle="-", color="#8f2414", lw=0.6))

    # Panel B: Beyond-rodent comparison (n_mouse_phenotypes vs Rank-1 L2G traits)
    r1_cnt = r1.groupby("symbol", as_index=False).agg(n_r1_traits=("trait_or_disease", "nunique"), max_l2g=("max_self_l2g", "max"))
    mrg = gs.merge(r1_cnt, on="symbol", how="left").fillna({"n_r1_traits": 0, "max_l2g": 0})
    axes[1].scatter(
        mrg["n_mouse_phenotypes"],
        mrg["n_r1_traits"],
        s=np.clip(mrg["gtex_n_eqtl_tissues"].fillna(1) * 12, 25, 220),
        c=mrg["max_l2g"],
        cmap="viridis",
        alpha=0.85,
        edgecolors="#222222",
        linewidth=0.5,
    )
    axes[1].set_xlabel("Recorded Mouse Phenotypes in Open Targets / IMPC")
    axes[1].set_ylabel("Human Rank-1 L2G Colocalized Traits (H4 ≥ 0.80)")
    axes[1].set_title("B. Human Genetic Signals Beyond Rodent Phenotypes")
    cbar = fig.colorbar(axes[1].collections[0], ax=axes[1], shrink=0.82)
    cbar.set_label("Max Self L2G Score", fontsize=8.5)
    for sym, (tx, ty) in [
        ("DAGLB", (2.5, 98)), ("ABHD6", (5.5, 16)), ("MGLL", (3.5, -5)),
        ("GDPD1", (2.5, 36)), ("FAAH2", (6.5, 25)), ("GPR6", (5.5, 7)),
        ("CYP2J2", (10.5, 3)), ("FABP1", (11.5, 23)), ("PPARG", (34, 169)),
    ]:
        row = mrg[mrg["symbol"] == sym]
        if not row.empty:
            r0 = row.iloc[0]
            axes[1].annotate(sym, xy=(r0["n_mouse_phenotypes"], r0["n_r1_traits"]),
                             xytext=(tx, ty),
                             fontsize=7.6, fontweight="bold" if r0["n_mouse_phenotypes"] <= 6 else "normal",
                             arrowprops=dict(arrowstyle="-", color="#555555", lw=0.5))
    axes[1].set_xlim(-3, 54)

    plt.tight_layout()
    fig.savefig(FIG_DIR / "fig2_causal_genetics_l2g_audit.png", dpi=300)
    fig.savefig(FIG_DIR / "fig2_causal_genetics_l2g_audit.pdf")
    plt.close(fig)


def make_fig3():
    e3 = pd.read_csv(RESULTS / "engine3" / "engine3_annotated_partners.csv")
    e3_all = pd.read_parquet(RESULTS / "engine3" / "engine3_all_significant_coexpr.parquet")

    fig, axes = plt.subplots(1, 2, figsize=(14.5, 5.2), gridspec_kw={"width_ratios": [1.15, 1.05]})

    # Panel A: Partial correlation vs -log10(q) across replicated target-class partners
    tdl_colors = {"Tdark": "#7b3294", "Tbio": "#2b5c8f", "Tchem": "#008837", "Tclin": "#d95f02"}
    e3["neg_log10_q"] = -np.log10(np.clip(e3["min_q_value"], 1e-12, 1.0))
    for tdl, col in tdl_colors.items():
        sub = e3[e3["pharos_tdl"].fillna("Tbio") == tdl]
        axes[0].scatter(sub["mean_partial_r"], sub["neg_log10_q"], s=sub["n_lineages"] * 38, color=col, alpha=0.75, label=f"{tdl} (n={len(sub)})", edgecolors="white", lw=0.4)
    unann = e3[e3["pharos_tdl"].isna()]
    axes[0].scatter(unann["mean_partial_r"], unann["neg_log10_q"], s=18, color="#999999", alpha=0.4, label="Other")

    axes[0].axvline(0, color="#666666", lw=0.7, ls="--")
    axes[0].set_xlabel("Donor-Deduplicated Partial Spearman r")
    axes[0].set_ylabel(r"$-\log_{10}(\mathrm{min\ BH\ } q\mathrm{-value})$")
    axes[0].set_title("A. De Novo Replicated ECS Partners by Pharos TDL")
    axes[0].legend(frameon=False, fontsize=8, loc="upper left")

    for bait, cand, lbl, (tx, ty) in [
        ("NAPEPLD", "GRAMD2B", "NAPEPLD–GRAMD2B", (0.12, 4.35)),
        ("DAGLB", "ABCC4", "DAGLB–ABCC4", (0.18, 6.25)),
        ("ABHD12", "C1orf115", "ABHD12–C1orf115", (0.04, 3.25)),
        ("FAAH", "SLC38A10", "FAAH–SLC38A10", (0.06, 2.35)),
        ("ABHD12", "SLC45A4", "ABHD12–SLC45A4", (0.28, 8.75)),
        ("ABHD12", "RAB7A", "ABHD12–RAB7A", (0.30, 9.95)),
        ("ABHD6", "GPR155", "ABHD6–GPR155", (0.05, 5.20)),
    ]:
        m = e3[(e3["ecs_bait_gene"] == bait) & (e3["candidate_gene"] == cand)]
        if not m.empty:
            r0 = m.iloc[0]
            axes[0].annotate(lbl, xy=(r0["mean_partial_r"], r0["neg_log10_q"]),
                             xytext=(tx, ty),
                             fontsize=7.3, fontweight="bold",
                             arrowprops=dict(arrowstyle="-", color="#333333", lw=0.6))
    axes[0].set_ylim(1.7, 11.2)

    # Panel B: Cross-lineage heatmap of top multi-lineage + top single-lineage novel partners
    focus_pairs = [
        ("NAPEPLD", "GRAMD2B"),
        ("ABHD12", "GRAMD2B"),
        ("DAGLB", "ABCC4"),
        ("ABHD12", "C1orf115"),
        ("FAAH", "SLC38A10"),
        ("ABHD6", "GPR155"),
        ("ABHD12", "SLC22A23"),
        ("ABHD12", "RAB12"),
        ("DAGLB", "VPS13D"),
        ("GDE1", "FAM20B"),
        ("ABHD12", "SLC45A4"),
        ("GDE1", "ABHD15"),
    ]
    lins = ["liver_hepatocyte", "gut_enterocyte", "brain_microglia", "brain_neuron", "lung_macrophage", "kidney_proximal_tubule"]
    lin_short = ["Liver\nHep", "Gut\nEnt", "Brain\nMic", "Brain\nNeu", "Lung\nMac", "Kidney\nPT"]
    mat = np.full((len(focus_pairs), len(lins)), np.nan)
    for i, (b, c) in enumerate(focus_pairs):
        for j, ln in enumerate(lins):
            sub = e3_all[(e3_all["ecs_bait_gene"] == b) & (e3_all["candidate_gene"] == c) & (e3_all["lineage"] == ln)]
            if not sub.empty:
                mat[i, j] = sub["partial_r"].iloc[0]

    cmap = plt.cm.RdBu_r.copy()
    cmap.set_bad(color="#f0f0f0")
    im = axes[1].imshow(mat, cmap=cmap, vmin=-0.8, vmax=0.8, aspect="auto")
    axes[1].set_xticks(np.arange(len(lins)))
    axes[1].set_xticklabels(lin_short, fontsize=8)
    axes[1].set_yticks(np.arange(len(focus_pairs)))
    axes[1].set_yticklabels([f"{b} ↔ {c}" for b, c in focus_pairs], fontsize=8)
    axes[1].set_title("B. Cross-Lineage Conservation of Top De Novo Partners")
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            if np.isfinite(mat[i, j]):
                axes[1].text(j, i, f"{mat[i, j]:.2f}", ha="center", va="center", fontsize=7.2, color="white" if abs(mat[i, j]) > 0.45 else "black")
    cbar = fig.colorbar(im, ax=axes[1], shrink=0.82)
    cbar.set_label("Partial Spearman r", fontsize=8.5)

    plt.tight_layout()
    fig.savefig(FIG_DIR / "fig3_engine3_partner_network.png", dpi=300)
    fig.savefig(FIG_DIR / "fig3_engine3_partner_network.pdf")
    plt.close(fig)


def make_fig4():
    with open(RESULTS / "pilot" / "pilot_validation_report.json") as f:
        pilot = json.load(f)
    with open(RESULTS / "novelty_human_fulltext_audit.json") as f:
        nov = json.load(f)
    with open(RESULTS / "novelty_audit_log.json") as f:
        nov_all = json.load(f)

    fig, axes = plt.subplots(1, 2, figsize=(13.5, 4.8))

    # Panel A: Positive vs negative controls (-log10 p)
    pcs = [r for r in pilot["positive_controls_sc"] if "p_value" in r]
    ncs = [pilot["negative_controls_sc"]["Liver_Hepatocyte_HBB_neg"], pilot["negative_controls_sc"]["Brain_Neuron_HBB_neg"]]
    items = pcs + ncs
    names = [r.get("name", f"Neg_{r['gene']}") for r in pcs] + ["Liver_Hep_HBB (Neg)", "Brain_Neu_HBB (Neg)"]
    vals = [-np.log10(max(r["p_value"], 1e-16)) for r in items]
    cols = ["#2b5c8f"] * len(pcs) + ["#999999"] * len(ncs)
    y = np.arange(len(items))
    axes[0].barh(y, vals, color=cols, height=0.65)
    axes[0].axvline(-np.log10(0.05), color="#b83a2d", ls="--", lw=0.9, label="p = 0.05")
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(names, fontsize=7.8)
    axes[0].set_xlabel(r"$-\log_{10}(p\mathrm{-value})$ (Within-Donor Centered t-Test)")
    axes[0].set_title("A. Pilot Positive & Negative Controls (0/900 Perm FDR FP)")
    axes[0].legend(frameon=False, fontsize=8)

    # Panel B: Literature novelty comparison (Calibrated Ranks #1-5 vs prior benchmarks & rejected controls)
    bench = [x for x in nov_all if x["query_id"] == "CNR1_obesity_benchmark"][0]["checks"]
    daglb_abcc4 = [x for x in nov_all if x["query_id"] == "DAGLB_ABCC4_microglia"][0]["checks"]
    mrp4_pair = [c for c in daglb_abcc4 if c["terms"] == ["DAGLB", "MRP4"]][0]
    selected = [
        ("Rank #1: NAPEPLD + GRAMD2B", next(x for x in nov if x["query_id"] == "01_NAPEPLD_GRAMD2B_human")),
        ("Rank #2: DAGLB + MRP4 (ABCC4)", mrp4_pair),
        ("Rank #3: ABHD12 + C1orf115", next(x for x in nov if x["query_id"] == "02_ABHD12_C1orf115_human")),
        ("Rank #4: GDPD1 + plasmalogen", next(x for x in nov if x["query_id"] == "04b_GDPD1_plasmalogen_human")),
        ("Rank #5: Podocyte NAPEPLD+TRPV1", next(x for x in nov if x["query_id"] == "13_Podocyte_NAPEPLD_TRPV1")),
        ("Rejected: ABHD6 + AST/ALT", next(x for x in nov if x["query_id"] == "06b_ABHD6_aminotransferase_human")),
        ("Rejected: ABHD12B + sodium", next(x for x in nov if x["query_id"] == "15_ABHD12B_sodium_human")),
        ("Benchmark: CNR1 + obesity", bench[0]),
        ("Benchmark: FAAH + anxiety", bench[1]),
    ]
    y2 = np.arange(len(selected))
    pm_c = [np.log10(1 + d["pubmed_count"]) for _, d in selected]
    pmc_c = [np.log10(1 + d["pmc_fulltext_count"]) for _, d in selected]
    epmc_c = [np.log10(1 + (d["europepmc_count"] or 0)) for _, d in selected]
    h = 0.25
    axes[1].barh(y2 - h, pm_c, height=h, color="#2b5c8f", label="PubMed (TiAb)")
    axes[1].barh(y2, pmc_c, height=h, color="#2a7b5c", label="NCBI PMC Full-Text")
    axes[1].barh(y2 + h, epmc_c, height=h, color="#d95f02", label="Europe PMC")
    axes[1].axvline(np.log10(1 + 2), color="#333333", ls="--", lw=0.9, label="Gate 4 Cutoff (≤ 2 papers)")
    axes[1].set_yticks(y2)
    axes[1].set_yticklabels([n for n, _ in selected], fontsize=8)
    axes[1].set_xlabel(r"$\log_{10}(1 + \mathrm{Human\ Paper\ Count})$")
    axes[1].set_title("B. Gate 4 Automated Literature Novelty Verification")
    axes[1].legend(frameon=False, fontsize=7.5, loc="lower right")

    plt.tight_layout()
    fig.savefig(FIG_DIR / "fig4_validation_and_novelty_funnel.png", dpi=300)
    fig.savefig(FIG_DIR / "fig4_validation_and_novelty_funnel.pdf")
    plt.close(fig)


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("Generated all 4 figures in", FIG_DIR)
