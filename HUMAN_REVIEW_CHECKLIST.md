# Human Author Pre-Submission Review Checklist (`MANUSCRIPT.md` / `MANUSCRIPT.tex`)

**Author:** Noah Jared Sherman (ORCID: `0009-0008-4993-1232`; `noah.sherman@icloud.com`)  
**Purpose:** Before submitting this preprint under your name, read and verify these plain-English summaries, key numbers, limitations, and exact claims.

---

## 1. Core Study Scope (Check These Headline Numbers)
- **What we did:** Computationally integrated 3 public human datasets across a curated **61-gene endocannabinoidome (eCBome)** list + **8 negative control genes** across all **11 human organ systems**.
- **Single-cell RNA atlas (Engine 1):** `2,889,386` primary human cells (`113` studies, `1,016` unique donors, `7,785` pseudobulks, `374` cell types, `68` disease states) from **CZ CELLxGENE Census (`2025-11-08`)** + **`281` spatial Visium sections (`612,054` spots, `163` donors)**.
- **Human Genetics (Engine 2):** **Open Targets Platform (`26.12.0`)** (`8,605` credible sets, `55,761` colocalizations, `1,904` unique gene–trait colocalizations at `H4 >= 0.80`) + **GTEx `gtex_v8`** (`25,198` cis-eQTLs across `60` genes and `46` tissues). After Locus-to-Gene (L2G) auditing across `5,082` colocalized GWAS credible sets, **`902` LD-hitchhiking / trans-pQTL pairs were rejected**, leaving **`887` Rank-1 L2G causal colocalizations across `49` genes**.
- **De novo partner networks (Engine 3):** `420,680` cells across `6` cell lineages (`liver_hepatocyte`, `gut_enterocyte`, `brain_microglia`, `brain_neuron`, `lung_macrophage`, `kidney_proximal_tubule`) testing `18,462` protein-coding genes after strict donor deduplication (`n = 78` brain donors instead of `466` repeated region rows), yielding `7,925` edges and `528` study-replicated pairs.

---

## 2. Top Candidate Claims to Review Personally
All biological hits below are **computational discoveries / hypotheses** awaiting wet-lab confirmation (each has a test protocol in `NOVEL_DISCOVERIES.md`):

1. **Rank #1 — `NAPEPLD`–`GRAMD2B` (`Tdark`) & Microglial `ABHD12`–`GRAMD2B`:**
   - **Claim:** Uncharacterized ER–PM contact-site protein `GRAMD2B` co-expresses strongly with `NAPEPLD` (`r = +0.690, q = 3.1e-3`, `4/4` liver cohorts, `50` donors) and `ABHD12` (`r = +0.506, q = 5.3e-3`, `3/4` microglia cohorts, `78` donors), with `0` prior literature or STRING links to ECS enzymes.
   - **Check:** Do not describe it as biochemically proven lipid transport yet—the manuscript frames it as a hypothesis tested via ER–PM fractionation / PLA.
2. **Rank #2 — `DAGLB`–`ABCC4` (`MRP4`) Brain Efflux Coupling (+ Validated `DAGLB`–HDL/ApoA1 Genetics):**
   - **Claim:** Credits Zhou et al. (2018, *EJHG*, `PMID:29476167`) for discovering `DAGLB` eQTL links to HDL cholesterol; adds Rank-1 L2G generalization across `213` HDL, `144` ApoA1, and `2` ulcerative colitis loci (`0` mouse phenotypes) + a **new co-expression link between `DAGLB` and `ABCC4` (`MRP4`) across `7` brain cohorts** (`r = +0.587, q = 5.97e-6`, `0` prior papers).
3. **Rank #3 — `ABHD12`–`C1orf115` (`RDD1`, `Tdark`) Brain–Gut Trafficking Partner:**
   - **Claim:** Credits `C1orf115`'s published roles in `ABCB1` endocytosis and `ABCA1` enteric cholesterol efflux (Kang et al., 2025, *CMLS*), while identifying a new cross-organ link to `ABHD12` (`r = +0.535, q = 5.7e-4` across `6` brain/gut cohorts).
4. **Rank #4 — `GDPD1` (`GDE4`) Human Cis-QTL Pleiotropy (`O-16:0/20:4`, `HbA1c`, Leukocytes):**
   - **Claim:** Credits test-tube biochemistry under alias `GDE4` (Tsuboi et al., 2015; Kitakaze et al., 2021) and public metabolome GWAS (Cadby et al., 2022; Karjalainen et al., 2024), while highlighting unified human Rank-1 L2G genetics (`16` GTEx tissues, `H4 = 0.93–1.00`) despite `0` mouse phenotypes.
5. **Rank #5 — Podocyte NAE $\to$ Proximal Convoluted Tubule `TRPV1`/`PPARA` Kidney Circuit:**
   - **Claim:** Podocytes rank highest as NAE senders paired with `TRPV1`/`PPARA` tubule receivers (`circuit_score = 3.635, FDR = 1.56e-4`, suspension-consistent) + `16` kidney Visium spatial sections (`87.5%` positive for `NAE->TRPV2/4`).
6. **Secondary Pairs (#6–#8) & Disease Rewiring (`6` Strict Hits):**
   - `ABHD12`–`SLC45A4` (`r = +0.740`, `7/7` brain cohorts), `FAAH`–`SLC38A10` (`r = +0.560`, `8` liver/kidney studies), and `ABHD6`–`GPR155` (`LYCHOS`) (`r = +0.480`, `12` neuron/kidney studies).
   - Disease rewiring hits include AD arterial endothelial NAE upregulation (`+0.381`), colonic polyp/adenoma `TRPA1` loss in goblet cells (`-0.732 / -1.727`), COVID-19 chaperone increases, and ciliated-cell `TRPV4` increase in respiratory failure donors (digestive-system cohort slice).

---

## 3. Known Limitations You Should Be Comfortable Defending
- **No wet-lab validation yet:** Every biological result is computational (partial Spearman correlation, GWAS/QTL colocalization, or Visium spatial co-localization).
- **Single-cell dropout & Visium resolution:** Sparse receptors (`GPR119`, `GPR6`, `HTR1A`) fail dropout thresholds in many tissues; Visium spots are `55 µm` wide (multicellular neighborhoods rather than single-cell contact).
- **AI Assistance Transparency:** `Gemini 4 Hydrogen` drafted code, ran queries, generated figures, and drafted text under your supervision. Verify that you understand and agree with the claims before clicking **Submit** on bioRxiv/OSF/Zenodo.
