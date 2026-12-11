# Falsified & Rejected Hypotheses Log

Every candidate signal that failed Gate 1 (statistical/control calibration), Gate 2 (cross-study replication, suspension consistency, or LD-causal attribution), or Gate 4 (automated literature novelty) is documented below with exact quantitative rejection evidence.

---

## 1. Engine 1 Single-Cell Candidates Rejected for Assay, Batch, or Sparsity Artifacts (Gate 1 & Gate 2)

### A. Cross-Dataset Disease Rewiring Zero-Inflation Artifacts (`84 / 114` Nominal Hits Rejected)
When comparing `disease` vs `normal` cohorts across **different datasets (`design_type = cross_dataset`)**, dataset-level differences in dropout and z-score skewness generated `84` spurious `q < 0.05` hits where the target receptor was essentially undetected (`mean_det < 0.03`). All `84` were **REJECTED** by our strict detection (`>= 3%`) and effect-size (`|delta| >= 0.25`) filter in `scripts/04b_analyze_engine1_circuits.py` (`results/engine1/engine1_disease_rewiring.csv`, `strict_pass == False`). Representative rejected hypotheses:

| Organ System | Disease | Cell Type | Rejected Metric | Design Type | Mean Det (Dis / Norm) | $\Delta$ | BH $q$-value | Rejection Reason |
|---|---|---|---|---|---|---|---|---|
| `07_reproductive` | Breast cancer | `endothelial cell` | `rec_z__HTR1A` | `cross_dataset` | `0.0000 / 0.0000` | `+0.1217` | `8.3e-5` | **0% detection in both cohorts**; pure dataset-level z-score zero-inflation shift |
| `07_reproductive` | Breast cancer | `macrophage` | `rec_z__HTR1A` | `cross_dataset` | `0.0000 / 0.0001` | `-0.0292` | `8.3e-5` | `<0.01%` detection & trivial delta (`|-0.029| < 0.25`) |
| `07_reproductive` | Breast cancer | `endothelial cell` | `rec_z__GPR55` | `cross_dataset` | `0.0003 / 0.0006` | `+0.9066` | `8.3e-5` | `<0.06%` detection; driven by outlier z-score variance in single dataset |
| `07_reproductive` | Breast cancer | `fibroblast` | `rec_z__CNR2` | `cross_dataset` | `0.0009 / 0.0009` | `+0.6833` | `8.3e-5` | `<0.1%` detection |
| `07_reproductive` | Prostatic acinar adenocarcinoma | `pericyte` | `rec_z__GPR55` | `cross_dataset` | `0.0000 / 0.0000` | `+0.2001` | `9.3e-5` | `0%` detection in both cohorts |
| `01_nervous` | COVID-19 | `oligodendrocyte` | `rec_z__CNR1` | `cross_dataset` | `0.0123 / 0.0012` | `-0.6901` | `1.76e-4` | `<1.3%` detection (`< 3%` floor) + cross-dataset confounding |
| `10_integumentary_adipose` | Melanoma | `T cell` | `rec_z__CNR2` | `cross_dataset` | `0.0020 / 0.0133` | `-0.3727` | `2.60e-4` | `<1.4%` detection |

### B. `cell` vs `nucleus` Suspension-Inconsistent Sender–Receiver Circuits (`52 / 475` Circuits Rejected)
Out of `475` healthy circuits reaching `q < 0.05` across `>= 2` studies, **`52` circuits failed** directional consistency between single-cell (`cell`) and single-nucleus (`nucleus`) suspensions (`results/engine1/engine1_replicated_circuits.csv`, `sender_cell_vs_nuc_consistent == False` or `receiver_cell_vs_nuc_consistent == False`):

| Organ System | Sender Cell Type | Axis | Receiver Cell Type | Receptor | Circuit Score | Failed Component | Rejection Reason |
|---|---|---|---|---|---|---|---|
| `06_urinary` | `podocyte` | `NAE` | `B cell` | `GPR18` | `3.1079` | `receiver_cell_vs_nuc_consistent = False` | `GPR18` enrichment in renal B cells reverses between `cell` and `nucleus` assays |
| `10_integumentary_adipose` | `macrophage` | `2AG` | `mural cell` / `pericyte` / `melanocyte` | `CNR1` / `TRPV2` | `2.41–3.06` | `sender_cell_vs_nuc_consistent = False` | Macrophage 2-AG net score inconsistent across dissociation vs nuclear prep |
| `11_sensory` | `retinal rod cell` / `Mueller cell` | `2AG` / `NAE` | `amacrine cell` / `retinal rod cell` | `CNR1` / `PPARA` | `2.42–2.95` | `sender_cell_vs_nuc_consistent = False` | Retinal rod cell `2AG` sender score sensitive to `cell` vs `nucleus` nuclear RNA capture |

### C. Pilot Negative Control & Naive Statistical Method Rejections (`VALIDATION_BENCHMARKS.md`)
- **Unpaired cross-dataset Mann-Whitney U (REJECTED):** Produced `288 / 500` false positives (`57.6%`) at BH FDR `< 0.05` under colon label permutation due to dataset depth & cell-type composition imbalance.
- **Paired within-donor Wilcoxon signed-rank on `expr(ct) - mean(other_cts)` (REJECTED):** Produced `50 / 425` false positives in colon because comparing a sparse right-skewed single cell type against the average of $k-1$ cell types violates Wilcoxon's symmetry-around-zero assumption. Replaced with within-`(dataset_id, donor_id)` centered one-sample t-tests (`0 / 900` FDR false positives).

---

## 2. Engine 2 Genetic Colocalizations Rejected as LD-Hitchhiking or Trans-Artifacts (Gate 2)

Our batch Open Targets 26.12.0 L2G causal audit (`scripts/03c_l2g_causal_audit.py`, auditing `5,082` unique colocalized GWAS credible sets at `H4 >= 0.80`; `results/engine2/engine2_ld_hitchhiking_rejected.csv`) caught multiple high-`H4` eQTL–GWAS colocalizations where a **neighboring gene** — not the eCBome gene — is the true L2G causal driver:

| eCBome Gene | Apparent Trait / Disease | Max `H4` | Self L2G | True Top L2G Causal Gene (Score) | Locus / Mechanism of False Signal |
|---|---|---|---|---|---|
| `GPR18` | Crohn disease / IBD (`13q32.3`) | `1.000` / `0.996` | `0.147` / `0.087` | `UBAC2` (`0.456`), `GPR183` (`0.351`), `TM9SF2` (`0.466`) | **LD hitchhiking:** `GPR18` lies immediately adjacent to canonical IBD locus `GPR183`/`UBAC2`/`TM9SF2` at `chr13:99.0–99.5Mb` |
| `ABHD6` | Open-angle glaucoma / optic cup area (`3p14.3`) | `0.996` | `0.061` | `FLNB` (`0.627`), `DNASE1L3` (`0.124`) | **LD hitchhiking:** Cytoskeletal gene `FLNB` (`chr3:57.5–58.5Mb`) drives the glaucoma GWAS signal (`0.627` vs `0.061`) |
| `SLC27A4` | Hypothyroidism / Cardiac troponin / Eosinophil count / GSK3 | `1.000` | `0.000` | `HABP2` (`0.958`), `ARHGEF3` (`0.968`) | **Trans-pQTL / LD artifact:** `SLC27A4` (`chr9`) shows `self_L2G = 0.000`; GWAS loci are causally driven by `HABP2` (`chr10`) and `ARHGEF3` (`chr3`) |
| `GDE1` | MASLD (steatotic liver) / Insomnia (`16p12.3`) | `0.947` / `0.949` | `<0.07` | `GPRC5B` (`0.500` / `0.393`), `KNOP1` (`0.105`) | **LD hitchhiking:** `GPRC5B` at `chr16:19.6–20.1Mb` captures the causal L2G signal |
| `FABP5` | Venous thromboembolism (`UKB_PPP_EUR` pQTL) | `0.999` | `0.000` | `ZFPM2` (`0.480`) | **Trans-pQTL artifact:** `chr8:105.57Mb` (`ZFPM2`) acts in *trans* on plasma `FABP5` (`chr8:81.2Mb`) |
| `FAAH2` | Type 2 diabetes / Androgenetic alopecia (`Xp11.21`) | `0.875` / `0.908` | `0.286` / `0.159` | `ZXDA` (`0.566` / `0.797`), `NLRP2B` (`0.299`) | **LD ambiguity:** `ZXDA` outscores `FAAH2` by 2–5x at `chrX:57.4–58.4Mb` (contrast with `FAAH2` hypertension `L2G=0.639` and MCH `L2G=0.716` where `FAAH2` is Rank-1) |
| `GDPD3` | Multiple sclerosis / Blood pressure (`16p11.2`) | `0.9997` / `1.000` | `0.35` (BP) | `MAPK3` / `TBX6` region | **16p11.2 multi-gene LD block:** `GDPD3` sits in dense 16p11.2 CNV/LD block (`TBX6`, `MAPK3`, `YPEL3`) — requires regional fine-mapping caution |

---

## 3. Engine 3 De Novo Co-Expression Candidates Rejected for Cross-Lineage Sign Flip, Prefix Artifact, or Donor Pseudoreplication (Gate 2)

1. **`DAGLB` <-> `SLC6A6` (Taurine transporter):** Initially appeared as `n_lineages = 2` (`brain_microglia` + `brain_neuron`), but **flipped correlation sign** between lineages (`mean_partial_r = -0.031` despite `min_q = 0.00185`, `results/engine3/engine3_annotated_partners.csv` line 8) -> **REJECTED (failed directional consistency)**.
2. **Complement Genes (`C1RL`, `C1S`, `C4B`, `C2CD3`):** Initially matched an overly broad `"C1"`/`"C2"`/`"C4"` prefix meant for `C*orf*` uncharacterized ORFs (`liver_hepatocyte` `FAAH<->C1RL`). Tightened filter to strict `r"^C\d+orf\d+$"` regex, removing all complement/unrelated genes.
3. **Cross-Region Brain Donor Pseudoreplication (`n=466` -> `n=78`):** In initial `brain_neuron` runs, 7 brain-region Census datasets shared overlapping donor IDs (`466` `(dataset_id, donor_id)` rows across `78` unique human donors), inflating `q`-values (`q ~ 1e-41`). Enforced strict `drop_duplicates(subset=["donor_id"])` (`n = 78` independent human donors) in `scripts/05_engine3_denovo_partners.py` (`task-548`).

---

## 4. Candidates Rejected at Gate 4 Automated Literature Novelty Check (`> 2` Prior Human Full-Text Papers)

Verified via `scripts/06b_run_novelty_and_partner_genetics.py` and `scripts/06c_inspect_novelty_papers.py` (`results/novelty_audit_log.json`, `results/novelty_human_fulltext_audit.json`):

| Candidate Signal | PubMed (TiAb) | PMC Full-Text | Europe PMC | Rejection Reason |
|---|---|---|---|---|
| `CNR1` + `obesity` / `FAAH` + `anxiety` (Calibration Benchmark) | `76` / `232` | `1,527` / `3,569` | `1,962` / `2,697` | Canonical established biology (novelty control worked as intended) |
| `ABHD6` + `aminotransferase` (`L2G=0.89`, `H4=0.99998`) | `0` | `56` | `39` | Exceeds `0–2` full-text cap (co-mentioned in liver/metabolic GWAS/review full texts) |
| `ABHD12B` + `sodium` / `colorectal` (`L2G=0.80/0.48`, `H4=0.996/0.984`) | `0–1` | `27–29` | `24` | Exceeds `0–2` full-text cap |
| `CYP2J2` + `hemolytic anemia` / `erythrocyte` (`L2G=0.83`, `H4=0.998`) | `0–1` | `19–116` | `46–139` | Exceeds `0–2` full-text cap |
| `Myeloma` + `GPR55` (`Engine 1B q=0.017`) | `0` | `175` | `111` | Exceeds `0–2` full-text cap |
| `ABHD12` + `PNPLA6` (`Engine 3 r=0.661, q=2.5e-7`) | `2` | `64` | `68` | Exceeds `0–2` full-text cap (frequently co-discussed in hereditary neuropathy/phospholipase literature) |
| `Skin` + `NAPEPLD` + `TRPV3` (`Engine 1C spatial z=+8.30`) | `0` | `6` | `7` | Exceeds `0–2` full-text cap in keratinocyte/skin ECS reviews (promoted instead as spatial benchmark) |
| `ABHD6` + `GPR155` (`Engine 3 2 lineages, 12 studies`) | `0` | `5` | `5` | Exceeds `0–2` full-text cap (`PMC` = 5), though `"ABHD6" + "LYCHOS"` = `0/0/0`; held back for strict `0–2` compliance |
| `ABHD12` + `SLC22A23` (`Engine 3 2 lineages, 9 studies`) | `0` | `3` | `4` | Just above `0–2` full-text threshold (`PMC=3, EPMC=4`) |
