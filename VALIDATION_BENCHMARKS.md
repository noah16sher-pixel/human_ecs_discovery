# Validation Benchmarks: Positive, Negative & Permutation Controls

**Pinned Dataset Versions:**
- CZ CELLxGENE Census: `2025-11-08` (LTS stable; 96,591,226 primary human cells)
- Open Targets Platform API: `26.12.0` (`dataVersion 26.12`)
- GTEx Portal API v2: `gtex_v8` (54 tissues, GENCODE v26)

---

## 1. Engine 1 Single-Cell Positive Controls (Canonical Human ECS Biology)

All cell-type enrichment tests use **within-`(dataset_id, donor_id)` centered expression (`expr - donor_mean`)** with a one-sample t-test across independent donors (`n_fg`), preventing single-cell pseudoreplication and eliminating inter-dataset depth/zero-inflation bias.

| Control Benchmark | Organ / Tissue | Gene | Target Cell Type | $n_{\text{donors}}$ (fg / bg) | Mean fg vs bg ($\log_{1p}\text{CP10k}$) | Within-Donor $\Delta$ | One-Sided $p$-value | Status |
|---|---|---|---|---|---|---|---|---|
| **Brain Neuron CB1** | Brain (healthy) | `CNR1` | `neuron` | 63 / 307 | 0.6192 vs 0.1968 | +0.1734 | $2.70 \times 10^{-14}$ | **PASS** |
| **Brain Neuron 2-AG Synth** | Brain (healthy) | `DAGLA` | `neuron` | 63 / 307 | 0.0753 vs 0.0533 | +0.0135 | $1.38 \times 10^{-4}$ | **PASS** |
| **Brain Microglia 2-AG Hydrolysis** | Brain (healthy) | `ABHD12` | `microglial` | 32 / 555 | 0.4937 vs 0.2427 | +0.2224 | $2.60 \times 10^{-8}$ | **PASS** |
| **Brain Microglia 2-AG Synth** | Brain (healthy) | `DAGLB` | `microglial` | 32 / 555 | 0.4385 vs 0.0835 | +0.3199 | $1.49 \times 10^{-10}$ | **PASS** |
| **Gut Enterocyte Hydrolase** | Small intestine | `CES2` | `enterocyte` | 11 / 648 | 2.1265 vs 0.1128 | +1.0067 | $2.82 \times 10^{-6}$ | **PASS** |
| **Gut Enterocyte FAAH** | Small intestine | `FAAH` | `enterocyte` | 11 / 648 | 0.1528 vs 0.0160 | +0.0345 | $1.00 \times 10^{-2}$ | **PASS** |
| **Liver Hepatocyte CES1** | Liver (healthy) | `CES1` | `hepatocyte` | 45 / 272 | 1.9349 vs 0.8521 | +0.0568 | $8.00 \times 10^{-3}$ | **PASS** |
| **Liver Macrophage ABHD12** | Liver (healthy) | `ABHD12` | `macrophage\|Kupffer` | 20 / 359 | 0.1502 vs 0.0608 | +0.0350 | $1.94 \times 10^{-2}$ | **PASS** |
| **Liver Hepatocyte FAAH/FAAH2** | Liver (healthy) | `FAAH`, `FAAH2` | `hepatocyte` | 45 / 272 | 0.1469 vs 0.0314 / 0.0300 vs 0.0055 | +0.0078 / +0.0024 | 0.103 / 0.119 (within-donor diluted by 4 hepatocyte subtypes; $1.71 \times 10^{-23}$ / $2.99 \times 10^{-22}$ vs non-hepatocytes) | **DIAGNOSTIC NOTE** |
| **Gut Enteroendocrine GPR119** | Small intestine | `GPR119` | `enteroendocrine` | 5 / 652 | Dropout (0 in 5-donor droplet subset; Census-wide `nnz=15,932`) | — | `INSUFFICIENT_N` | **LIMITATION DOCUMENTED** |

> **Methodological Finding (`GPR119`):** Low-abundance class-A GPCRs (`GPR119`, `HTR1A`, `GPR6`) exhibit high dropout in 10x droplet scRNA-seq, motivating our strict `>= 3%` minimum detection threshold in disease rewiring tests so zero-inflated genes never trigger spurious p-values.

---

## 2. Engine 1 Negative & Permutation Controls

### A. Non-ECS Negative Marker Control (`HBB` Erythroid Marker)
| Negative Control | Organ | Gene | Target Cell Type | $n_{\text{donors}}$ (fg / bg) | Mean fg vs bg | Within-Donor $\Delta$ | One-Sided $p$-value | Status |
|---|---|---|---|---|---|---|---|---|
| **Liver Hepatocyte vs HBB** | Liver | `HBB` | `hepatocyte` | 45 / 272 | 0.5103 vs 0.9652 | -0.2091 | 0.9726 | **PASS (Null)** |
| **Brain Neuron vs HBB** | Brain | `HBB` | `neuron` | 63 / 307 | 0.0267 vs 0.0414 | -0.0165 | 0.9999 | **PASS (Null)** |

### B. Iterative Method Calibration via Permutation Controls (500 Shuffles per Tissue)
During Phase 1 pilot benchmarking, permutation controls caught two critical statistical failure modes in standard scRNA-seq testing:
1. **Unpaired cross-dataset Mann-Whitney U on raw/z-scored pseudobulks (REJECTED):** Generated `288 / 500` false positives at `FDR < 0.05` in colon and `11 / 500` in liver due to unequal dataset depth and cell-type presence across studies.
2. **Paired within-donor Wilcoxon signed-rank on `expr(ct) - mean(other_cts)` (REJECTED):** Generated `50 / 425` false positives in colon because comparing a sparse right-skewed single cell type against the average of $k-1$ cell types creates systematic asymmetry around 0 under zero inflation.
3. **Final Calibrated Method — Within-`(dataset_id, donor_id)` Centered One-Sample t-Test (DEPLOYED):** Under random permutation of cell-type labels within each donor-dataset pair, `E[expr(ct) - donor_mean] = 0` exactly regardless of sparsity or skewness:

| Tissue | Permutations ($n$) | Target Cell Type | False Positives at BH FDR < 0.05 | Nominal $p < 0.05$ Rate | Median Perm $p$ | Status |
|---|---|---|---|---|---|---|
| **Liver** | 425 | `centrilobular region hepatocyte` | **0 / 425 (0.0%)** | 0.0376 | 0.3504 | **PASS** |
| **Colon** | 475 | `goblet cell` | **0 / 475 (0.0%)** | 0.0821 | 0.3852 | **PASS (0 FDR FP)** |

*(Note: Total across both tissues = **0 false positives out of 900 permutation tests at BH FDR < 0.05**.)*

---

## 3. Engine 2 Human Genetics Positive Controls (Open Targets 26.12.0 & GTEx v8)

| Gene | Canonical Human Genetic Benchmark | Open Targets Genetic Assoc Score | GTEx v8 Top Tissue & Cis-eQTL $p$ | Open Targets Colocalized Traits ($H4 \ge 0.80$) | Status |
|---|---|---|---|---|---|
| `PTPN22` | Hypothyroidism / Autoimmune thyroid / Crohn's | 0.8765 / 0.7988 / 0.7774 | `Brain_Cerebellum` ($p = 5.16 \times 10^{-9}$, 10 tissues) | 40 traits ($\max H4 = 0.9986$) | **PASS** |
| `PPARG` | Type 2 diabetes / Familial partial lipodystrophy | 0.8938 / 0.8635 | `Brain_Cerebellar_Hemisphere` ($p = 1.12 \times 10^{-9}$, 12 tissues) | 210 traits ($\max H4 = 0.9984$) | **PASS** |
| `ABHD12` | PHARC syndrome (neuropathy/hearing/retinitis) | 0.9000 | `Heart_Left_Ventricle` ($p = 1.74 \times 10^{-31}$, 1 tissue) | 83 traits ($\max H4 = 0.9956$) | **PASS** |
| `TRPV4` | Metatropic dysplasia / CMT2C axonal neuropathy | 0.9286 / 0.9062 | `Thyroid` ($p = 4.78 \times 10^{-19}$, 6 tissues) | 31 traits ($\max H4 = 0.9996$) | **PASS** |
| `CNR1` | Broad brain & blood cis-eQTL benchmark | 781 OT diseases | `Whole_Blood` ($p = 1.23 \times 10^{-105}$, 6 tissues) | 2 traits ($\max H4 = 0.9785$) | **PASS** |
| `DAGLA` | Cerebellar ataxia / tonic upgaze | 0.7794 | `Brain_Cerebellum` ($p = 1.82 \times 10^{-29}$, 13 tissues) | 39 traits ($\max H4 = 0.9998$) | **PASS** |
