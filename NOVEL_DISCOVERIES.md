# Novel Human Endocannabinoidome Hypotheses & Multi-Omic Candidates (Literature-Calibrated)

All candidates below are **computational multi-omic discoveries (paired with explicit wet-lab falsification protocols)** derived from our quantitative sweep across:
- **Engine 1:** `7,785` donor-celltype pseudobulks across all **11 human organ systems** (`113` dense studies, `2,889,386` cells, CZ CELLxGENE Census `2025-11-08`) + **`5,416` spatial co-localization tests** across **`281` human Visium sections** (`612,054` spots).
- **Engine 2:** **61 eCBome genes** in Open Targets `26.12.0` (`8,605` credible sets, `55,761` colocalizations, `887` Rank-1 L2G causal colocalizations) and GTEx v8 (`25,198` cis-eQTLs across `60` genes).
- **Engine 3:** Donor-deduplicated partial Spearman co-expression (`18,462` protein-coding genes) across **6 human cell lineages in 5 organs** (`liver_hepatocyte`, `gut_enterocyte`, `brain_microglia`, `brain_neuron`, `lung_macrophage`, `kidney_proximal_tubule`), cross-referenced against Pharos/IDG, ChEMBL, Open Targets, STRING v12, and UniProt/InterPro.

**Literature Novelty & Alias Calibration:** In addition to automated exact-symbol full-text queries across PubMed, NCBI PMC, and Europe PMC (`results/novelty_human_fulltext_audit.json`, `results/novelty_audit_log.json`), we audited enzyme/transporter aliases (`GDE4`, `GRAMD3`/`NS3TP2`, `MRP4`, `RDD1`, `LYCHOS`) and prior GWAS/biochemical literature. Accordingly, Ranks **#1–#3** and **#5–#8** prioritize genuinely uncharacterized pair/circuit linkages (`0` prior functional papers), whereas Rank **#4 (`GDPD1`/`GDE4`)** and the HDL-C genetic anchor of Rank **#2 (`DAGLB`)** explicitly cite existing biochemical and GWAS benchmarks while isolating our new systems-level synthesis.

---

## Rank #1: `NAPEPLD`–`GRAMD2B` (`Tdark`) Membrane-Contact Lipid-Transfer Axis in Human Hepatocytes (Conserved via `ABHD12`–`GRAMD2B` in Brain Microglia)

- **Discovery Summary:** `GRAMD2B` (`ENSG00000155324`; aliases `GRAMD3`, `NS3TP2`), an uncharacterized Pharos `Tdark` GRAM-domain ER–plasma membrane contact-site protein (`0` IMPC mouse phenotypes, `0` STRING interactions with any ECS protein), is tightly co-regulated with `NAPEPLD` across independent human hepatocyte cohorts (`r = +0.690`) and with `ABHD12` across independent human brain microglia cohorts (`r = +0.506`). Prior literature links `GRAMD2B` only to generic GRAM-domain lipid binding and GWAS loci for ectopic fat or diabetes (`rs2112481`), with **zero prior functional or co-expression links** to `NAPEPLD`, `ABHD12`, or eCBome lipid transfer.
- **Four-Gate Evidence:**
  - **Gate 1 (Statistical Rigor):** Engine 3 donor-deduplicated partial Spearman correlation (controlling for `dataset_id`, `suspension_type`, `log(n_cells)`, and global PC1–2): **`NAPEPLD <-> GRAMD2B` `r = +0.6905, q = 0.00309`** (`liver_hepatocyte`, `n = 50` unique human donors); **`ABHD12 <-> GRAMD2B` `r = +0.5060, q = 0.00532`** (`brain_microglia`, `n = 78` unique donors).
  - **Gate 2 (Replication & Confounder Control):** Replicates directionally in **4/4 independent hepatocyte datasets** (`NAPEPLD–GRAMD2B`) and **3/4 brain microglia datasets** (`ABHD12–GRAMD2B`), surviving assay (`10x 3'` vs `5'`) and global PC adjustments.
  - **Gate 3 (Multi-Modal Convergence):** Engine 3 cross-organ co-expression (`liver_hepatocyte` + `brain_microglia`) + UniProt/InterPro (`IPR004182:GRAM` lipid-binding / ER-PM contact domain; `STRING = ""` unmapped) + Open Targets human genetics on `GRAMD2B` (`n_mouse_phenotypes = 0`, `lof_oe = 0.693`, human genetic associations: `urolithiasis 0.46`, `type 2 diabetes 0.38`) + Engine 1 hepatocyte `NAPEPLD` expression.
  - **Gate 4 (Literature Novelty — PASS):**
    - `["NAPEPLD", "GRAMD2B", "human"]`: **PubMed = 0, PMC Full-Text = 1, Europe PMC = 1** (the sole hit `PMC6287415` / PMID `30584315` is an unrelated gastric cancer EMT table). Checked aliases `GRAMD3` and `NS3TP2` with zero eCBome linkage.
- **Concrete Wet-Lab Falsification Protocol:**
  - **Model:** Primary human hepatocytes (or Huh7) expressing endogenous `NAPEPLD` with `GRAMD2B` siRNA/CRISPR-KO vs scramble control, +/- ionomycin/calcium stimulation to drive ER-to-PM NAPE translocation and `NAPEPLD` hydrolysis.
  - **Readout:** (a) Proximity ligation assay (PLA) / co-IP for `GRAMD2B–NAPEPLD` at ER–PM junctions (`STIM1`/PI(4,5)P2 markers); (b) LC-MS/MS quantification of NAPE precursor vs `AEA`/`OEA`/`PEA` conversion in isolated PM vs ER fractions; (c) metabolic flux with clickable/deuterated `d4-NAPE` substrate.
  - **Falsification Criterion:** The computational hypothesis is **falsified** if `GRAMD2B` depletion causes `< 20%` change in NAPE-to-NAE conversion rate or PM/ER NAPE partitioning upon stimulation (`p > 0.05`, $n \ge 4$), and shows zero spatial co-localization/co-IP above IgG/ER-control background.

---

## Rank #2: `DAGLB`–`ABCC4` (`MRP4`) Brain Lipid/Eicosanoid Efflux Coupling Extending Validated `DAGLB`–HDL/ApoA1 Genetics

- **Discovery Summary & Prior Validation Benchmark:** Zhou et al. (*Eur J Hum Genet* 2018; `PMID:29476167`) established that human cis-eQTL variation (`rs1880118`) altering `DAGLB` expression associates with serum HDL-C levels. Using Open Targets `26.12.0` L2G causal deconvolution (`H4 >= 0.80`), we replicate and generalize `DAGLB` (`ENSG00000164535`, `0` IMPC mouse phenotypes) as the **#1 L2G causal gene** across **213 HDL cholesterol** and **144 ApoA1** colocalizations (`H4 = 1.000`, `L2G = 0.820 / 0.758`) plus **ulcerative colitis** (`H4 = 0.979`, `L2G = 0.738`). Crucially, **Engine 3 discovers a previously uncharacterized cellular efflux axis**: `DAGLB` is tightly coupled across **2 human brain lineages and 7 independent cohorts** to the druggable prostaglandin/cyclic-nucleotide ABC transporter **`ABCC4` (`MRP4`, `Tchem`)**, with zero prior STRING or literature linkage (`0` PubMed hits).
- **Four-Gate Evidence:**
  - **Gate 1 (Statistical Rigor):**
    - Engine 3 (**Novel Pair**): **`DAGLB <-> ABCC4`** `mean_partial_r = +0.5868`, `min_q = 5.97e-6` (`brain_microglia` `r = +0.6599, q = 5.97e-6`; `brain_neuron` replicated).
    - Engine 2 (**Benchmark + L2G Extension**): **`HDL cholesterol`** `H4 = 1.000` (`213` loci); **`ApoA1`** `H4 = 1.000` (`144` loci); **`ulcerative colitis`** `H4 = 0.9789`.
    - Engine 1: Brain microglia `DAGLB` enrichment `p = 1.49e-10` (`n = 32` vs `555`).
  - **Gate 2 (Replication & Confounder Control):** `DAGLB–ABCC4` replicates across **7 brain datasets** (`4/4` microglia, `3/7` neuron); `DAGLB` is **Rank-1 L2G causal** (`L2G = 0.820` vs `RAC1:0.39` for HDL; `L2G = 0.758` vs `RAC1:0.07` for ApoA1), replicating across `macromap` macrophages, `GTEx_v10` adipose/stomach/brain, and `alasoo_2018` naive macrophages.
  - **Gate 3 (Multi-Modal Convergence):** Engine 3 cross-lineage co-expression + Engine 2 human GWAS–QTL colocalization + ChEMBL/Pharos (`ABCC4` `Tchem`, `CHEMBL1743128`, **`STRING = ""`** to `DAGLB`) + Engine 1 human microglia enrichment.
  - **Gate 4 (Literature Novelty — PASS for `DAGLB–ABCC4` & ApoA1; Prior Paper Cited for HDL-C):**
    - `["DAGLB", "MRP4"]`: **PubMed = 0, PMC Full-Text = 0, Europe PMC = 0**.
    - `["DAGLB", "ABCC4", "microglia"]`: **PubMed = 0, PMC Full-Text = 3, Europe PMC = 3** (unrelated bulk DE tables).
    - `["DAGLB", "apolipoprotein A1", "human"]`: **PubMed = 0, PMC Full-Text = 2, Europe PMC = 2** (`PMC6214003` bovine ovary; `PMC5457620` hypercholesterolemia gene table).
    - *Prior benchmark explicitly credited:* `["DAGLB", "HDL"]` hits Zhou et al. (`PMID:29476167`).
- **Concrete Wet-Lab Falsification Protocol:**
  - **Model:** Human iPSC-derived microglia (or THP-1 macrophages) +/- `DAGLB` inhibitor (`KT109` / `DH376`) and +/- `ABCC4` inhibition (`MK-571` or `Ceefourin-1` + `ABCC4` CRISPRi).
  - **Readout:** (a) Extracellular vs intracellular `2-AG`, `PGE2-G`, `AA`, and `PGE2` by LC-MS/MS after LPS/ATP stimulation; (b) `ABCA1`-mediated `[3H]`-cholesterol / BODIPY-cholesterol efflux to exogenous human `ApoA1` (`10 µg/mL`).
  - **Falsification Criterion:** The novel `DAGLB–ABCC4` hypothesis is **falsified** if selective `ABCC4` inhibition/KO fails to reduce extracellular `2-AG` / `PGE2-G` export ratio (`< 25%` change, $n \ge 4$) OR if `DAGLB` perturbation (`KT109` / KO) fails to alter macrophage-to-ApoA1 cholesterol efflux (`< 15%` change, $p > 0.05$).

---

## Rank #3: `ABHD12`–`C1orf115` (`RDD1`, `Tdark`) Conserved Brain–Gut Membrane-Trafficking Partner

- **Discovery Summary:** `C1orf115` (`RDD1`, `ENSG00000162817`) is a Pharos `Tdark` integral membrane protein (`0` IMPC mouse phenotypes, `0` STRING edges to ECS genes) previously shown to interact with clathrin adaptors for **`ABCB1` (`MDR1`) endocytosis** and to **induce `ABCA1` for enteric cholesterol efflux**. Here we uncover a previously unknown coupling between `C1orf115` and the human 2-AG/lysophosphatidylserine (lysoPS) hydrolase **`ABHD12`** across **two distinct organ systems (`brain_neuron` and `gut_enterocyte`)** with zero prior literature connecting `C1orf115` to `ABHD12` or lysoPS homeostasis.
- **Four-Gate Evidence:**
  - **Gate 1 (Statistical Rigor):** Engine 3 donor-deduplicated partial Spearman **`mean_r = +0.5349, min_q = 5.74e-4`** (`brain_neuron` `r = +0.6272, n = 78` donors; replicated in `gut_enterocyte`, `n = 64` donors).
  - **Gate 2 (Replication & Confounder Control):** Replicates across **6 independent human studies** spanning brain neurons and small-intestinal enterocytes, surviving dataset, suspension-type, library-size, and PC1–2 adjustments.
  - **Gate 3 (Multi-Modal Convergence):** Engine 3 cross-organ co-expression + UniProt/InterPro (`IPR031667:RDD1`, clathrin/phosphoinositide-binding membrane-trafficking modulator; `STRING = ""` to `ABHD12`) + Open Targets (`C1orf115` `n_mouse_phenotypes = 0`, Hodgkin lymphoma `0.36`; `ABHD12` Rank-1 L2G `0.900` PHARC & `0.484` glycerophospholipid traits).
  - **Gate 4 (Literature Novelty — PASS for `ABHD12–C1orf115`):**
    - `["ABHD12", "C1orf115", "human"]`: **PubMed = 0, PMC Full-Text = 1, Europe PMC = 1** (sole hit `PMC10722205` is a generic chemotherapy CRISPR screen). Checked alias `RDD1` with zero `ABHD12`/lysoPS overlap (prior papers address only `ABCB1` and `ABCA1`).
- **Concrete Wet-Lab Falsification Protocol:**
  - **Model:** Human SH-SY5Y / iPSC-derived cortical neurons and Caco-2 enterocytes with `C1orf115` CRISPR-KO vs WT overexpression (`C1orf115-FLAG`).
  - **Readout:** (a) Surface biotinylation / immunofluorescence localization of ER/PM `ABHD12` alongside `ABCA1`/`ABCB1`; (b) `ABHD12` enzymatic activity (lysoPS `18:0`/`20:4` and `2-AG` hydrolysis in membrane vs cytosolic fractions by LC-MS/MS).
  - **Falsification Criterion:** The hypothesis is **falsified** if `C1orf115` KO/overexpression produces neither physical interaction/co-localization with `ABHD12` nor a `>= 20%` shift in `ABHD12` membrane localization or cellular lysoPS/2-AG turnover ($n \ge 4$, $p > 0.05$).

---

## Rank #4: `GDPD1` (`GDE4`) Causal Human Cis-Regulatory Convergence on Ether-PC (`O-16:0/20:4`), Plasmalogens (`P-16:0/22:6`), `HbA1c`, and Leukocyte Traits

- **Discovery Summary & Prior Biochemistry Context:** Prior *in vitro* enzymology under the alias **`GDE4`** (Tsuboi, Rahman, Uyama et al.) showed that recombinant GDE4 exhibits lyso-PLD activity toward alkyl-linked substrates (`lyso-PAF` / `1-O-alkyl-lyso-PC`) and 1-alkenyl analogs (`lysoplasmalogens`), and large-scale plasma metabolome GWAS (Cadby et al. 2022; Karjalainen et al. 2024) profiled circulating ether lipids across the genome. What was **missing** was causal human regulatory unification: while rodent `Gdpd1` knockouts are viable and fertile (`0` IMPC mouse phenotypes in Open Targets), **human cis-QTLs for `GDPD1` (`ENSG00000153982`) across 16 GTEx tissues colocalize at near-certainty (`H4 = 0.93–1.00`) as the Rank-1 L2G causal gene** linking **`1-palmityl-2-arachidonoyl-GPC (O-16:0/20:4)`** and **`P-16:0/22:6`** directly with shared human causal loci for **`HbA1c`**, **cystatin C**, **platelet crit**, and **blood leukocyte quantity**.
- **Four-Gate Evidence:**
  - **Gate 1 (Statistical Rigor):**
    - Open Targets QTL–GWAS colocalization: **`1-palmityl-2-arachidonoyl-GPC (O-16:0/20:4)`** `H4 = 1.000` (`2` loci); **`HbA1c`** `H4 = 1.000` (`11` total / `2` Rank-1 loci); **`platelet crit`** `H4 = 0.99997` (`11` total / `2` Rank-1 loci); **`leukocyte quantity`** `H4 = 0.9868` (`14` loci); **`P-16:0/22:6`** `H4 = 0.9309` (`4` loci); **`cystatin C`** `H4 = 0.9445` (`4` loci).
    - GTEx v8 cis-eQTLs across **`16` human tissues** (strongest in `Whole_Blood`, `Adipose_Visceral`, `Thyroid`).
  - **Gate 2 (Replication & Confounder Control):** `GDPD1` is **Rank-1 L2G causal** at these loci (`L2G = 0.672` vs `SMG8:0.10` for leukocyte; `0.409` vs `SKA2:0.10` for `P-16:0/22:6`; `0.244` vs `YPEL2:0.169` for `O-16:0/20:4`), replicating across `INTERVAL`, `FINNGEN_MULTIOME`, `ROSMAP`, and `GTEx_v10`. Zero mouse phenotypes in Open Targets (`n_mouse_phenotypes = 0`).
  - **Gate 3 (Multi-Modal Convergence):** Engine 2 multi-trait L2G human colocalization + GTEx v8 16-tissue cis-eQTLs + Engine 1 expression across `01_nervous` (`0.229`), `10_integumentary_adipose` (`0.093`), `11_sensory` (`0.058`) + consistency with *in vitro* GDE4 alkyl/alkenyl lyso-PLD biochemistry.
  - **Gate 4 (Literature Novelty — Synthesizes Prior `GDE4` Biochemistry with Unmapped Human Clinical Pleiotropy):**
    - `["GDPD1", "plasmalogen", "human"]`: **PubMed = 0, PMC Full-Text = 0, Europe PMC = 1** (`35808102` unrelated nanomaterial review).
    - `["GDPD1", "ether phospholipid", "human"]`: **PubMed = 0, PMC Full-Text = 2, Europe PMC = 1** (`PMC4126590` `GDPD5`; `PMC2931488` choline profiles; `38262996` autophagy review).
    - *Caveat explicitly credited:* Biochemical alias `"GDE4"` captures prior *in vitro* alkyl/lysoplasmalogen hydrolysis papers, and metabolome GWAS summary statistics underlie Open Targets' lipid colocalizations; no prior paper unifies `GDPD1` cis-eQTLs with `HbA1c` + leukocyte + `O-16:0/20:4` pleiotropy.
- **Concrete Wet-Lab Falsification Protocol:**
  - **Model:** Primary human monocytes/macrophages or human HepG2/Huh7 & iPSC-derived adipocytes with `GDPD1` CRISPRi knockdown (`>75%` mRNA depletion) vs catalytic-dead rescue (`GDPD1-H275A` vs WT `GDPD1`) vs non-targeting sgRNA.
  - **Readout:** Targeted LC-MS/MS lipidomics quantifying `PC(O-16:0/20:4)`, `PE(P-16:0/22:6)`, `lyso-PC(O-16:0)`, `lyso-NAPE`, `AEA`, and `2-AG`, plus Seahorse/2-NBDG insulin-stimulated glucose uptake.
  - **Falsification Criterion:** The causal remodeling hypothesis is **falsified** if endogenous `GDPD1` knockdown fails to alter intracellular/secreted `PC(O-16:0/20:4)` or `PE(P-16:0/22:6)` by `>= 25%` (`FDR < 0.05`, $n \ge 4$) or if WT `GDPD1` fails to rescue relative to catalytic-dead `H275A`.

---

## Rank #5: Human Renal Podocyte NAE (`NAPEPLD`/`ABHD4`/`GDE1`) $\rightarrow$ Proximal Convoluted Tubule `TRPV1`/`PPARA` Paracrine Lipid Circuit

- **Discovery Summary:** While glomerular–tubular lipid/EV crosstalk and individual renal roles of `NAPEPLD`, `TRPV1`, and `PPARA` are described in nephrology literature, no prior atlas has quantitatively ranked all 11 human organs by cell-type-specific Sender–Receiver architecture. Across `276,557` human kidney cells (`12` cohorts) and `16` human kidney Visium sections, **podocytes** emerge as the strongest human NAE-synthesizing Sender paired with **proximal convoluted tubule epithelial cells** (`TRPV1`/`PPARA`/`TRPV4` Receivers, `circuit_score = 3.635, FDR = 1.56e-4`) and confirmed spatial co-localization (`87.5%` positive for `NAE->TRPV2/4`).
- **Four-Gate Evidence:**
  - **Gate 1 (Statistical Rigor):** Engine 1B within-`(dataset_id, donor_id)` centered t-test across `06_urinary` (`12` datasets, `93` donors): **`podocyte (NAE) -> kidney proximal convoluted tubule epithelial cell (TRPV1)`** `circuit_score = 3.6353, combined_fdr = 1.56e-4`; **`-> PPARA`** `circuit_score = 3.5756, combined_fdr = 1.56e-4`.
  - **Gate 2 (Replication & Confounder Control):** `podocyte` NAE sender replicates in **3/4 datasets** (`delta_z = +1.119`); `proximal tubule` `PPARA` replicates in **4/5 datasets** (`delta_z = +1.027`) and `TRPV1`/`PPARA` in **2/2 datasets** (`delta_z = +2.516/+2.456`), with **`cell` vs `nucleus` suspension consistency = True**.
  - **Gate 3 (Multi-Modal Convergence):** Engine 1A/1B scRNA-seq + Engine 1C human kidney Visium spatial transcriptomics (`16` sections / `8` donors) + Engine 2 (`NAPEPLD`, `PPARA`, `TRPV1` human GTEx cis-eQTLs across `3–17` tissues).
  - **Gate 4 (Literature Novelty — PASS for Quantitative Human Circuit):** `["podocyte", "NAPEPLD", "TRPV1"]`: **PubMed = 0, PMC Full-Text = 0, Europe PMC = 2** (broad kidney ECS reviews `34305821`, `27100705`).
- **Concrete Wet-Lab Falsification Protocol:**
  - **Model:** Human iPSC-derived kidney organoids (or conditionally immortalized human podocyte + HK-2 proximal tubule transwell co-culture) treated with selective `NAPEPLD` inhibitor (`LEI-401`) or podocyte `NAPEPLD` siRNA, +/- `TRPV1` (`AMG-9810`) or `PPARA` (`GW6471`) antagonists.
  - **Readout:** Conditioned-medium `AEA`, `OEA`, `PEA` (LC-MS/MS); HK-2 `TRPV1` Fluo-4 $\text{Ca}^{2+}$ influx and `PPARA` targets (`CPT1A`, `ACOX1`, `PDK4`) + Seahorse FAO.
  - **Falsification Criterion:** **Falsified** if podocyte `NAPEPLD` blockade (`LEI-401`/siRNA) fails to cut paracrine `AEA/OEA/PEA` (`< 25%`) or blunt downstream proximal tubule `CPT1A`/`ACOX1` induction or $\text{Ca}^{2+}$ transients ($n \ge 4$, $p > 0.05$).

---

## Secondary High-Priority Pure Computational Candidates (Ranks #6–#8)

- **Rank #6 (`ABHD12`–`SLC45A4`, `Tdark` Neuronal Polyamine MFS Transporter):** Donor-deduplicated partial Spearman **`r = +0.7405, q = 7.79e-10`** across **`n = 78` unique human donors** and **7/7 independent human brain studies** (`brain_neuron`), `STRING = ""`. Although `SLC45A4` was recently characterized as a neuronal polyamine transporter, **zero studies connect it to `ABHD12`** (`PubMed = 0`, PMC = `2–3` unrelated, Europe PMC = `3–4` unrelated). *Test:* `ABHD12` KO/`DO264` vs `SLC45A4` KO in human iPSC neurons measuring `[14C]`-putrescine/spermine uptake and lysoPS.
- **Rank #7 (`FAAH`–`SLC38A10`, `Tdark` Cross-Organ Hepatic–Renal Transporter):** **`mean_r = +0.5597, min_q = 0.00683`**, replicating across **8 independent human studies** in **2 organs** (`liver_hepatocyte` `n = 50` + `kidney_proximal_tubule` `n = 87`), `STRING = ""`, paired with `FAAH` L2G `0.78` on circulating N-acyl amino acids (`N-oleoylserine`, `N-palmitoylglycine`). **`PubMed = 0`**. *Test:* `SLC38A10` CRISPRi in hepatocytes/HK-2 cells +/- `PF-3845` (`FAAH`i) quantifying N-oleoylserine and `AEA` flux.
- **Rank #8 (`ABHD6`–`GPR155` / `LYCHOS`, Cross-Organ Lysosomal/Endolysosomal Coupling):** **`mean_r = +0.480, q = 2.80e-3`** across **12 independent studies** spanning `brain_neuron` and `kidney_proximal_tubule` (`["ABHD6", "LYCHOS"]` **PubMed = 0, PMC = 0, EPMC = 0**; `STRING = ""`). Given `GPR155` (`LYCHOS`) functions as a lysosomal cholesterol sensor regulating mTORC1 and `ABHD6` hydrolyzes endolysosomal bis(monoacylglycero)phosphate (BMP) and MAGs, both localize to lysosomal lipid-sensing membranes. *Test:* `GPR155` KO vs WT in HK-2 / human neurons measuring lysosomal BMP, 2-AG hydrolysis, and mTORC1 activation +/- `ABHD6` inhibitor `KT182`.
