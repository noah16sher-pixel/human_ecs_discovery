# Quantitative Discovery Plan: Human Endocannabinoidome (eCBome) Across 11 Organ Systems

**Project Workspace:** `/Users/noah/.gemini/antigravity/scratch/human_ecs_discovery`
**Started:** 2026-12-10
**Mode:** Autonomous multi-engine quantitative discovery (`/goal`)

> **Note on `GEMINI.md` Gates:** No `GEMINI.md` file was present in the local workspace or user project directories. The four validation gates referenced in the project specification are explicitly formalized below directly from the mandatory completion criteria (Control Calibration, Cross-Study Replication & Batch Control, Multi-Modal Convergence, and Automated Literature Novelty + Wet-Lab Falsifiability).

---

## 1. Full 60-Gene Human Endocannabinoidome (eCBome) Manifest

### A. Canonical & Extended Receptors (18 genes)
| Category | Gene Symbols | Biological Role |
|---|---|---|
| Canonical Cannabinoid Receptors | `CNR1`, `CNR2` | Gi/o-coupled CB1 and CB2 receptors |
| Extended eCBome GPCRs | `GPR55`, `GPR18`, `GPR119`, `GPR3`, `GPR6`, `GPR12`, `HTR1A` | LPI/AEA/OEA/NAGly/sphingolipid & serotonergic cross-talk GPCRs |
| Ionotropic TRP Channels | `TRPV1`, `TRPV2`, `TRPV3`, `TRPV4`, `TRPA1`, `TRPM8` | Calcium-permeable lipid/NAE/vanilloid channels |
| Nuclear Receptors | `PPARA`, `PPARD`, `PPARG` | Lipid-activated transcription factors (OEA, PEA, AEA, 2-AG metabolites) |

### B. Biosynthetic Enzymes (16 genes)
| Axis | Gene Symbols | Biological Role |
|---|---|---|
| 2-AG / MAG Synthesis | `DAGLA`, `DAGLB`, `PLCB1`, `PLCB4`, `ABHD16A` | DAG generation and sn-1 DAG lipase conversion to 2-AG |
| NAE / AEA Synthesis (Canonical & Alternative) | `NAPEPLD`, `ABHD4`, `GDE1`, `GDPD1`, `GDPD3`, `PTPN22`, `INPP5D`, `PLA2G4E`, `PLAAT1`, `PLAAT3`, `PLAAT5` | NAPE formation (`PLA2G4E`, `PLAAT*`) and hydrolysis (`NAPEPLD`, `ABHD4`+`GDE1`, `GDPD1/3`, `PTPN22`/`INPP5D`) |

### C. Catabolic, Clearance & Oxygenation Enzymes (16 genes)
| Axis | Gene Symbols | Biological Role |
|---|---|---|
| MAG / NAE Hydrolysis | `MGLL`, `FAAH`, `FAAH2`, `NAAA`, `ABHD6`, `ABHD12`, `CES1`, `CES2`, `PLAAT2`, `PLAAT4` | Intracellular/membrane/lysosomal hydrolysis (`FAAH2` is human/primate-specific, absent in mouse/rat) |
| Lipid Oxygenation / Shunts | `PTGS1`, `PTGS2`, `ALOX15`, `ALOX12`, `ALOX5`, `CYP2J2`, `CYP4F2` | Prostamide, PGE2-G, hydroperoxy-eCB, and EET-EA generation |

### D. Intracellular Chaperones, Transporters & Lipid Mobilizers (10 genes)
| Axis | Gene Symbols | Biological Role |
|---|---|---|
| Intracellular Chaperones | `FABP1`, `FABP3`, `FABP4`, `FABP5`, `FABP7`, `SCP2` | Cytosolic lipid trafficking to FAAH/nuclear receptors |
| Membrane Uptake / Mobilization | `CD36`, `SLC27A4`, `PNPLA2`, `ABHD12B` | Fatty acid/acylglycerol transport and lipolysis |

*(Total manifest = 60 human genes; verified against HGNC / Ensembl IDs in Phase 1.)*

---

## 2. Eleven Major Human Organ Systems Mapping

We will map all available CZ CELLxGENE Census `tissue_general` categories (filtered to `is_primary_data == True`, `assay` non-spatial scRNA/snRNA-seq for Engines 1 & 3, and spatial assays separately for Engine 1 co-localization) into 11 human organ systems:
1. **Nervous System** (`brain`, `spinal cord`, peripheral nervous tissues)
2. **Digestive / Gastrointestinal System** (`intestine`, `small intestine`, `large intestine`, `colon`, `stomach`, `esophagus`, `liver`, `pancreas`, `gallbladder`, `tongue`)
3. **Respiratory System** (`lung`, `respiratory system`, `nose`, `trachea`)
4. **Cardiovascular System** (`heart`, `vasculature`, `blood vessel`)
5. **Immune / Hematopoietic System** (`blood`, `bone marrow`, `spleen`, `lymph node`, `thymus`, `tonsil`)
6. **Urinary / Renal System** (`kidney`, `bladder`, `urinary bladder`)
7. **Reproductive System** (`ovary`, `uterus`, `testis`, `prostate gland`, `placenta`, `breast`, `fallopian tube`)
8. **Endocrine System** (`thyroid gland`, `adrenal gland`, `endocrine gland`)
9. **Musculoskeletal System** (`musculature`, `skeletal system`, `bone marrow` stromal/osteogenic where distinct, `connective tissue`)
10. **Integumentary & Adipose System** (`skin of body`, `adipose tissue`, `mucosa`)
11. **Sensory / Ocular System** (`eye`, `ear`)

*(Exact `tissue_general` counts in the pinned Census release will be logged in `STATUS.md` and `LAB_NOTEBOOK.md` during Phase 1.)*

---

## 3. Three Quantitative Discovery Engines

### Engine 1: Single-Cell Lipid "Sender–Receiver" Circuit Discovery (CZ CELLxGENE Census)
- **Data Extraction:** Stream primary human cells (`is_primary_data == True`) per `tissue_general` via `cellxgene_census` TileDB-SOMA API, fetching only the 60 manifest genes + QC/metadata (`donor_id`, `dataset_id`, `assay`, `suspension_type`, `disease`, `tissue`, `tissue_general`, `cell_type`, `sex`, `development_stage`) plus total library size (`nnz` / `raw_sum`) for CPM/log1p normalization.
- **Sender & Receiver Scoring:**
  - **2-AG Sender Index:** `z(mean(DAGLA, DAGLB)) - z(mean(MGLL, ABHD6, ABHD12))` (plus oxidative shunt burden `PTGS2, ALOX15`).
  - **NAE/AEA Sender Index:** `z(mean(NAPEPLD, ABHD4, GDE1, PTPN22, PLA2G4E)) - z(mean(FAAH, FAAH2, NAAA))`.
  - **Receiver Index (Receptor-Specific & Composite):** Expression + detection fraction of `CNR1`, `CNR2`, `GPR55`, `GPR18`, `GPR119`, `TRPV1-4`, `TRPA1`, `PPARA`, `PPARG`, `HTR1A` paired with chaperone state (`FABP3/5/7`, `SCP2`).
- **Statistical Enrichment & Donor-Level Inference:**
  - Aggregate to `(dataset_id, donor_id, disease_group, cell_type)` pseudobulk units (requiring >= 20 cells per donor-cell_type and >= 3 donors per cell_type) so p-values reflect **biological donor replication**, never inflated single-cell counts!
  - Identify statistically enriched `(Sender cell_type -> Lipid Axis -> Receiver cell_type [Receptor])` circuits within each organ using tissue-matched empirical permutation / Wilcoxon across donors (Benjamini-Hochberg FDR < 0.05) and require replication across >= 2 independent `dataset_id` studies.
- **Healthy vs. Disease Rewiring:** For organs with both `normal` and specific disease cohorts (e.g., IBD/Crohn's/UC, MASLD/cirrhosis, IPF/COPD, AD, heart failure, CKD, cancers), test donor-level interaction / delta circuit score (`disease - normal`) adjusting for `dataset_id` and `assay`/`suspension_type`.
- **Spatial Transcriptomics Verification:** Query CZ CELLxGENE Census for human spatial datasets (Visium / Slide-seq / MERFISH / Xenium) in matching organs and test whether identified Sender and Receiver cell types / genes show positive spatial neighborhood co-localization above spatial-lag / coordinate-permutation nulls.

### Engine 2: Causal Human Genetics & Colocalization Sweep (Open Targets & GTEx)
- **Open Targets Platform GraphQL & Data Sweep:**
  - Query all 60 eCBome genes (`Ensembl IDs`) via `https://api.platform.opentargets.org/graphql` (`target -> credibleSets / geneticConstraint / associatedDiseases / knownDrugs / tractability` and `studyLocus / colocalisation` endpoints; introspect schema first to use exact current API fields).
  - Query **GTEx Portal v2 API** (`https://gtexportal.org/api/v2/...`) for significant cis-eQTLs and sQTLs across all 49–54 human tissues for the 60 eCBome genes, highlighting tissue-restricted eQTLs and `FAAH2` / primate-specific variants.
  - Cross-reference Open Targets L2G (`>= 0.5`), fine-mapped credible sets (`posteriorProbability`), and eQTL/pQTL colocalization (`H4 >= 0.8` or Open Targets `colocalisation` metrics) to uncover human causal links in unexpected organs/phenotypes beyond mouse knockouts.

### Engine 3: De Novo "Missing Piece" Discovery (Uncharacterized Transporters & Partners)
- **Cell-Type-Stratified Partial-Correlation Networks:**
  - Within specific high-expressing human cell types across >= 3 independent studies and >= 3 organs (e.g., hepatocytes, enterocytes/goblet cells, alveolar macrophages/AT2, cardiomyocytes/endothelium, renal proximal tubule, microglia/excitatory neurons, adipocytes), download/stream full-transcriptome donor-by-gene pseudobulk matrices (or cell-type slices filtered to protein-coding genes expressed in >= 10% of cells).
  - Compute residualized Spearman/Pearson partial correlations (controlling for donor library size, cell count, `dataset_id`, `assay`, and global metabolic gene module / principal components) against core ECS machinery (`DAGLA`, `DAGLB`, `NAPEPLD`, `MGLL`, `FAAH`, `FAAH2`, `NAAA`, `ABHD6`, `ABHD12`, `CNR1`, `CNR2`, `GPR55`).
  - Filter candidates to **uncharacterized or under-annotated functional classes**: orphan GPCRs (`GPR*`, `MRGPR*`), SLC/ABC transporters (`SLC*`, `ABC*`), uncharacterized hydrolases/lipases (`ABHD*`, `PLAAT*`, `CES*`, `GDPD*`, `C*orf*`), or scaffolding/trafficking proteins (`TMEM*`, `SYT*`, `SNX*`, `STARD*`).
- **Orthogonal Pharmacogenomic & Structural Annotation:**
  - Cross-reference top hits against **ChEMBL REST API**, **IUPHAR/BPS Guide to Pharmacology REST API**, **STRING v12 API**, and **InterPro/UniProt REST API** to establish druggability, domain architecture (e.g. alpha/beta-hydrolase fold, MFS transporter, PDZ scaffold), and absence of prior curated ECS membership.

---

## 4. The Four Formal Validation & Discovery Gates

Every candidate discovery promoted to `NOVEL_DISCOVERIES.md` must pass **all four gates**:
1. **Gate 1 — Statistical Rigor & Control Calibration:** Passes donor-level / pseudobulk FDR < 0.05 (never cell-level inflation) AND passes calibration alongside positive controls while negative/permutation controls remain null (`VALIDATION_BENCHMARKS.md`).
2. **Gate 2 — Cross-Study Replication & Confounder Control:** Replicates in direction and effect size across >= 2 independent `dataset_id` studies (or independent genetic cohorts), surviving `assay` / `suspension_type` (`cell` vs `nucleus`) and batch adjustment. Any signal failing replication or driven by single-study/dissociation artifacts is logged in `FALSIFIED_HYPOTHESES.md`.
3. **Gate 3 — Multi-Modal / Orthogonal Convergence:** Supported by >= 2 independent lines of evidence (e.g., Engine 1 scRNA-seq/spatial + Engine 2 Open Targets/GTEx causal genetics, OR Engine 3 cross-organ co-expression + IUPHAR/ChEMBL/InterPro/STRING + Engine 2 genetics).
4. **Gate 4 — Automated Human Literature Novelty & Wet-Lab Falsifiability:** Automated full-text / abstract queries against **Europe PMC** and **PubMed (NCBI E-utilities)** verify **0–2 prior human papers** connecting the specific gene/circuit to the target organ/phenotype/partner, AND the discovery is paired with a concrete, decisive wet-lab falsification protocol (positive/negative controls, perturbation, lipidomics/assay readout, and explicit falsification threshold).

---

## 5. Phased Execution Roadmap

- **Phase 0 (Setup):** Environment provisioning (`uv`, Python 3.11, `cellxgene-census`, scientific stack), workspace structure, `PLAN.md`, `STATUS.md`, `LAB_NOTEBOOK.md`.
- **Phase 1 (API Discovery & Pilot Organ Benchmark — Human Liver & Gut):**
  - Introspect Census schema/version, Open Targets GraphQL schema, GTEx API v2, ChEMBL, IUPHAR, STRING, UniProt/InterPro, Europe PMC, and NCBI E-utilities.
  - Validate 60-gene manifest Ensembl IDs.
  - Run Engines 1–3 on pilot organ (**Liver**, plus Gut sanity check) and test **Positive Controls** (e.g., `CNR1` neuronal/brain vs liver baseline, `MGLL`/`ABHD12` myeloid/microglia, `GPR119` enteroendocrine L-cells, `NAPEPLD`/`FAAH` hepatocyte/enterocyte, `FAAH` rs324420 / Open Targets known associations) and **Negative/Permutation Controls** (random gene sets, shuffled donor labels, erythroid/housekeeping negative tissue).
- **Phase 2 (Full 11-Organ Engine 1 Sweep + Disease Rewiring + Spatial Verification):**
  - Run donor-level Sender–Receiver pipeline across all 11 organ systems; checkpoint per-organ Parquet tables under `results/engine1/`.
  - Run Healthy vs. Disease rewiring analysis across major diseases.
  - Run human spatial transcriptomics co-localization check on available Census spatial datasets.
- **Phase 3 (Full 60-Gene Engine 2 Sweep — Open Targets + GTEx):**
  - Run complete Open Targets L2G/credible-set/colocalization + GTEx tissue cis-eQTL sweep across all 60 genes; save under `results/engine2/`.
- **Phase 4 (Full Engine 3 Sweep — De Novo "Missing Piece" Discovery):**
  - Run cell-type-stratified partial-correlation discovery across multiple organs & studies, annotate via ChEMBL, IUPHAR/BPS, STRING, InterPro/UniProt; save under `results/engine3/`.
- **Phase 5 (Four-Gate Synthesis, Automated Novelty Audit, Falsification & Final Deliverables):**
  - Integrate Engines 1–3, run automated Europe PMC + PubMed novelty queries, log all rejected signals in `FALSIFIED_HYPOTHESES.md`, finalize `VALIDATION_BENCHMARKS.md`, and write `NOVEL_DISCOVERIES.md` with >= 5 ranked human discoveries and concrete wet-lab falsification protocols.
  - Run full end-to-end verification audit of all scripts and outputs on disk.
