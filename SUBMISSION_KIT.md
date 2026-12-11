# Copy-Paste Preprint & Peer-Review Submission Kit

Use the exact blocks below when uploading `manuscript_final.pdf` to **bioRxiv**, **OSF Preprints**, **Zenodo**, or **Peer Community In (PCI)**.

---

## 1. Metadata Fields (All Platforms)

- **Title:**
  `A Multi-Omic Atlas of the Human Endocannabinoidome Across Eleven Organ Systems Reveals Uncharacterized Lipid Transporters, Membrane Contact Bridges, and Beyond-Rodent Genetic Circuits`
- **Corresponding Author Block:**
  - **First Name:** `Noah Jared`
  - **Last Name:** `Sherman`
  - **Email:** `noah.sherman@icloud.com`
  - **ORCID iD:** `0009-0008-4993-1232` (`https://orcid.org/0009-0008-4993-1232`)
  - **Affiliation:** `Independent Researcher`
- **Target Categories:**
  - **bioRxiv Subject Area:** `Bioinformatics` (or `Genomics`)
  - **Peer Community In:** `PCI Genomics` or `PCI Mathematical & Computational Biology`
  - **OSF Preprints / Zenodo License:** `CC BY 4.0` (manuscript/data) & `MIT` (software)
- **Keywords (comma-separated):**
  `endocannabinoidome, endocannabinoid system, single-cell RNA-seq, spatial transcriptomics, Open Targets, Locus-to-Gene colocalization, GRAMD2B, ABCC4, C1orf115, GDPD1`

---

## 2. Abstract (Copy-Paste Plain Text)

Standard single-cell ligand–receptor inference frameworks are restricted to peptide and protein interactions, leaving bioactive lipid signaling networks largely unmapped in human tissues. Furthermore, translational endocannabinoid research relies heavily on rodent knockouts that diverge from human physiology—lacking primate-specific enzymes such as FAAH2 and omitting human cis-regulatory variation. Here we present an integrated, four-gate quantitative computational discovery framework across a curated 61-gene human endocannabinoidome (eCBome) manifest spanning all 11 major human organ systems, generating prioritized, experimentally falsifiable human hypotheses. First, streaming 2,889,386 primary human cells (113 studies, 1,016 donors, 7,785 donor–cell-type pseudobulks) and 612,054 spatial Visium spots (281 tissue sections, 163 donors) from CZ CELLxGENE Census (2025-11-08), we construct a cell-type-resolved map of lipid "Sender–Receiver" circuits, identifying 423 suspension-consistent circuits and 6 strict within-dataset disease rewiring shifts (FDR < 0.05) while eliminating 84 sparsity-confounded false positives. Second, querying Open Targets Platform (26.12.0; 8,605 credible sets, 55,761 colocalizations) and GTEx v8 (25,198 cis-eQTLs across 60 genes), we perform causal Locus-to-Gene (L2G) deconvolution across 5,082 colocalized GWAS credible sets, isolating 887 Rank-1 L2G causal gene–trait pairs across 49 genes while rejecting 902 linkage-disequilibrium (LD) hitchhiking or trans-pQTL artifacts. Third, computing donor-deduplicated, covariate-residualized partial Spearman networks across 420,680 cells (18,462 protein-coding genes) in six human lineages across five organs, we uncover 528 replicated transporter, orphan GPCR, hydrolase, and scaffolding partners. Combining these three engines with alias-aware PubMed, NCBI PMC full-text, and Europe PMC literature auditing yields five primary candidate human discoveries—led by hepatocyte/microglial NAPEPLD/ABHD12–GRAMD2B (Tdark) membrane-contact coupling, brain DAGLB–ABCC4 (MRP4) efflux coupling extending human DAGLB–HDL/ApoA1 genetics, conserved brain–gut ABHD12–C1orf115 (RDD1) trafficking, GDPD1 (GDE4) cis-regulatory convergence on ether-phospholipids (O-16:0/20:4), HbA1c, and leukocyte counts (H4 = 0.93–1.00), and a human renal podocyte NAE-to-proximal-tubule TRPV1/PPARA paracrine circuit—plus three high-priority secondary brain–kidney candidates (ABHD12–SLC45A4, FAAH–SLC38A10, ABHD6–GPR155/LYCHOS), each paired with an explicit wet-lab falsification protocol.

---

## 3. Code & Data Availability Statement

All reproducible Python pipeline scripts, curated gene manifests, derived Parquet/CSV summary tables, control/permutation benchmarks, rejected hypothesis logs, and publication figures are publicly archived at `https://github.com/noah16sher-pixel/human_ecs_discovery` (Zenodo archive DOI: `10.5281/zenodo.25099840`, `https://doi.org/10.5281/zenodo.25099840`). Underlying source cohorts remain openly accessible via CZ CELLxGENE Census (`2025-11-08`), Open Targets Platform (`26.12.0`), and GTEx Portal (`gtex_v8`).

---

## 4. Conflict of Interest & Ethics Declarations

- **Competing Interests Statement:** `The author declares no competing interests.`
- **Ethics Statement:** `This study exclusively re-analyzes de-identified, publicly available human transcriptomic and genetic summary datasets (CZ CELLxGENE Census, Open Targets Platform, and GTEx v8). No new human subjects were recruited and no animal experiments were performed.`

---

## 5. AI Assistance Disclosure Statement

`Under the author's direction, the AI research assistant Gemini 4 Hydrogen assisted with Python pipeline engineering, cloud data streaming (CZ CELLxGENE Census), API querying (Open Targets, GTEx v8, PubMed, CrossRef, Europe PMC), statistical permutation calibration, figure generation, and LaTeX/Markdown manuscript drafting. No experimental wet-lab data were generated by AI; all reported statistics were programmatically audited against output files in results/, and all claims, literature citations, and interpretations were reviewed and approved by the human author (Noah Jared Sherman), who takes full responsibility for the work.`

---

## 6. Cover Letter (for PCI / Journal Submission)

Dear Editors,

Please find enclosed our manuscript, *"A Multi-Omic Atlas of the Human Endocannabinoidome Across Eleven Organ Systems Reveals Uncharacterized Lipid Transporters, Membrane Contact Bridges, and Beyond-Rodent Genetic Circuits,"* for consideration as a computational resource and discovery article.

Conventional single-cell cell–cell communication pipelines focus exclusively on protein ligand–receptor pairs, leaving bioactive lipid signaling largely unmapped across human organs, while murine knockouts fail to capture human regulatory variation or primate-specific genes such as *FAAH2*. Using strict donor-level permutation calibration (0/900 false positives), locus-to-gene (L2G) causal filtering (eliminating 902 LD-hitchhiking and trans-pQTL artifacts), and donor-deduplicated partial Spearman networks across 2.89 million primary human cells, 281 spatial Visium sections, and Open Targets/GTEx human genetics, we construct an eleven-organ human eCBome atlas and nominate prioritized, experimentally falsifiable hypotheses—including *NAPEPLD*–*GRAMD2B*, *DAGLB*–*ABCC4* (*MRP4*), *ABHD12*–*C1orf115*, *GDPD1* (*GDE4*) ether-phospholipid/glycemic pleiotropy, and a renal podocyte-to-proximal-tubule paracrine circuit.

All reproducible code, summary data tables, negative-control benchmarks, rejected hypotheses, and wet-lab falsification protocols are openly available (`https://github.com/noah16sher-pixel/human_ecs_discovery`), and AI tooling assistance (Gemini 4 Hydrogen) is transparently disclosed. This manuscript has not been published elsewhere and is not under review at another journal. Thank you for your time and consideration.

Sincerely,  
**Noah Jared Sherman**  
Independent Researcher | ORCID: `0009-0008-4993-1232` | `noah.sherman@icloud.com`
