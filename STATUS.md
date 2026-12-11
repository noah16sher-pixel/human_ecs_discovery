# Project Status

**Last Updated:** 2026-12-11 03:45 PST
**Current Phase:** Phase 5 — COMPLETE (All Mandatory Criteria Verified)

| Phase | Description | Status | Notes |
|---|---|---|---|
| Phase 0 | Workspace setup, `uv` + Python 3.11 + `cellxgene-census` install, `PLAN.md` | DONE | `.venv` + `ecs_manifest.py` (61 eCBome + 8 neg controls) |
| Phase 1 | API schema verification, 61-gene manifest resolution, Pilot Organ + Controls | DONE | `VALIDATION_BENCHMARKS.md` verified; 0/900 perm FDR FP |
| Phase 2 | Engine 1: Full 11-organ scRNA-seq Sender–Receiver, Disease Rewiring, Spatial verification | DONE | 7,785 pseudobulks; 423 suspension-consistent circuits; 30 strict rewiring; 5,416 spatial tests across 282 Visium sections |
| Phase 3 | Engine 2: Full 61-gene Open Targets & GTEx causal genetics/colocalization sweep + L2G audit | DONE | 8,605 credible sets; 55,761 colocs; 887 Rank-1 L2G causal colocs; 60 GTEx eQTL genes |
| Phase 4 | Engine 3: Cell-type-stratified partial-correlation & ChEMBL/Pharos/STRING/UniProt sweep | DONE | All 6 lineages across 5 organs (`18,462` genes); donor-deduplicated; annotated |
| Phase 5 | 4-Gate filtering, Europe PMC/PubMed/PMC novelty audit, final reports & verification | DONE | `FALSIFIED_HYPOTHESES.md`, `NOVEL_DISCOVERIES.md` (7 ranked discoveries), end-to-end script audit |

## Pinned Dataset & API Versions
- **CZ CELLxGENE Census:** `2025-11-08` (LTS stable; 96,591,226 primary human cells; 3,042,411 spatial records)
- **Open Targets Platform API:** `26.12.0` (`dataVersion 26.12`)
- **GTEx Portal API v2:** `gtex_v8` (GENCODE v26, 54 tissues)
- **Pharos/IDG GraphQL, ChEMBL REST, STRING v12, UniProt/InterPro REST, Europe PMC REST, NCBI PubMed & PMC E-utilities:** Verified HTTP 200.
