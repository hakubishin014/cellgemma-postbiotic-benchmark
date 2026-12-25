# Route Decision Log (Phase 0 / Task 0.1)

- **Date:** 2026-12-04
- **Task:** Phase 0 Task 0.1 — 30-minute timeboxed audit of open-access human Hirschsprung disease (HSCR) scRNA-seq/snRNA-seq count matrices
- **Model / Effort:** Gemini 4 Hydrogen (Medium)
- **Decision:** **Route B Confirmed** (Full Open-Data IBD Atlas: Healthy / UC / Inflammatory CD / Fibrostenotic CD)

---

## 1. Audit Scope & Exclusion Criteria
Per `GEMINI.md` (Section 1) and `RESEARCH_PLAN.md` (Section 0, Task 0.1):
- **Exclusion:** Any dataset hosted on **GSA-Human** or other controlled-access repositories requiring formal data access application/review is strictly excluded.
- **Requirement:** Immediately downloadable, open-access human HSCR scRNA-seq/snRNA-seq raw/UMI count matrices with donor-level metadata (sufficient for donor × state × cell-type pseudobulk with ≥ 30 cells per group).
- **Timebox:** 30 minutes.

---

## 2. Audit Findings

| Source / Accession | Organism / Context | Access Status | Assessment |
|---|---|---|---|
| **CNCB OMIX** (`ngdc.cncb.ac.cn/omix`) | Query: `Hirschsprung` | Open archive | No indexed open-access human HSCR scRNA-seq/snRNA-seq count matrix + donor metadata found. |
| **GSA-Human `HRA004266`** | Human HSCR intestinal fibrosis / stromal-epithelial crosstalk | **Controlled Access (GSA-Human)** | Excluded (requires data access application). |
| **GSA-Human `HRA002993`** | Human HSCR / HAEC immune & tuft/macrophage scRNA-seq | **Controlled Access (GSA-Human)** | Excluded (requires data access application). |
| **GSA-Human `HRA006505`** | Human HSCR colon biopsies (scRNA-seq / spatial) | **Controlled Access (GSA-Human)** | Excluded (requires data access application). |
| **NCBI GEO `GSE252061`** | Human hPSC-derived ENS progenitor transplantation into patient-derived tissue | Open (GEO) | Not a primary patient cohort atlas of ganglionic vs. aganglionic HSCR colon suitable for donor-level pseudobulk comparison. |

---

## 3. Conclusion & Next Steps
- **Outcome:** No immediately downloadable, application-free, high-quality human HSCR scRNA-seq/snRNA-seq count matrix with donor metadata was identified within the 30-minute timebox.
- **Confirmed Route:** **Route B** — Focus exclusively on fully open-access human IBD datasets spanning **Healthy Control (HC), Ulcerative Colitis (UC), Inflammatory Crohn's Disease (CD), and Fibrostenotic Crohn's Disease (CD)**:
  - **External Organoid Benchmark (Gate 1):** ArrayExpress `E-MTAB-7860`, `E-MTAB-9731`, `E-MTAB-10832` + GEO human colon organoid/Caco-2 butyrate/indole/bile acid RNA-seq
  - **IBD Discovery Cohorts:** Broad SCP `SCP1884` (Kong et al., CD), Broad SCP `SCP259` (Smillie et al., UC + HC), and open fibrostenotic CD atlas (non-inflamed / inflamed / stenotic)
  - **Independent Validation Cohorts (LOCO):** GEO `GSE214695`, `GSE266616`, `GSE255722`
- **Next Step (Task 0.2):** Prepare Task List & Implementation Plan for repository structure (`src/`, `configs/`, `notebooks/`, `tests/`), RDKit-validated `configs/metabolites.yaml`, `configs/cohorts.yaml`, `configs/cellgemma_prompt.yaml`, and `pytest` unit test scaffolding.
