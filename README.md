# CellGemma Postbiotic Diagnostic Benchmark

Code, configuration, automated tests, and manuscript source for:

> **Chemical Input Decoupling and Zero-Shot Collapse in CellGemma: A Leakage-Aware Diagnostic Benchmark of Gut Microbial Metabolites**  
> Sora Kato, Shoji Nishimura*  
> *Preprint (2026)*

## Overview

This repository implements a leakage-aware, cell-autonomous *in silico* perturbation diagnostic benchmark evaluating `google/cellgemma-e4b` across six open human intestinal epithelial, organoid, and microphysiological RNA-seq cohorts (21 contrasts, 58 disjoint Split-Control partitions, 2,560 GPU inferences) and 95 primary human colon organoid microarrays (`GSE123553`).

- **Benchmark Dataset (Zenodo):** [10.5281/zenodo.25081809](https://doi.org/10.5281/zenodo.25081809)
- **Model Weights:** [`google/cellgemma-e4b`](https://huggingface.co/google/cellgemma-e4b) (revision `6212145e0131d3744171739ea5232afc6aaa7c76`, Apache-2.0)

## Repository Structure

- `src/`: Preprocessing, RDKit chemical overlap auditing, Split-Control partitioning, PyDESeq2 & moderated-t differential expression, prompt generation, evaluation metrics, and figure rendering.
- `configs/`: Cohort definitions (`cohorts.yaml`), metabolite chemical specifications (`metabolites.yaml`), and CellGemma prompt templates (`cellgemma_prompt.yaml`).
- `tests/`: 80 automated unit and regression tests (`pytest`).
- `scripts/`: Preprint PDF build script (`build_preprint_pdf.py`) and stylesheet (`preprint_style.css`).
- `manuscript/`: Manuscript source (`draft.md`), BibTeX (`references.bib`), Figures 1–4 (`figures/`), and source data CSVs (`source_data/`).
- `docs/`: Pre-registered protocol specifications, audit logs, and verified numerical summaries.

## Quickstart & Verification

```bash
# Install dependencies (Python >= 3.11)
pip install -e ".[dev]"

# Run the full automated test suite (80 tests)
pytest -q
```

Set `CELLGEMMA_DATA_DIR` to point to your unpacked Zenodo dataset directory (`cellgemma_postbiotic_data_v1.0/`) when running evaluation or figure-reproduction scripts against the archived data.

## License

MIT License — see [LICENSE](LICENSE).
