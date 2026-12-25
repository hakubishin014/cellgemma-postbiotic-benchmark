# Gate 1 External Benchmark Schema & Experimental Design Audit (Phase 1 / Task 1.1)

- **Audit Date:** 2026-12-04
- **Source Directory:** `data/gate1_benchmarks/`

## 1. File Schema Summary (All 7 Datasets)

| Accession | File | Delimiter | Gene IDs | Value Type | Shape (Rows × Samples) | Missing | Split-Control Mode | DEG Method |
|---|---|---|---|---|---:|---:|---|---|
| `GSE200309` | `GSE200309_TxImport.GeneLevel.counts.GEO.txt.gz` | TAB | Ensembl (ENSG...) | `float_tximport_counts` | 60,237 × 21 | 0 | circular_n=3 (1 C_in / 2 C_eval × 3) | PyDESeq2 (rounded TxImport counts) |
| `GSE298547` | `GSE298547_RNAseq_HCT116_Caco2_butyrate_figS4_counts.csv.gz` | COMMA | ENTREZID + HGNC SYMBOL | `integer_raw_counts` | 23,434 × 12 | 0 | circular_n=3 (1 C_in / 2 C_eval × 3) | PyDESeq2 |
| `GSE298547` | `GSE298547_RNAseq_HCT116_DMEM_6hr_SCFAs_fig3_counts.csv.gz` | COMMA | ENTREZID + HGNC SYMBOL | `integer_raw_counts` | 23,434 × 18 | 0 | circular_n=3 (1 C_in / 2 C_eval × 3) | PyDESeq2 |
| `GSE298547` | `GSE298547_RNAseq_HCT116_inhibitors_fig4_counts.csv.gz` | COMMA | ENTREZID + HGNC SYMBOL | `integer_raw_counts` | 23,434 × 15 | 0 | circular_n=3 (1 C_in / 2 C_eval × 3) | PyDESeq2 |
| `GSE198478` | `GSE198478_gene_id_featureCounts_copy.tsv.gz` | TAB | HGNC SYMBOL / Ensembl-like non-coding (AL.../AC...) | `integer_raw_counts` | 60,591 × 24 | 0 | balanced_n=6 (3 C_in / 3 C_eval × 2 splits) | PyDESeq2 |
| `GSE312490` | `GSE312490_raw_counts_all_samples.txt.gz` | TAB | HGNC SYMBOL (contains tRNAs e.g. TRNP/TRNT) | `integer_raw_counts` | 59,251 × 44 | 0 | batch_stratified_balanced_n=7 (Batch1+Batch2) | PyDESeq2 (~ batch + condition) |
| `GSE228409` | `GSE228409_IHL.xls.gz` | XLS_BINARY | Ensembl (Gene id) + HGNC (Gene name) | `fpkm_or_normalized_float (tpm_float)` | 34,024 × 9 | 234 | circular_n=3 (LPS_pos vs ILA_plus_LPS) | Empirical-Bayes moderated t-test (log2(x+1)) |
| `GSE135428` | `GSE135428_MPS_samples_RPKMs.txt.gz` | TAB | HGNC GeneSymbol + biotype + Ensembl Gene | `rpkm_float` | 58,234 × 26 | 21 | circular_n=3 (LiverMPS); Tr/Th17 n=1 INELIGIBLE | Empirical-Bayes moderated t-test (limma-trend eq on log2(RPKM+1)) |
| `GSE123553` | `GSE123553_RAW.tar` | TAR_CEL | Affymetrix Probe IDs (GPL20650) | `affy_cel_archive` | 95 × 95 | 0 | auxiliary_microarray_track (excluded from primary RNA-seq JSONL) | Auxiliary Series Matrix / module reference only |

## 2. Per-Dataset Replicate Structure & Critical Caveats

### `GSE200309` — `GSE200309_TxImport.GeneLevel.counts.GEO.txt.gz`
- **Groups (`n`):** `{"butyrate_1mM": 3, "butyrate_10mM": 3, "acetate_1mM": 3, "acetate_10mM": 3, "propionate_1mM": 3, "propionate_10mM": 3, "control_water": 3}`
- **Split-Control:** circular_n=3 (1 C_in / 2 C_eval × 3)
- **DEG Method:** PyDESeq2 (rounded TxImport counts)
- **Notes:** Integer columns 1..21 correspond 1:1 to GSM6030852..GSM6030872; iPSC human intestinal epithelium.

### `GSE298547` — `GSE298547_RNAseq_HCT116_Caco2_butyrate_figS4_counts.csv.gz`
- **Groups (`n`):** `{"HCT116_Vehicle": 3, "HCT116_Butyrate": 3, "Caco2_Vehicle": 3, "Caco2_Butyrate": 3}`
- **Split-Control:** circular_n=3 (1 C_in / 2 C_eval × 3)
- **DEG Method:** PyDESeq2
- **Notes:** Caco-2 (16h) & HCT-116 (24h) butyrate vs vehicle

### `GSE298547` — `GSE298547_RNAseq_HCT116_DMEM_6hr_SCFAs_fig3_counts.csv.gz`
- **Groups (`n`):** `{"vehicle": 3, "Propionate": 3, "Butyrate": 3, "Acetate": 3, "SCFAs_mix_5mM": 3, "SCFAs_mix_15mM": 3}`
- **Split-Control:** circular_n=3 (1 C_in / 2 C_eval × 3)
- **DEG Method:** PyDESeq2
- **Notes:** HCT-116 6h single SCFAs (Propionate/Butyrate/Acetate) & 1:1:1 mixes

### `GSE298547` — `GSE298547_RNAseq_HCT116_inhibitors_fig4_counts.csv.gz`
- **Groups (`n`):** `{"DMSO": 3, "DMSO_Butyrate": 3, "Entinostat_HDACi": 3, "A485_p300i": 3, "A485_Butyrate": 3}`
- **Split-Control:** circular_n=3 (1 C_in / 2 C_eval × 3)
- **DEG Method:** PyDESeq2
- **Notes:** HCT-116 HPLM 24h Butyrate & Entinostat (HDACi positive control)

### `GSE198478` — `GSE198478_gene_id_featureCounts_copy.tsv.gz`
- **Groups (`n`):** `{"Control": 6, "Butyrate_5mM": 6, "BileAcid_LCA_DCA_UDCA_50uM": 6, "Combo": 6}`
- **Split-Control:** balanced_n=6 (3 C_in / 3 C_eval × 2 splits)
- **DEG Method:** PyDESeq2
- **Notes:** T84 colonic cells; BileAcid is 3-compound mix (LCA+DCA+UDCA), Combo is 4-compound mix.

### `GSE312490` — `GSE312490_raw_counts_all_samples.txt.gz`
- **Groups (`n`):** `{"WT_No_Treatment": 8, "WT_DMSO": 7, "WT_UroA": 8, "NEC_No_Treatment": 7, "NEC_DMSO": 7, "NEC_UroA": 7}`
- **Split-Control:** batch_stratified_balanced_n=7 (Batch1+Batch2)
- **DEG Method:** PyDESeq2 (~ batch + condition)
- **Notes:** Primary human neonatal enteroids across 2 batches (Batch1 & Batch2); requires batch covariate.

### `GSE228409` — `GSE228409_IHL.xls.gz`
- **Groups (`n`):** `{"DMSO_neg": 3, "LPS_pos": 3, "ILA_plus_LPS": 3}`
- **Split-Control:** circular_n=3 (LPS_pos vs ILA_plus_LPS)
- **DEG Method:** Empirical-Bayes moderated t-test (log2(x+1))
- **Notes:** OLE2 binary .xls (sheet IHLEQC~M); col_sums median=947,387.0; neg=DMSO (n=3), pos=LPS (n=3), ILA=ILA+LPS (n=3) in SW480 cells. Values are continuous FPKM/normalized floats -> use moderated-t on log2(x+1).

### `GSE135428` — `GSE135428_MPS_samples_RPKMs.txt.gz`
- **Groups (`n`):** `{"LiverMPS_Ctrl (1L*)": 3, "LiverMPS_SCFA (2L*S)": 3, "LiverMPS_TregTh17 (3L*l)": 3, "LiverMPS_TregTh17_SCFA (4L*Sl)": 3, "LiverMPS_IsoCtrl_LCA_LCB": 9, "Colon_Epithelium_Unperturbed": 3, "TregTh17_IFN_IL12_only": 1, "TregTh17_IFN_IL12_SCFA": 1}`
- **Split-Control:** circular_n=3 (LiverMPS); Tr/Th17 n=1 INELIGIBLE
- **DEG Method:** Empirical-Bayes moderated t-test (limma-trend eq on log2(RPKM+1))
- **Notes:** CRITICAL: n=3 SCFA-perturbed arms are Liver MPS (Hepatocytes+Kupffer), NOT colon epithelium (Epithelium has n=3 unperturbed controls only; Tr/Th17 +/- SCFA has n=1 and is excluded). Retained as secondary_cross_tissue_paradox benchmark.

### `GSE123553` — `GSE123553_RAW.tar`
- **Groups (`n`):** `{"EpOCs_dEpOCs_4donors_4timepoints_3doses": 95}`
- **Split-Control:** auxiliary_microarray_track (excluded from primary RNA-seq JSONL)
- **DEG Method:** Auxiliary Series Matrix / module reference only
- **Notes:** 95 CEL files in tar; kept separate from Primary RNA-seq Gate 1 track.
