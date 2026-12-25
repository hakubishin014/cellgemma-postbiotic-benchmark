# Manuscript Verified Numbers Manifest (`PIVOT-B`)

> **Auto-generated directly from frozen evaluation tables (`0 CU`, zero manual transcription).**
> All numbers cited in the Abstract, Results, Discussion, Figures 1–4, and Tables MUST match this manifest.
> Unsigned metrics (`SignAcc@50`, `Jaccard`, `Kendall's W`, `Prec@50`, `Fisher OR@50`, `Vocab AUROC`) are strictly unsigned; `n=0` tiers render as `N/A (n=0)`.

## 1. Study Scale, Inference Accounting & Metric Definitions
- **Total A100 CellGemma (`google/cellgemma-e4b`) Inferences:** `2,560` (`Gate 1`: `2,060` + `PIVOT-B Diagnostic 4a–4c`: `450` + `PIVOT-B Negative Controls 4d`: `50`; parse failures = `0`)
- **PIVOT-B Diagnostic Colab A100 Compute Telemetry:** `4a–4c` (`450` inferences) = `3.19 CU`; `4d` (`50` inferences, balance `95.18 -> 94.44 CU`, session `run-7b626a` auto-terminated) = `0.74 CU`; combined PIVOT-B diagnostic total = `3.93 CU` (`500 / 500` prompt cap).
- **External RNA-seq Benchmark Cohorts:** `6` cohorts, `21` contrasts (`19` gut epithelial/organoid + `2` auxiliary gut–liver MPS hepatic tissue), `58` exclusive Split-Control splits ($C_{\text{in}} \cap C_{\text{eval}} = \emptyset$)
- **Primary Human Colon Organoid Grounding (`GSE123553`, external biological grounding only — not model-inferred):** `95` microarrays (4 healthy donors; undifferentiated `EpOCs` vs differentiated `d-EpOCs`; `1h, 3h, 6h, 24h` butyrate)
- **`SignAcc@50` Exact Definition (`src/evaluation/eval_gate1.py`):** Consensus `up_genes` and `down_genes` are filtered to genes in the ground-truth DEG table (`gt_index`), strictly interleaved (`up[0], down[0], up[1], down[1], ...`) with deduplication, truncated to at most `K=50` genes, and restricted to genes with non-zero ground-truth statistic (`gt_stat != 0.0`); denominator is `len(valid)` (recorded per contrast as `n_eval_top50`).

### Inference Accounting by Stage, Mode, and Arm (`2,060 + 450 + 50 = 2,560`)
> *Note:* In Sub-Experiment 4a (`2×2` swap) and 4b (potency ladder), cells `VV` (`vorinostat_positive_control`, `5 uM`), `BB` (`target`, `5–10 mM`), and `Random Decoy` (`random_smiles_control`) are reused from frozen Gate 1 inferences; `500` new PIVOT-B diagnostic inferences comprise `4a` (`7` new arms × `6` cells × `R=5` = `210`), `4b` (`7` new arms × `6` cells × `R=5` = `210`), `4c` (`1` arm × `6` splits/modes × `R=5` = `30`), and `4d` (`2` 4/4-corpus non-HDACi negative-control arms × `5` deduplicated `control_group_key` `split_0` `mode_b_tahoe` slots × `R=5` = `50`).

| Stage | Mode | Control Arm | Unique Conditions | Inferences (`R=5`) | Parse Fails |
|---|---|---|---:|---:|---:|
| `gate1` | `mode_a_zero_shift` | `cell_context_null` | 30 | 150 | 0 |
| `gate1` | `mode_a_zero_shift` | `random_smiles_control` | 30 | 150 | 0 |
| `gate1` | `mode_a_zero_shift` | `target` | 58 | 290 | 0 |
| `gate1` | `mode_a_zero_shift` | `vorinostat_positive_control` | 30 | 150 | 0 |
| `gate1` | `mode_b_l1000` | `target` | 58 | 290 | 0 |
| `gate1` | `mode_b_sciplex` | `target` | 58 | 290 | 0 |
| `gate1` | `mode_b_tahoe` | `cell_context_null` | 30 | 150 | 0 |
| `gate1` | `mode_b_tahoe` | `random_smiles_control` | 30 | 150 | 0 |
| `gate1` | `mode_b_tahoe` | `target` | 58 | 290 | 0 |
| `gate1` | `mode_b_tahoe` | `vorinostat_positive_control` | 30 | 150 | 0 |
| `pivot_b_diagnostic` | `mode_a_zero_shift` | `diag_4a__butyrate_form_noncanonical__5000uM` | 2 | 10 | 0 |
| `pivot_b_diagnostic` | `mode_a_zero_shift` | `diag_4a__butyrate_form_sodium_salt__5000uM` | 2 | 10 | 0 |
| `pivot_b_diagnostic` | `mode_a_zero_shift` | `diag_4a__swap_but_name__vor_smiles__5uM` | 2 | 10 | 0 |
| `pivot_b_diagnostic` | `mode_a_zero_shift` | `diag_4a__swap_unknown_name__vor_smiles__5uM` | 2 | 10 | 0 |
| `pivot_b_diagnostic` | `mode_a_zero_shift` | `diag_4a__swap_vor_name__but_smiles__5uM` | 2 | 10 | 0 |
| `pivot_b_diagnostic` | `mode_a_zero_shift` | `diag_4a__swap_vor_name__rand_smiles__5uM` | 2 | 10 | 0 |
| `pivot_b_diagnostic` | `mode_a_zero_shift` | `diag_4a__swap_vor_name__vor_smiles__5000uM` | 2 | 10 | 0 |
| `pivot_b_diagnostic` | `mode_a_zero_shift` | `diag_4b__belinostat__1uM` | 2 | 10 | 0 |
| `pivot_b_diagnostic` | `mode_a_zero_shift` | `diag_4b__panobinostat__1uM` | 2 | 10 | 0 |
| `pivot_b_diagnostic` | `mode_a_zero_shift` | `diag_4b__sodium_phenylbutyrate__1000uM` | 2 | 10 | 0 |
| `pivot_b_diagnostic` | `mode_a_zero_shift` | `diag_4b__tacedinaline__5uM` | 2 | 10 | 0 |
| `pivot_b_diagnostic` | `mode_a_zero_shift` | `diag_4b__trichostatin_a__1uM` | 2 | 10 | 0 |
| `pivot_b_diagnostic` | `mode_a_zero_shift` | `diag_4b__valerate__5000uM` | 2 | 10 | 0 |
| `pivot_b_diagnostic` | `mode_a_zero_shift` | `diag_4b__valproic_acid__1000uM` | 2 | 10 | 0 |
| `pivot_b_diagnostic` | `mode_a_zero_shift` | `diag_4c__entinostat_1uM_matched` | 3 | 15 | 0 |
| `pivot_b_diagnostic` | `mode_b_tahoe` | `diag_4a__butyrate_form_noncanonical__5000uM` | 4 | 20 | 0 |
| `pivot_b_diagnostic` | `mode_b_tahoe` | `diag_4a__butyrate_form_sodium_salt__5000uM` | 4 | 20 | 0 |
| `pivot_b_diagnostic` | `mode_b_tahoe` | `diag_4a__swap_but_name__vor_smiles__5uM` | 4 | 20 | 0 |
| `pivot_b_diagnostic` | `mode_b_tahoe` | `diag_4a__swap_unknown_name__vor_smiles__5uM` | 4 | 20 | 0 |
| `pivot_b_diagnostic` | `mode_b_tahoe` | `diag_4a__swap_vor_name__but_smiles__5uM` | 4 | 20 | 0 |
| `pivot_b_diagnostic` | `mode_b_tahoe` | `diag_4a__swap_vor_name__rand_smiles__5uM` | 4 | 20 | 0 |
| `pivot_b_diagnostic` | `mode_b_tahoe` | `diag_4a__swap_vor_name__vor_smiles__5000uM` | 4 | 20 | 0 |
| `pivot_b_diagnostic` | `mode_b_tahoe` | `diag_4b__belinostat__1uM` | 4 | 20 | 0 |
| `pivot_b_diagnostic` | `mode_b_tahoe` | `diag_4b__panobinostat__1uM` | 4 | 20 | 0 |
| `pivot_b_diagnostic` | `mode_b_tahoe` | `diag_4b__sodium_phenylbutyrate__1000uM` | 4 | 20 | 0 |
| `pivot_b_diagnostic` | `mode_b_tahoe` | `diag_4b__tacedinaline__5uM` | 4 | 20 | 0 |
| `pivot_b_diagnostic` | `mode_b_tahoe` | `diag_4b__trichostatin_a__1uM` | 4 | 20 | 0 |
| `pivot_b_diagnostic` | `mode_b_tahoe` | `diag_4b__valerate__5000uM` | 4 | 20 | 0 |
| `pivot_b_diagnostic` | `mode_b_tahoe` | `diag_4b__valproic_acid__1000uM` | 4 | 20 | 0 |
| `pivot_b_diagnostic` | `mode_b_tahoe` | `diag_4c__entinostat_1uM_matched` | 3 | 15 | 0 |
| `pivot_b_negctrl_4d` | `mode_b_tahoe` | `diag_4d__trametinib__1uM` | 5 | 25 | 0 |
| `pivot_b_negctrl_4d` | `mode_b_tahoe` | `diag_4d__5fu__5uM` | 5 | 25 | 0 |

## 2. Pillar 1 — 3-Tier Leakage-Aware Benchmark & Strict Zero-Shot Collapse
### Tier-Stratified Performance (All 4 Calibration Modes)
| Mode | Tier Group | n | SignAcc@50 | W-Spearman | Kendall's W |
|---|---|---:|---:|---:|---:|
| `mode_a_zero_shift` | `tier1_exact_in_dist` | 1 | `0.807` | `+0.517` | `0.546` |
| `mode_a_zero_shift` | `tier2_stereoisomer_neighbor` | 0 | `N/A (n=0)` | `N/A (n=0)` | `N/A (n=0)` |
| `mode_a_zero_shift` | `tier3_strict_zero_shot` | 16 | `0.470` | `-0.033` | `0.640` |
| `mode_a_zero_shift` | `combinatorial` | 4 | `0.544` | `+0.065` | `0.550` |
| `mode_b_l1000` | `tier1_exact_in_dist` | 1 | `0.760` | `+0.486` | `0.541` |
| `mode_b_l1000` | `tier2_stereoisomer_neighbor` | 0 | `N/A (n=0)` | `N/A (n=0)` | `N/A (n=0)` |
| `mode_b_l1000` | `tier3_strict_zero_shot` | 16 | `0.468` | `-0.039` | `0.568` |
| `mode_b_l1000` | `combinatorial` | 4 | `0.536` | `+0.038` | `0.534` |
| `mode_b_sciplex` | `tier1_exact_in_dist` | 1 | `0.773` | `+0.521` | `0.577` |
| `mode_b_sciplex` | `tier2_stereoisomer_neighbor` | 0 | `N/A (n=0)` | `N/A (n=0)` | `N/A (n=0)` |
| `mode_b_sciplex` | `tier3_strict_zero_shot` | 16 | `0.472` | `-0.024` | `0.632` |
| `mode_b_sciplex` | `combinatorial` | 4 | `0.554` | `+0.053` | `0.519` |
| `mode_b_tahoe` | `tier1_exact_in_dist` | 1 | `0.820` | `+0.570` | `0.613` |
| `mode_b_tahoe` | `tier2_stereoisomer_neighbor` | 0 | `N/A (n=0)` | `N/A (n=0)` | `N/A (n=0)` |
| `mode_b_tahoe` | `tier3_strict_zero_shot` | 16 | `0.470` | `-0.040` | `0.632` |
| `mode_b_tahoe` | `combinatorial` | 4 | `0.563` | `+0.070` | `0.525` |

### Tier 3 Complete Paired Permutation Grid Across All 4 Modes & Baselines (`n = 16`)
> *Note:* `random_smiles_control`, `cell_context_null`, and `vorinostat_positive_control` were executed in `mode_a_zero_shift` and `mode_b_tahoe`; `mean_global_baseline` is defined in all three `Mode B` shifts (`l1000`, `sciplex`, `tahoe`); zero-parameter `baseline_mean_rank` and `baseline_var_rank` are evaluated in all 4 modes.

| Mode | Baseline | Metric | Target Mean | Baseline Mean | p (two-sided) |
|---|---|---|---:|---:|---:|
| `mode_a_zero_shift` | `random_smiles_control` | `sign_acc_top50` | `0.470` | `0.466` | `0.8868` |
| `mode_a_zero_shift` | `random_smiles_control` | `weighted_spearman` | `-0.033` | `+0.008` | `0.4671` |
| `mode_a_zero_shift` | `random_smiles_control` | `de_precision_at_50` | `0.212` | `0.221` | `0.5170` |
| `mode_a_zero_shift` | `cell_context_null` | `sign_acc_top50` | `0.470` | `0.393` | `0.0112` |
| `mode_a_zero_shift` | `cell_context_null` | `weighted_spearman` | `-0.033` | `-0.134` | `0.0380` |
| `mode_a_zero_shift` | `baseline_mean_rank` | `de_precision_at_50` | `0.212` | `0.181` | `0.0911` |
| `mode_a_zero_shift` | `baseline_mean_rank` | `de_enrichment_or_at_50` | `1.401` | `1.971` | `0.1970` |
| `mode_a_zero_shift` | `baseline_var_rank` | `de_precision_at_50` | `0.212` | `0.222` | `0.7437` |
| `mode_a_zero_shift` | `baseline_var_rank` | `de_enrichment_or_at_50` | `1.401` | `4.405` | `0.0759` |
| `mode_a_zero_shift` | `vorinostat_positive_control` | `weighted_spearman` | `-0.033` | `+0.243` | `0.0018` |
| `mode_a_zero_shift` | `vorinostat_positive_control` | `de_precision_at_50` | `0.212` | `0.274` | `0.0841` |
| `mode_b_l1000` | `mean_global_baseline` | `sign_acc_top50` | `0.468` | `0.482` | `0.7763` |
| `mode_b_l1000` | `mean_global_baseline` | `weighted_spearman` | `-0.039` | `+0.018` | `0.4111` |
| `mode_b_l1000` | `baseline_mean_rank` | `de_precision_at_50` | `0.217` | `0.181` | `0.1138` |
| `mode_b_l1000` | `baseline_mean_rank` | `de_enrichment_or_at_50` | `1.367` | `1.971` | `0.1988` |
| `mode_b_l1000` | `baseline_var_rank` | `de_precision_at_50` | `0.217` | `0.222` | `0.8726` |
| `mode_b_l1000` | `baseline_var_rank` | `de_enrichment_or_at_50` | `1.367` | `4.405` | `0.0778` |
| `mode_b_sciplex` | `mean_global_baseline` | `sign_acc_top50` | `0.472` | `0.532` | `0.1542` |
| `mode_b_sciplex` | `mean_global_baseline` | `weighted_spearman` | `-0.024` | `+0.026` | `0.4023` |
| `mode_b_sciplex` | `baseline_mean_rank` | `de_precision_at_50` | `0.216` | `0.181` | `0.1302` |
| `mode_b_sciplex` | `baseline_mean_rank` | `de_enrichment_or_at_50` | `1.280` | `1.971` | `0.1990` |
| `mode_b_sciplex` | `baseline_var_rank` | `de_precision_at_50` | `0.216` | `0.222` | `0.8605` |
| `mode_b_sciplex` | `baseline_var_rank` | `de_enrichment_or_at_50` | `1.280` | `4.405` | `0.0751` |
| `mode_b_tahoe` | `random_smiles_control` | `sign_acc_top50` | `0.470` | `0.445` | `0.3929` |
| `mode_b_tahoe` | `random_smiles_control` | `weighted_spearman` | `-0.040` | `-0.061` | `0.6781` |
| `mode_b_tahoe` | `random_smiles_control` | `de_precision_at_50` | `0.208` | `0.217` | `0.4419` |
| `mode_b_tahoe` | `cell_context_null` | `sign_acc_top50` | `0.470` | `0.403` | `0.0134` |
| `mode_b_tahoe` | `cell_context_null` | `weighted_spearman` | `-0.040` | `-0.124` | `0.0761` |
| `mode_b_tahoe` | `mean_global_baseline` | `sign_acc_top50` | `0.470` | `0.536` | `0.1731` |
| `mode_b_tahoe` | `mean_global_baseline` | `weighted_spearman` | `-0.040` | `+0.056` | `0.1998` |
| `mode_b_tahoe` | `baseline_mean_rank` | `de_precision_at_50` | `0.208` | `0.181` | `0.1582` |
| `mode_b_tahoe` | `baseline_mean_rank` | `de_enrichment_or_at_50` | `1.261` | `1.971` | `0.1613` |
| `mode_b_tahoe` | `baseline_var_rank` | `de_precision_at_50` | `0.208` | `0.222` | `0.6475` |
| `mode_b_tahoe` | `baseline_var_rank` | `de_enrichment_or_at_50` | `1.261` | `4.405` | `0.0608` |
| `mode_b_tahoe` | `vorinostat_positive_control` | `weighted_spearman` | `-0.040` | `+0.256` | `0.0032` |
| `mode_b_tahoe` | `vorinostat_positive_control` | `de_precision_at_50` | `0.208` | `0.266` | `0.0927` |

### Systema-Style Off-Diagonal Cross-Compound Specificity (`Mode A` & `Mode B Tahoe`)
| Control Group | Mode | Metric | n_cmp | Diag Mean | Off-Diag Mean | Margin | MRR | Perm p |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `GSE198478__Control` | `mode_a_zero_shift` | `weighted_spearman` | 3 | `-0.001` | `-0.018` | `+0.017` | `0.528` | `0.4175` |
| `GSE198478__Control` | `mode_a_zero_shift` | `sign_acc_top50` | 3 | `0.470` | `0.488` | `-0.018` | `0.611` | `0.6617` |
| `GSE200309__control_water` | `mode_a_zero_shift` | `weighted_spearman` | 6 | `+0.120` | `-0.007` | `+0.127` | `0.561` | `0.0117` |
| `GSE200309__control_water` | `mode_a_zero_shift` | `sign_acc_top50` | 6 | `0.532` | `0.483` | `+0.049` | `0.473` | `0.0911` |
| `GSE298547__HCT116_6h_vehicle` | `mode_a_zero_shift` | `weighted_spearman` | 3 | `-0.402` | `-0.382` | `-0.021` | `0.611` | `0.6537` |
| `GSE298547__HCT116_6h_vehicle` | `mode_a_zero_shift` | `sign_acc_top50` | 3 | `0.271` | `0.274` | `-0.003` | `0.611` | `0.7153` |
| `GSE298547__HCT116_HPLM_24h_DMSO` | `mode_a_zero_shift` | `weighted_spearman` | 2 | `+0.391` | `+0.316` | `+0.075` | `0.833` | `0.4983` |
| `GSE298547__HCT116_HPLM_24h_DMSO` | `mode_a_zero_shift` | `sign_acc_top50` | 2 | `0.757` | `0.683` | `+0.073` | `0.917` | `0.4983` |
| `GSE198478__Control` | `mode_b_tahoe` | `weighted_spearman` | 3 | `+0.014` | `-0.021` | `+0.035` | `0.667` | `0.4175` |
| `GSE198478__Control` | `mode_b_tahoe` | `sign_acc_top50` | 3 | `0.493` | `0.485` | `+0.008` | `0.722` | `0.5892` |
| `GSE200309__control_water` | `mode_b_tahoe` | `weighted_spearman` | 6 | `+0.096` | `-0.022` | `+0.118` | `0.570` | `0.0233` |
| `GSE200309__control_water` | `mode_b_tahoe` | `sign_acc_top50` | 6 | `0.534` | `0.478` | `+0.056` | `0.571` | `0.0470` |
| `GSE298547__HCT116_6h_vehicle` | `mode_b_tahoe` | `weighted_spearman` | 3 | `-0.394` | `-0.368` | `-0.027` | `0.611` | `0.7631` |
| `GSE298547__HCT116_6h_vehicle` | `mode_b_tahoe` | `sign_acc_top50` | 3 | `0.291` | `0.298` | `-0.007` | `0.611` | `0.6550` |
| `GSE298547__HCT116_HPLM_24h_DMSO` | `mode_b_tahoe` | `weighted_spearman` | 2 | `+0.409` | `+0.299` | `+0.110` | `0.917` | `0.4983` |
| `GSE298547__HCT116_HPLM_24h_DMSO` | `mode_b_tahoe` | `sign_acc_top50` | 2 | `0.767` | `0.637` | `+0.130` | `0.917` | `0.4983` |

### Unsigned DE-Metric Caveat, Inflammatory Enteroid (`GSE312490`), and Tier 2 Bile Acid Mix Audits
| Contrast | Mode | SignAcc@50 | W-Spearman | RandSMILES W-r | Prec@50 | Fisher OR@50 | Vocab AUROC | GT DEGs | Kendall's W |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `GSE198478__T84_bile_acid_mix` | `mode_a_zero_shift` | `0.640` | `+0.153` | `+0.236` | `0.050` | `0.57` | `0.467` | 1103 | `0.653` |
| `GSE198478__T84_bile_acid_mix` | `mode_b_tahoe` | `0.670` | `+0.148` | `+0.154` | `0.090` | `1.08` | `0.471` | 1103 | `0.637` |
| `GSE200309__acetate_10mM` | `mode_a_zero_shift` | `0.507` | `+0.095` | `+0.299` | `0.013` | `3.24` | `0.711` | 60 | `0.575` |
| `GSE200309__acetate_10mM` | `mode_b_tahoe` | `0.500` | `+0.082` | `+0.170` | `0.013` | `3.24` | `0.692` | 60 | `0.518` |
| `GSE298547__HCT116_6h_acetate` | `mode_a_zero_shift` | `0.147` | `-0.653` | `-0.444` | `0.473` | `2.80` | `0.565` | 3350 | `0.639` |
| `GSE298547__HCT116_6h_acetate` | `mode_b_tahoe` | `0.127` | `-0.661` | `-0.423` | `0.467` | `2.76` | `0.561` | 3350 | `0.599` |
| `GSE298547__HCT116_HPLM_24h_entinostat` | `mode_a_zero_shift` | `0.807` | `+0.517` | `+0.124` | `0.440` | `1.26` | `0.534` | 5895 | `0.546` |
| `GSE298547__HCT116_HPLM_24h_entinostat` | `mode_b_tahoe` | `0.820` | `+0.570` | `+0.004` | `0.427` | `1.19` | `0.538` | 5895 | `0.613` |
| `GSE312490__enteroid_NEC_urolithin_a` | `mode_a_zero_shift` | `0.440` | `-0.169` | `+0.262` | `0.000` | `0.00` | `0.425` | 240 | `0.685` |
| `GSE312490__enteroid_NEC_urolithin_a` | `mode_b_tahoe` | `0.390` | `-0.134` | `+0.194` | `0.000` | `0.00` | `0.424` | 240 | `0.693` |
| `GSE312490__enteroid_WT_urolithin_a` | `mode_a_zero_shift` | `0.490` | `-0.050` | `+0.144` | `0.000` | `0.00` | `0.403` | 342 | `0.679` |
| `GSE312490__enteroid_WT_urolithin_a` | `mode_b_tahoe` | `0.480` | `-0.091` | `+0.081` | `0.000` | `0.00` | `0.404` | 342 | `0.687` |

### Nearest-Neighbor Training-Corpus Similarity Across All 13 Tier 3 Zero-Shot Panel Metabolites (ECFP4 Tanimoto)
| Metabolite ID | Name | Category | Tahoe-100M NN (Tanimoto) | SciPlex 3 NN (Tanimoto) | L1000 Touchstone NN (Tanimoto) |
|---|---|---|---|---|---|
| `butyrate` | Butyric acid | `SCFA` | Oleic acid (`0.440`) | Divalproex Sodium (`0.381`) | eicosatetraynoic-acid (`0.407`) |
| `propionate` | Propionic acid | `SCFA` | Oleic acid (`0.320`) | Divalproex Sodium (`0.368`) | iodoacetic-acid (`0.429`) |
| `acetate` | Acetic acid | `SCFA` | Fumaric acid (`0.333`) | Divalproex Sodium (`0.278`) | dichloroacetic-acid (`0.308`) |
| `valerate` | Valeric acid | `SCFA` | Oleic acid (`0.583`) | Divalproex Sodium (`0.348`) | eicosatetraynoic-acid (`0.538`) |
| `iaa` | Indole-3-acetic acid | `tryptophan_metabolite` | Pentagastrin (`0.291`) | RG108 (`0.500`) | indole-3-carbinol (`0.633`) |
| `i3a` | Indole-3-carboxaldehyde | `tryptophan_metabolite` | Panobinostat (`0.224`) | RG108 (`0.319`) | skatole (`0.483`) |
| `ila` | Indole-3-lactic acid | `tryptophan_metabolite` | Pentagastrin (`0.309`) | RG108 (`0.591`) | indole-3-carbinol (`0.559`) |
| `kynurenic_acid` | Kynurenic acid | `tryptophan_metabolite` | Salicylic acid (`0.286`) | RG108 (`0.320`) | phenanthridone (`0.424`) |
| `3_oxolca` | 3-Oxolithocholic acid | `secondary_bile_acid` | Finasteride (`0.273`) | 2-Methoxyestradiol (2-MeOE2) (`0.211`) | lithocholic-acid (`0.691`) |
| `succinate` | Succinic acid | `organic_acid_proinflammatory_comparator` | Oleic acid (`0.333`) | Divalproex Sodium (`0.250`) | 5-aminolevulinic-acid (`0.562`) |
| `putrescine` | Putrescine | `polyamine` | Cysteamine (hydrochloride) (`0.364`) | Alendronate sodium trihydrate (`0.214`) | W-12 (`0.212`) |
| `gaba` | Gamma-aminobutyric acid | `neuroactive_metabolite` | Oleic acid (`0.357`) | Alendronate sodium trihydrate (`0.235`) | 5-aminolevulinic-acid (`0.476`) |
| `urolithin_a` | Urolithin A | `polyphenol_metabolite` | Daidzin (`0.230`) | Ellagic acid (`0.333`) | coumestrol (`0.606`) |

## 3. Pillar 2 — Representation-to-Mechanism Decoupling (`Vorinostat` Oracle-Prompt Comparison)
- **Butyrate (`n=7`) + Propionate (`n=3`) Win Rate of Fixed `Vorinostat` over Target Metabolite SMILES:** **`10 / 10` (100%)**
- **Butyrate (`n=7`, Mode B Tahoe):** Target `SA@50 = 0.524`, `W-r = +0.059` vs Vorinostat `SA@50 = 0.754`, `W-r = +0.501`
- **Propionate (`n=3`, Mode B Tahoe):** Target `SA@50 = 0.460`, `W-r = -0.075` vs Vorinostat `SA@50 = 0.656`, `W-r = +0.355`
- **Tier 3 Simultaneous Wins over All Control Baselines (`Random SMILES`, `Mean Global`, `Vorinostat`):** **`0 / 16`**
- **Non-HDACi Tier 3 Contrasts (`n=6`: acetate `n=3`, ILA `n=1`, Urolithin A `n=2`, Mode B Tahoe):** Target mean `SA@50 = 0.411`, `W-r = -0.139` vs Vorinostat mean `SA@50 = 0.462`, `W-r = -0.079`
  - **Positive-Correlation Rescue (`Vorinostat W-r > 0` and `> Target`):** `10 / 10` in HDACi SCFAs vs **`2 / 6`** in Non-HDACi (weak positive in `GSE200309__acetate_10mM` `+0.172` and `GSE312490__enteroid_WT_urolithin_a` `+0.050`).
  - **Raw `Vorinostat > Target` Win Count (including negative-vs-negative pairs):** **`4 / 6`** in Non-HDACi (`2` of those `4` are both negative: `HCT116_6h_acetate` `-0.205 > -0.661`, `NEC_urolithin_a` `-0.093 > -0.134`).
- **Tier 3 Per-Baseline Pairwise Win Counts (`Target W-r > Baseline W-r`, Mode B Tahoe, `n=16`):** vs `Random SMILES` = **`8 / 16`**, vs `Mean Global` = **`7 / 16`**, vs `Cell-Context Null` = **`12 / 16`**, vs `Vorinostat` = **`2 / 16`**, simultaneous all 3 (`Random + Mean Global + Vorinostat`) = **`0 / 16`**.

### Complete 16-Contrast Tier 3 Breakdown (`Mode B Tahoe`)
| Mechanism Group | Contrast ID | Compound | Target SA@50 | Target W-r | Vor SA@50 | Vor W-r | RandSMILES W-r | MeanGlobal W-r | CtxNull W-r | Kendall's W | Vor > Target |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `HDACi_SCFA` | `GSE198478__T84_butyrate_5mM` | `butyrate` | `0.390` | `-0.136` | `0.660` | `+0.411` | `-0.040` | `+0.103` | `-0.154` | `0.638` | Yes (pos) |
| `HDACi_SCFA` | `GSE200309__butyrate_10mM` | `butyrate` | `0.627` | `+0.210` | `0.887` | `+0.678` | `-0.029` | `+0.076` | `+0.124` | `0.653` | Yes (pos) |
| `HDACi_SCFA` | `GSE200309__butyrate_1mM` | `butyrate` | `0.533` | `+0.087` | `0.553` | `+0.142` | `-0.001` | `-0.153` | `+0.021` | `0.653` | Yes (pos) |
| `HDACi_SCFA` | `GSE298547__Caco2_16h_butyrate` | `butyrate` | `0.547` | `+0.151` | `0.920` | `+0.667` | `+0.033` | `+0.118` | `+0.078` | `0.818` | Yes (pos) |
| `HDACi_SCFA` | `GSE298547__HCT116_24h_butyrate` | `butyrate` | `0.447` | `+0.017` | `0.773` | `+0.618` | `-0.131` | `-0.013` | `-0.226` | `0.633` | Yes (pos) |
| `HDACi_SCFA` | `GSE298547__HCT116_6h_butyrate` | `butyrate` | `0.413` | `-0.161` | `0.667` | `+0.480` | `-0.314` | `+0.125` | `-0.290` | `0.677` | Yes (pos) |
| `HDACi_SCFA` | `GSE298547__HCT116_HPLM_24h_butyrate` | `butyrate` | `0.713` | `+0.248` | `0.820` | `+0.507` | `-0.028` | `+0.042` | `+0.177` | `0.733` | Yes (pos) |
| `HDACi_SCFA` | `GSE200309__propionate_10mM` | `propionate` | `0.633` | `+0.207` | `0.707` | `+0.477` | `+0.006` | `-0.019` | `-0.036` | `0.515` | Yes (pos) |
| `HDACi_SCFA` | `GSE200309__propionate_1mM` | `propionate` | `0.413` | `-0.072` | `0.533` | `+0.091` | `+0.072` | `+0.039` | `-0.382` | `0.443` | Yes (pos) |
| `HDACi_SCFA` | `GSE298547__HCT116_6h_propionate` | `propionate` | `0.333` | `-0.361` | `0.727` | `+0.497` | `-0.298` | `+0.001` | `-0.229` | `0.678` | Yes (pos) |
| `Non_HDACi` | `GSE200309__acetate_10mM` | `acetate` | `0.500` | `+0.082` | `0.553` | `+0.172` | `+0.170` | `-0.050` | `-0.169` | `0.518` | Yes (pos) |
| `Non_HDACi` | `GSE200309__acetate_1mM` | `acetate` | `0.500` | `+0.062` | `0.473` | `-0.205` | `+0.155` | `+0.079` | `-0.309` | `0.520` | No |
| `Non_HDACi` | `GSE298547__HCT116_6h_acetate` | `acetate` | `0.127` | `-0.661` | `0.340` | `-0.205` | `-0.423` | `+0.163` | `-0.379` | `0.599` | Yes (neg-vs-neg) |
| `Non_HDACi` | `GSE228409__SW480_LPS_ila` | `ila` | `0.467` | `-0.095` | `0.387` | `-0.195` | `-0.418` | `-0.032` | `+0.043` | `0.659` | No |
| `Non_HDACi` | `GSE312490__enteroid_NEC_urolithin_a` | `urolithin_a` | `0.390` | `-0.134` | `0.460` | `-0.093` | `+0.194` | `+0.126` | `-0.119` | `0.693` | Yes (neg-vs-neg) |
| `Non_HDACi` | `GSE312490__enteroid_WT_urolithin_a` | `urolithin_a` | `0.480` | `-0.091` | `0.560` | `+0.050` | `+0.081` | `+0.292` | `-0.131` | `0.687` | Yes (pos) |

### Full-Precision Verification of `-0.205` Across Two Acetate Contrasts (Genuine Coincidence, Not Copy Bug)
| Contrast ID | split_0 Vor W-r | split_1 Vor W-r | split_2 Vor W-r | Exact Mean Vor W-r (6 dp) | Rounded (3 dp) |
|---|---:|---:|---:|---:|---:|
| `GSE200309__acetate_1mM` | `-0.411936` | `+0.006164` | `-0.208514` | `-0.204762` | `-0.205` |
| `GSE298547__HCT116_6h_acetate` | `-0.167762` | `-0.146168` | `-0.302229` | `-0.205386` | `-0.205` |

### Figure 2B Sentinel Gene Ground-Truth `stat` and Consensus Predicted Signs
| Contrast | Gene | GT DESeq2 stat | Vorinostat Sign | Butyrate Sign |
|---|---|---:|---:|---:|
| `GSE200309__butyrate_10mM` | `H1-0` | `+8.6` | `0` | `+0` |
| `GSE200309__butyrate_10mM` | `CDKN1A` | `-3.7` | `0` | `+0` |
| `GSE200309__butyrate_10mM` | `DHRS2` | `+20.6` | `0` | `+0` |
| `GSE200309__butyrate_10mM` | `MYC` | `-6.4` | `0` | `+0` |
| `GSE200309__butyrate_10mM` | `CCND1` | `-11.0` | `0` | `+0` |
| `GSE200309__butyrate_10mM` | `MKI67` | `+1.1` | `0` | `+0` |
| `GSE298547__Caco2_16h_butyrate` | `H1-0` | `+47.5` | `0` | `+0` |
| `GSE298547__Caco2_16h_butyrate` | `CDKN1A` | `+27.4` | `0` | `+0` |
| `GSE298547__Caco2_16h_butyrate` | `DHRS2` | `+68.9` | `0` | `+0` |
| `GSE298547__Caco2_16h_butyrate` | `MYC` | `-23.0` | `-1` | `0` |
| `GSE298547__Caco2_16h_butyrate` | `CCND1` | `-27.1` | `0` | `+0` |
| `GSE298547__Caco2_16h_butyrate` | `MKI67` | `-0.4` | `0` | `+0` |
| `GSE298547__HCT116_24h_butyrate` | `H1-0` | `+33.0` | `0` | `-1` |
| `GSE298547__HCT116_24h_butyrate` | `CDKN1A` | `+21.1` | `0` | `+0` |
| `GSE298547__HCT116_24h_butyrate` | `DHRS2` | `+71.6` | `0` | `+0` |
| `GSE298547__HCT116_24h_butyrate` | `MYC` | `+0.1` | `-1` | `0` |
| `GSE298547__HCT116_24h_butyrate` | `CCND1` | `-5.7` | `-1` | `0` |
| `GSE298547__HCT116_24h_butyrate` | `MKI67` | `-16.6` | `0` | `+0` |

## 4. Pillar 4a — Stratified 2x2 Lexical-vs-Structural Decomposition & 5 uM Dose-Matched Contrasts
> *Note:* `n_independent_contrasts = 2` for pooled/mode slices (`GSE200309`, `Caco-2`) and `1` for single-cohort slices; no pseudoreplicated `p`-values are computed. Cell `BB` reuses Gate 1 (`5–10 mM`) while `VV/VB/BV` use `5 uM`.
> **Share Definitions:** `SMILES Share (Main)` = $|\text{SMILES}| / (|\text{Name}| + |\text{SMILES}|)$; `SMILES Share (Incl. Int)` = $|\text{SMILES}| / (|\text{Name}| + |\text{SMILES}| + |\text{Interaction}|)$.

| Slice | Metric | n_cells | n_indep | VV | VB | BV | BB | Name Eff | SMILES Eff | Interaction | SMILES Share (Main) | SMILES Share (Incl. Int) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `pooled_6cells` | `sign_acc_top50` | 6 | 2 | `0.907` | `0.617` | `0.897` | `0.613` | `+0.007` | `+0.287` | `+0.007` | `97.7%` | `95.6%` |
| `pooled_6cells` | `weighted_spearman` | 6 | 2 | `+0.677` | `+0.214` | `+0.684` | `+0.193` | `+0.007` | `+0.477` | `-0.029` | `98.6%` | `93.1%` |
| `pooled_6cells` | `pathway_nes_spearman` | 6 | 2 | `+0.403` | `-0.021` | `+0.191` | `+0.041` | `+0.075` | `+0.287` | `+0.275` | `79.2%` | `45.1%` |
| `pooled_6cells` | `kendall_w` | 6 | 2 | `0.625` | `0.751` | `0.616` | `0.741` | `+0.010` | `-0.125` | `-0.001` | `92.9%` | `92.4%` |
| `GSE200309_only` | `sign_acc_top50` | 3 | 1 | `0.887` | `0.647` | `0.867` | `0.633` | `+0.017` | `+0.237` | `+0.007` | `93.4%` | `91.0%` |
| `GSE200309_only` | `weighted_spearman` | 3 | 1 | `+0.679` | `+0.265` | `+0.678` | `+0.196` | `+0.035` | `+0.449` | `-0.068` | `92.8%` | `81.4%` |
| `GSE200309_only` | `pathway_nes_spearman` | 3 | 1 | `+0.267` | `-0.052` | `+0.064` | `-0.011` | `+0.081` | `+0.197` | `+0.244` | `70.8%` | `37.7%` |
| `GSE200309_only` | `kendall_w` | 3 | 1 | `0.673` | `0.686` | `0.652` | `0.653` | `+0.027` | `-0.007` | `-0.013` | `21.6%` | `15.6%` |
| `Caco2_16h_only` | `sign_acc_top50` | 3 | 1 | `0.927` | `0.587` | `0.927` | `0.593` | `-0.003` | `+0.337` | `+0.007` | `99.0%` | `97.1%` |
| `Caco2_16h_only` | `weighted_spearman` | 3 | 1 | `+0.674` | `+0.164` | `+0.690` | `+0.190` | `-0.021` | `+0.505` | `+0.011` | `95.9%` | `94.1%` |
| `Caco2_16h_only` | `pathway_nes_spearman` | 3 | 1 | `+0.539` | `+0.009` | `+0.318` | `+0.092` | `+0.069` | `+0.378` | `+0.305` | `84.5%` | `50.2%` |
| `Caco2_16h_only` | `kendall_w` | 3 | 1 | `0.578` | `0.815` | `0.580` | `0.828` | `-0.007` | `-0.243` | `+0.012` | `97.0%` | `92.7%` |
| `mode_a_only` | `sign_acc_top50` | 2 | 2 | `0.900` | `0.590` | `0.890` | `0.670` | `-0.035` | `+0.265` | `+0.090` | `88.3%` | `67.9%` |
| `mode_a_only` | `weighted_spearman` | 2 | 2 | `+0.680` | `+0.188` | `+0.661` | `+0.215` | `-0.004` | `+0.469` | `+0.046` | `99.1%` | `90.4%` |
| `mode_a_only` | `pathway_nes_spearman` | 2 | 2 | `+0.441` | `-0.136` | `+0.304` | `+0.081` | `-0.040` | `+0.400` | `+0.353` | `90.9%` | `50.4%` |
| `mode_a_only` | `kendall_w` | 2 | 2 | `0.620` | `0.757` | `0.594` | `0.754` | `+0.015` | `-0.148` | `+0.022` | `91.0%` | `80.1%` |
| `mode_b_tahoe_only` | `sign_acc_top50` | 4 | 2 | `0.910` | `0.630` | `0.900` | `0.585` | `+0.028` | `+0.298` | `-0.035` | `91.5%` | `82.6%` |
| `mode_b_tahoe_only` | `weighted_spearman` | 4 | 2 | `+0.675` | `+0.227` | `+0.696` | `+0.182` | `+0.012` | `+0.481` | `-0.066` | `97.5%` | `86.1%` |
| `mode_b_tahoe_only` | `pathway_nes_spearman` | 4 | 2 | `+0.384` | `+0.036` | `+0.134` | `+0.021` | `+0.133` | `+0.231` | `+0.235` | `63.5%` | `38.6%` |
| `mode_b_tahoe_only` | `kendall_w` | 4 | 2 | `0.628` | `0.747` | `0.627` | `0.734` | `+0.007` | `-0.113` | `-0.012` | `94.1%` | `85.5%` |

### Strictly Dose-Matched `5 uM` Pairwise Contrasts (Unconfounded by Gate 1 `5–10 mM` `BB`)
| Slice | Metric | n_cells | n_indep | `VV - VB` (SMILES at 5 uM) | `VV - BV` (Name at 5 uM) | `Unk+Vor - Vor+Decoy` (5 uM) |
|---|---|---:|---:|---:|---:|---:|
| `pooled_6cells` | `sign_acc_top50` | 6 | 2 | `+0.290` | `+0.010` | `+0.333` |
| `pooled_6cells` | `weighted_spearman` | 6 | 2 | `+0.463` | `-0.007` | `+0.546` |
| `pooled_6cells` | `pathway_nes_spearman` | 6 | 2 | `+0.425` | `+0.213` | `-0.001` |
| `pooled_6cells` | `kendall_w` | 6 | 2 | `-0.125` | `+0.009` | `+0.017` |
| `GSE200309_only` | `sign_acc_top50` | 3 | 1 | `+0.240` | `+0.020` | `+0.313` |
| `GSE200309_only` | `weighted_spearman` | 3 | 1 | `+0.415` | `+0.001` | `+0.570` |
| `GSE200309_only` | `pathway_nes_spearman` | 3 | 1 | `+0.319` | `+0.203` | `+0.147` |
| `GSE200309_only` | `kendall_w` | 3 | 1 | `-0.014` | `+0.020` | `+0.051` |
| `Caco2_16h_only` | `sign_acc_top50` | 3 | 1 | `+0.340` | `+0.000` | `+0.353` |
| `Caco2_16h_only` | `weighted_spearman` | 3 | 1 | `+0.510` | `-0.016` | `+0.522` |
| `Caco2_16h_only` | `pathway_nes_spearman` | 3 | 1 | `+0.530` | `+0.222` | `-0.150` |
| `Caco2_16h_only` | `kendall_w` | 3 | 1 | `-0.237` | `-0.002` | `-0.016` |
| `mode_a_only` | `sign_acc_top50` | 2 | 2 | `+0.310` | `+0.010` | `+0.320` |
| `mode_a_only` | `weighted_spearman` | 2 | 2 | `+0.491` | `+0.019` | `+0.549` |
| `mode_a_only` | `pathway_nes_spearman` | 2 | 2 | `+0.577` | `+0.137` | `-0.008` |
| `mode_a_only` | `kendall_w` | 2 | 2 | `-0.137` | `+0.026` | `+0.050` |
| `mode_b_tahoe_only` | `sign_acc_top50` | 4 | 2 | `+0.280` | `+0.010` | `+0.340` |
| `mode_b_tahoe_only` | `weighted_spearman` | 4 | 2 | `+0.448` | `-0.021` | `+0.544` |
| `mode_b_tahoe_only` | `pathway_nes_spearman` | 4 | 2 | `+0.349` | `+0.250` | `+0.002` |
| `mode_b_tahoe_only` | `kendall_w` | 4 | 2 | `-0.119` | `+0.001` | `+0.001` |

### Complete Sub-Experiment 4a Arms & Single-Factor Tokenization Probes (`n = 6` Matched Cells)
| Control Arm | SignAcc@50 | W-Spearman | Pathway NES r | Kendall's W | Jaccard vs Vor | Jaccard vs But |
|---|---:|---:|---:|---:|---:|---:|
| `vorinostat_positive_control` | `0.907` | `+0.677` | `+0.403` | `0.625` | `1.000` | `0.040` |
| `diag_4a__swap_vor_name__but_smiles__5uM` | `0.617` | `+0.214` | `-0.021` | `0.751` | `0.046` | `0.582` |
| `diag_4a__swap_but_name__vor_smiles__5uM` | `0.897` | `+0.684` | `+0.191` | `0.616` | `0.522` | `0.040` |
| `target` | `0.613` | `+0.193` | `+0.041` | `0.741` | `0.040` | `1.000` |
| `diag_4a__swap_vor_name__rand_smiles__5uM` | `0.530` | `+0.079` | `+0.299` | `0.560` | `0.085` | `0.143` |
| `diag_4a__swap_unknown_name__vor_smiles__5uM` | `0.863` | `+0.625` | `+0.297` | `0.577` | `0.500` | `0.049` |
| `diag_4a__swap_vor_name__vor_smiles__5000uM` | `0.897` | `+0.690` | `+0.143` | `0.619` | `0.537` | `0.032` |
| `diag_4a__butyrate_form_sodium_salt__5000uM` | `0.577` | `+0.148` | `+0.149` | `0.707` | `0.063` | `0.491` |
| `diag_4a__butyrate_form_noncanonical__5000uM` | `0.563` | `+0.143` | `+0.176` | `0.495` | `0.061` | `0.038` |
| `random_smiles_control` | `0.480` | `+0.037` | `-0.058` | `0.574` | `0.050` | `0.196` |
- **Non-Canonical `O=C(O)CCC` vs Canonical Butyrate Consensus Jaccard by Cohort:** `GSE200309 = 0.016`, `Caco2_16h = 0.061`.

## 5. Pillar 3 — Uncalibrated Repeat Consensus & Complete Prior Collapse Index Audit
> **Important Cohort Divergence (`GSE200309` Inversion):** While `Caco-2 16h` failed carboxylic/decoy arms exhibit elevated Prior Collapse Index (`0.621–0.754`, ribosomal `DN = 0.458–0.509`) vs `Vorinostat` (`0.259`, ribosomal `0.015`), **`GSE200309` exhibits an inverted Source top-200 PCI (`Vorinostat = 0.455`, `But+Vor = 0.440` > `Butyrate = 0.181`, `Valproic acid = 0.186`)**, whereas cytoplasmic ribosomal `DN` fraction remains elevated specifically in failed aliphatic arms (`0.351–0.425` vs `0.000–0.002` in `Vorinostat`/`But+Vor`). Furthermore, `Caco-2` `Sodium Phenylbutyrate` shows low PCI (`0.178`) despite predictive failure (`W-Spearman = +0.056`).

| Cohort Group | Control Arm | Mean Prior Collapse Index (DN in Source Top-200) | Mean DN Ribosomal Fraction | Mean Kendall's W |
|---|---|---:|---:|---:|
| `Caco2_16h` | `random_smiles_control` | `0.754` | `0.458` | `0.540` |
| `Caco2_16h` | `diag_4a__butyrate_form_sodium_salt__5000uM` | `0.687` | `0.489` | `0.824` |
| `Caco2_16h` | `diag_4a__swap_vor_name__but_smiles__5uM` | `0.666` | `0.500` | `0.815` |
| `Caco2_16h` | `target` | `0.647` | `0.509` | `0.809` |
| `Caco2_16h` | `diag_4a__swap_vor_name__rand_smiles__5uM` | `0.645` | `0.449` | `0.617` |
| `Caco2_16h` | `diag_4b__valproic_acid__1000uM` | `0.621` | `0.479` | `0.753` |
| `Caco2_16h` | `diag_4b__valerate__5000uM` | `0.564` | `0.347` | `0.611` |
| `Caco2_16h` | `diag_4b__tacedinaline__5uM` | `0.364` | `0.189` | `0.504` |
| `Caco2_16h` | `diag_4b__trichostatin_a__1uM` | `0.361` | `0.125` | `0.707` |
| `Caco2_16h` | `diag_4b__panobinostat__1uM` | `0.348` | `0.014` | `0.692` |
| `Caco2_16h` | `diag_4a__swap_unknown_name__vor_smiles__5uM` | `0.331` | `0.028` | `0.601` |
| `Caco2_16h` | `diag_4a__butyrate_form_noncanonical__5000uM` | `0.285` | `0.091` | `0.494` |
| `Caco2_16h` | `vorinostat_positive_control` | `0.259` | `0.015` | `0.594` |
| `Caco2_16h` | `diag_4a__swap_vor_name__vor_smiles__5000uM` | `0.221` | `0.010` | `0.601` |
| `Caco2_16h` | `diag_4b__belinostat__1uM` | `0.213` | `0.009` | `0.706` |
| `Caco2_16h` | `cell_context_null` | `0.209` | `0.584` | `0.561` |
| `Caco2_16h` | `diag_4a__swap_but_name__vor_smiles__5uM` | `0.197` | `0.013` | `0.580` |
| `Caco2_16h` | `diag_4b__sodium_phenylbutyrate__1000uM` | `0.178` | `0.056` | `0.731` |
| `GSE200309` | `diag_4b__panobinostat__1uM` | `0.534` | `0.000` | `0.723` |
| `GSE200309` | `diag_4b__belinostat__1uM` | `0.479` | `0.000` | `0.669` |
| `GSE200309` | `vorinostat_positive_control` | `0.455` | `0.002` | `0.643` |
| `GSE200309` | `diag_4a__swap_vor_name__vor_smiles__5000uM` | `0.454` | `0.000` | `0.637` |
| `GSE200309` | `diag_4a__swap_unknown_name__vor_smiles__5uM` | `0.444` | `0.003` | `0.554` |
| `GSE200309` | `diag_4a__swap_but_name__vor_smiles__5uM` | `0.440` | `0.000` | `0.652` |
| `GSE200309` | `diag_4b__valerate__5000uM` | `0.341` | `0.063` | `0.469` |
| `GSE200309` | `diag_4b__trichostatin_a__1uM` | `0.328` | `0.003` | `0.564` |
| `GSE200309` | `diag_4a__swap_vor_name__rand_smiles__5uM` | `0.325` | `0.037` | `0.503` |
| `GSE200309` | `diag_4a__butyrate_form_sodium_salt__5000uM` | `0.278` | `0.398` | `0.590` |
| `GSE200309` | `diag_4a__butyrate_form_noncanonical__5000uM` | `0.268` | `0.023` | `0.495` |
| `GSE200309` | `diag_4b__tacedinaline__5uM` | `0.255` | `0.041` | `0.596` |
| `GSE200309` | `random_smiles_control` | `0.222` | `0.004` | `0.461` |
| `GSE200309` | `diag_4a__swap_vor_name__but_smiles__5uM` | `0.219` | `0.422` | `0.686` |
| `GSE200309` | `diag_4b__valproic_acid__1000uM` | `0.186` | `0.425` | `0.652` |
| `GSE200309` | `target` | `0.181` | `0.351` | `0.631` |
| `GSE200309` | `diag_4b__sodium_phenylbutyrate__1000uM` | `0.152` | `0.006` | `0.586` |
| `GSE200309` | `cell_context_null` | `0.140` | `0.425` | `0.398` |

### Caco-2 Butyrate `Kendall's W` & Single-Split PCI Reconciliation
- **Caco-2 Butyrate `Kendall's W` Definitions:** Mode B Tahoe 3 splits (`per_contrast_metrics.csv`, Fig 3B) = `0.818`; all 4 calibration modes × 3 splits (`n=12` Gate 1 runs, PCI table `target`) = `0.809`; `2×2` anchor cell `BB` (`n=3` cells: Mode A `split_0` + Mode B Tahoe `split_0/1`) = `0.828`.
- **Caco-2 Single-Split `Mode B Tahoe` PCI (`split_0/1` across failed arms `Valproic acid`, `Butyrate`, `Vor+But`, `Random Decoy`):** `0.612–0.738` (`61%–74%`; `split_2` `Random Decoy` reaches `0.804`).

## 6. Pillar 4b — Micromolar HTS Potency Ceiling & 2D Structural Similarity Audit (Table A / Table 2)
- **Unique Molecules / Arms:** `11` unique chemical structures (`Butyric acid` and `Sodium butyrate` share parent butyrate) across `13` diagnostic arms (`11` evaluated on `GSE200309+Caco2` butyrate proxy + `2` `Entinostat` `1 & 5 uM` self-drug reference arms on `HCT116_24h`).
- **ECFP4 Tanimoto (to `Vorinostat`) vs `W-Spearman` across `n=9` active ladder arms (`GSE200309+Caco2`):** `Spearman rho = -0.200` (`p = 0.606`)

| Compound | Context | Prompt (uM) | Corpora | Max Train (uM) | Tanimoto vs Vor | W-Spearman | SignAcc@50 | Biochem HDAC1 IC50 (uM) | Cellular Eff. Range (uM) | Biochem <=10 uM | Cell <=10 uM | Verified Biochem Provenance |
|---|---|---|---|---:|---:|---:|---:|---|---|---|---|---|
| Panobinostat | `GSE200309+Caco2` | `1` | `tahoe,l1000,sciplex3` | 10 | `0.190` | `+0.730` | `0.897` | `0.002-0.005` | `0.005-0.1` | `True` | `True` | PMID: 17868033 (Khan et al., Biochem J 2008, DOI: 10.1042/BJ20070779); PMID: 20139990 (Bradner et al., Nat Chem Biol 2010, DOI: 10.1038/nchembio.313) |
| Belinostat | `GSE200309+Caco2` | `1` | `tahoe,l1000,sciplex3` | 10 | `0.275` | `+0.725` | `0.913` | `0.015-0.041` | `0.1-1.0` | `True` | `True` | PMID: 17868033 (Khan et al., Biochem J 2008, DOI: 10.1042/BJ20070779) |
| Vorinostat | `GSE200309+Caco2` | `5` | `l1000` | 10 | `1.000` | `+0.677` | `0.907` | `0.01-0.089` | `0.5-5.0` | `True` | `True` | PMID: 17868033 (Khan et al., Biochem J 2008); PMID: 20139990 (Bradner et al., Nat Chem Biol 2010); PMID: 23897821 (Lauffer et al., J Biol Chem 2013) |
| Trichostatin A | `GSE200309+Caco2` | `1` | `l1000,sciplex3` | 10 | `0.161` | `+0.638` | `0.863` | `0.002-0.02` | `0.05-1.0` | `True` | `True` | PMID: 20139990 (Bradner et al., Nat Chem Biol 2010); PMID: 23897821 (Lauffer et al., J Biol Chem 2013) |
| Entinostat | `HCT116_24h` | `5` | `l1000,sciplex3` | 10 | `0.188` | `+0.570` | `0.820` | `0.2-0.51` | `0.5-5.0` | `True` | `True` | PMID: 17868033 (Khan et al., Biochem J 2008); PMID: 20139990 (Bradner et al., Nat Chem Biol 2010); PMID: 23897821 (Lauffer et al., J Biol Chem 2013) |
| Entinostat | `HCT116_24h` | `1` | `l1000,sciplex3` | 10 | `0.188` | `+0.518` | `0.787` | `0.2-0.51` | `0.5-5.0` | `True` | `True` | PMID: 17868033 (Khan et al., Biochem J 2008); PMID: 20139990 (Bradner et al., Nat Chem Biol 2010); PMID: 23897821 (Lauffer et al., J Biol Chem 2013) |
| Butyric acid | `GSE200309+Caco2` | `5000/10000` | `none` | N/A | `0.176` | `+0.193` | `0.613` | `90-800` | `500-5000` | `False` | `False` | PMID: 18061431 (Waldecker et al., J Nutr Biochem 2008, DOI: 10.1016/j.jnutbio.2007.08.002; HT-29 nuclear extract IC50=90 uM); PMID: 18059533 (Sekhavat et al., Biochem Cell Biol 2007) |
| Valproic acid | `GSE200309+Caco2` | `1000` | `l1000,sciplex3` | 10 | `0.132` | `+0.177` | `0.593` | `400-700` | `500-2000` | `False` | `False` | PMID: 11473107 (Phiel et al., J Biol Chem 2001, DOI: 10.1074/jbc.M101287200); PMID: 14871841 (Gurvich et al., Cancer Res 2004, DOI: 10.1158/0008-5472.CAN-03-0799) |
| Sodium butyrate | `GSE200309+Caco2` | `5000` | `none` | N/A | `0.139` | `+0.148` | `0.577` | `90-800` | `500-5000` | `False` | `False` | PMID: 18061431 (Waldecker et al., J Nutr Biochem 2008, DOI: 10.1016/j.jnutbio.2007.08.002); PMID: 18059533 (Sekhavat et al., Biochem Cell Biol 2007) |
| Sodium Phenylbutyrate | `GSE200309+Caco2` | `1000` | `l1000,sciplex3` | 10 | `0.333` | `+0.056` | `0.557` | `1210-1920` | `1000-5000` | `False` | `False` | PMID: 26260271 (Kusaczuk et al., Tumour Biol 2016 [Epub 2015], PMC4841856, DOI: 10.1007/s13277-015-3781-8; HDAC-Glo I/II cell-extract IC50) |
| Random Decoy | `GSE200309+Caco2` | `50` | `none` | N/A | `0.095` | `+0.037` | `0.480` | `N/A (inactive decoy)` | `N/A` | `N/A` | `N/A` | N/A (structure-shuffled negative control) |
| Valeric acid | `GSE200309+Caco2` | `5000` | `none` | N/A | `0.200` | `+0.017` | `0.500` | `1000-4000 (mM lysate regime)` | `1000-5000` | `False` | `False` | PMID: 18061431 (Waldecker et al., J Nutr Biochem 2008); PMID: 30052654 (Yuille et al., PLoS One 2018, PMC6063406, DOI: 10.1371/journal.pone.0201073) |
| Tacedinaline | `GSE200309+Caco2` | `5` | `l1000,sciplex3` | 10 | `0.255` | `-0.011` | `0.487` | `0.41-1.54` | `5-25` | `True` | `False` | PMID: 20139990 (Bradner et al., Nat Chem Biol 2010); PMID: 23897821 (Lauffer et al., J Biol Chem 2013, DOI: 10.1074/jbc.M113.490706) |

## 7. Pillar 4c — Entinostat Wet-Lab Concentration Audit (`1 uM` vs `5 uM`, HCT116 24h)
| Mode | SA@50 (1 uM) | SA@50 (5 uM) | W-r (1 uM) | W-r (5 uM) | Pathway NES r (1 uM) | Pathway NES r (5 uM) | Kendall's W (1 uM) | Kendall's W (5 uM) | Jaccard (1 vs 5 uM) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `mode_a_zero_shift` | `0.767` | `0.807` | `+0.478` | `+0.517` | `-0.107` | `+0.290` | `0.496` | `0.546` | `0.195` |
| `mode_b_tahoe` | `0.787` | `0.820` | `+0.518` | `+0.570` | `-0.105` | `+0.386` | `0.482` | `0.613` | `0.245` |

## 8. Primary Human Colon Organoid (`GSE123553`) Temporal & RNA-seq Grounding
- **Top-200 DEG Sign Agreement (`n=16` 24h organoid × 24h iPSC/HCT116 RNA-seq butyrate pairs):** **`54.5% - 94.5%`**
- **Explicit Population Definitions (`16` vs. `64` vs. `80` vs. `240` Reconciliation):**
  - **`n = 16` (Results main-text 24h subset):** `4` organoid `24h` contrasts (`EpOCs` & `d-EpOCs`, `0.5 mM` & `5 mM`) × `4` Gate 1 `24h` iPSC/HCT116 butyrate contrasts (`GSE200309` `1 mM/10 mM`, `HCT116` `24h` `DMEM/HPLM`) -> Top-200 SignAcc **`54.5%–94.5%`** (`5 mM` subset on `HCT116` + `d-EpOCs 10 mM`: **`80.0%–94.5%`**; `Caco-2 16h` was excluded by substring `6h` filter and `T84` excluded by `T84` filter).
  - **`n = 20` (adding `Caco-2 16h`):** `4` organoid `24h` × `5` Gate 1 `16h–24h` non-T84 butyrate contrasts -> Top-200 SignAcc **`54.5%–94.5%`**.
  - **`n = 24` (all `16h–24h` epithelial butyrate incl. `Caco-2 16h` & `T84 24h`):** `4` organoid `24h` × `6` Gate 1 `16h–24h` butyrate contrasts -> Top-200 SignAcc **`54.5%–94.5%`**.
  - **`n = 64` (5 mM organoid × butyrate pairs):** `8` organoid `5 mM` contrasts (`2` states × `4` timepoints `1h/3h/6h/24h`) × `8` Gate 1 butyrate-containing RNA-seq contrasts (`7` standalone + `1` `T84_butyrate_plus_bile_acids`), OR `8` organoid `5 mM` contrasts × `8` standalone HDACi contrasts (`7` butyrate + `1` Entinostat).
  - **`n = 80` (`docs/GSE123553_ORGANOID_AUDIT.md` Section 5 displayed table):** `10` organoid contrasts (`5 mM` all 4 timepoints + `0.5 mM 24h` in both states) × `8` standalone HDACi RNA-seq contrasts (`7` butyrate + `1` Entinostat).
  - **`n = 240` (complete `gse123553_rnaseq_concordance.csv` matrix):** `16` organoid contrasts (`2` states × `2` doses × `4` timepoints) × `15` Gate 1 RNA-seq contrasts.

| Contrast A | Contrast B | Spearman r | Top-200 SignAcc |
|---|---|---:|---:|
| `GSE123553__EpOCs_5mM_1h` | `GSE123553__EpOCs_5mM_24h` | `+0.003` | `0.390` |
| `GSE123553__EpOCs_5mM_3h` | `GSE123553__EpOCs_5mM_24h` | `+0.475` | `0.875` |
| `GSE123553__EpOCs_5mM_6h` | `GSE123553__EpOCs_5mM_24h` | `+0.616` | `0.940` |
| `GSE123553__d-EpOCs_5mM_1h` | `GSE123553__d-EpOCs_5mM_24h` | `+0.202` | `0.695` |
| `GSE123553__d-EpOCs_5mM_3h` | `GSE123553__d-EpOCs_5mM_24h` | `+0.477` | `0.895` |
| `GSE123553__d-EpOCs_5mM_6h` | `GSE123553__d-EpOCs_5mM_24h` | `+0.652` | `0.975` |
| `GSE123553__EpOCs_5mM_6h` | `GSE123553__d-EpOCs_5mM_6h` | `+0.722` | `1.000` |
| `GSE123553__EpOCs_5mM_24h` | `GSE123553__d-EpOCs_5mM_24h` | `+0.679` | `0.990` |

### Primary Colon Organoid (`GSE123553`, `5 mM`) Sentinel Gene Moderated-$t$ Trajectories
| Contrast | Gene | Moderated t | log2FC | padj |
|---|---|---:|---:|---:|
| `GSE123553__EpOCs_5mM_1h` | `CCND1` | `-1.04` | `-0.070` | `7.14e-01` |
| `GSE123553__EpOCs_5mM_1h` | `CDKN1A` | `-1.39` | `-0.095` | `6.07e-01` |
| `GSE123553__EpOCs_5mM_1h` | `DHRS2` | `-1.76` | `-0.139` | `5.08e-01` |
| `GSE123553__EpOCs_5mM_1h` | `H1-0` | `+0.91` | `+0.084` | `7.56e-01` |
| `GSE123553__EpOCs_5mM_1h` | `MYC` | `-3.81` | `-0.364` | `1.75e-01` |
| `GSE123553__EpOCs_5mM_1h` | `SLC16A1` | `-0.79` | `-0.078` | `7.89e-01` |
| `GSE123553__EpOCs_5mM_24h` | `CCND1` | `-12.41` | `-1.004` | `3.09e-05` |
| `GSE123553__EpOCs_5mM_24h` | `CDKN1A` | `+7.85` | `+0.664` | `3.46e-04` |
| `GSE123553__EpOCs_5mM_24h` | `DHRS2` | `+5.54` | `+0.469` | `2.30e-03` |
| `GSE123553__EpOCs_5mM_24h` | `H1-0` | `+2.81` | `+0.274` | `5.33e-02` |
| `GSE123553__EpOCs_5mM_24h` | `MYC` | `-7.64` | `-0.618` | `4.02e-04` |
| `GSE123553__EpOCs_5mM_24h` | `SLC16A1` | `-10.45` | `-0.823` | `7.58e-05` |
| `GSE123553__EpOCs_5mM_3h` | `CCND1` | `-4.77` | `-0.415` | `1.51e-02` |
| `GSE123553__EpOCs_5mM_3h` | `CDKN1A` | `+2.43` | `+0.167` | `1.51e-01` |
| `GSE123553__EpOCs_5mM_3h` | `DHRS2` | `-0.92` | `-0.094` | `6.21e-01` |
| `GSE123553__EpOCs_5mM_3h` | `H1-0` | `+8.49` | `+0.731` | `1.35e-03` |
| `GSE123553__EpOCs_5mM_3h` | `MYC` | `-24.08` | `-2.304` | `8.87e-05` |
| `GSE123553__EpOCs_5mM_3h` | `SLC16A1` | `-0.99` | `-0.076` | `5.92e-01` |
| `GSE123553__EpOCs_5mM_6h` | `CCND1` | `-11.51` | `-0.819` | `6.23e-05` |
| `GSE123553__EpOCs_5mM_6h` | `CDKN1A` | `+10.28` | `+0.622` | `1.09e-04` |
| `GSE123553__EpOCs_5mM_6h` | `DHRS2` | `-0.59` | `-0.041` | `6.96e-01` |
| `GSE123553__EpOCs_5mM_6h` | `H1-0` | `+20.40` | `+1.668` | `6.75e-06` |
| `GSE123553__EpOCs_5mM_6h` | `MYC` | `-31.58` | `-2.224` | `2.57e-06` |
| `GSE123553__EpOCs_5mM_6h` | `SLC16A1` | `-1.90` | `-0.136` | `1.83e-01` |
| `GSE123553__d-EpOCs_5mM_1h` | `CCND1` | `-0.76` | `-0.049` | `8.35e-01` |
| `GSE123553__d-EpOCs_5mM_1h` | `CDKN1A` | `+3.26` | `+0.208` | `2.51e-01` |
| `GSE123553__d-EpOCs_5mM_1h` | `DHRS2` | `-0.56` | `-0.052` | `8.87e-01` |
| `GSE123553__d-EpOCs_5mM_1h` | `H1-0` | `+3.56` | `+0.248` | `2.10e-01` |
| `GSE123553__d-EpOCs_5mM_1h` | `MYC` | `-11.00` | `-0.876` | `4.35e-03` |
| `GSE123553__d-EpOCs_5mM_1h` | `SLC16A1` | `-1.03` | `-0.069` | `7.54e-01` |
| `GSE123553__d-EpOCs_5mM_24h` | `CCND1` | `-11.14` | `-1.086` | `9.01e-05` |
| `GSE123553__d-EpOCs_5mM_24h` | `CDKN1A` | `+11.21` | `+0.907` | `8.68e-05` |
| `GSE123553__d-EpOCs_5mM_24h` | `DHRS2` | `+13.24` | `+1.928` | `4.08e-05` |
| `GSE123553__d-EpOCs_5mM_24h` | `H1-0` | `+5.28` | `+0.679` | `3.68e-03` |
| `GSE123553__d-EpOCs_5mM_24h` | `MYC` | `-7.59` | `-1.147` | `5.86e-04` |
| `GSE123553__d-EpOCs_5mM_24h` | `SLC16A1` | `-14.11` | `-1.169` | `3.15e-05` |
| `GSE123553__d-EpOCs_5mM_3h` | `CCND1` | `-6.18` | `-0.448` | `2.11e-03` |
| `GSE123553__d-EpOCs_5mM_3h` | `CDKN1A` | `+7.49` | `+0.594` | `7.68e-04` |
| `GSE123553__d-EpOCs_5mM_3h` | `DHRS2` | `+1.25` | `+0.121` | `4.33e-01` |
| `GSE123553__d-EpOCs_5mM_3h` | `H1-0` | `+10.33` | `+1.278` | `1.45e-04` |
| `GSE123553__d-EpOCs_5mM_3h` | `MYC` | `-28.25` | `-2.497` | `4.44e-06` |
| `GSE123553__d-EpOCs_5mM_3h` | `SLC16A1` | `-0.70` | `-0.067` | `6.80e-01` |
| `GSE123553__d-EpOCs_5mM_6h` | `CCND1` | `-16.93` | `-1.263` | `9.80e-06` |
| `GSE123553__d-EpOCs_5mM_6h` | `CDKN1A` | `+13.49` | `+1.083` | `2.66e-05` |
| `GSE123553__d-EpOCs_5mM_6h` | `DHRS2` | `+1.24` | `+0.238` | `4.00e-01` |
| `GSE123553__d-EpOCs_5mM_6h` | `H1-0` | `+33.45` | `+2.555` | `1.79e-06` |
| `GSE123553__d-EpOCs_5mM_6h` | `MYC` | `-24.45` | `-2.522` | `3.44e-06` |
| `GSE123553__d-EpOCs_5mM_6h` | `SLC16A1` | `-0.03` | `-0.003` | `9.86e-01` |

---

## 6. Sub-Experiment 4d — Non-HDACi Anticancer Negative Controls (`split_0`, `mode_b_tahoe`, 50 A100 Inferences)

- **Design & 4/4 Training-Corpus Verification:** Two potent non-HDACi oncology drugs verified by `exact_smiles` and `exact_inchikey` across all 4 CellGemma training corpora (`emeraldbay`, `l1000`, `sciplex`, `tahoe`):
  - `diag_4d__trametinib__1uM`: `Trametinib` (`1 uM`, MEK1/2 inhibitor, `LIRYPHYGHXZJBZ-UHFFFAOYSA-N`)
  - `diag_4d__5fu__5uM`: `5-Fluorouracil` (`5 uM`, TYMS antimetabolite, concentration-matched to Vorinostat, `GHASVSINZRGABV-UHFFFAOYSA-N`)
- **Deduplicated `control_group_key` Slots (`5` slots × `2` drugs × `R=5` = `50` inferences; parse failures = `0`; mean parse success = `1.000000`; Colab A100 CU `95.18 -> 94.44`, consumed `0.74 CU`):**
  `GSE200309__control_water`, `GSE298547__HCT116_6h_vehicle`, `GSE298547__Caco2_DMEM_16hr_Vehicle`, `GSE198478__Control`, `GSE298547__HCT116_HPLM_24h_DMSO` — covering **9/10** butyrate/propionate contrasts across all 3 epithelial cohorts (`GSE298547__HCT116_24h_butyrate` omitted solely to stay within the 500-prompt PIVOT-B cap), **3/6** non-HDACi Tier 3 contrasts (all 3 acetate contrasts), 2 T84 bile-acid combinatorial contrasts, and 1 Tier 1 Entinostat contrast (`15` contrasts total).
- **Source Table:** `manuscript/source_data/table_negctrl_4d.csv` (mirrored at `data/gate1_processed/eval_tables/manuscript/table_negctrl_4d.csv`).

### 6-1. Strict Side-by-Side Group Summary on Identical `split_0` (`mode_b_tahoe`)

#### Covered HDACi SCFA Contrasts (`n = 9`: 6 butyrate + 3 propionate)
| Arm | n | Positive `W-r > 0` | Beats Target (`W-r`) | Mean W-Spearman | Mean SignAcc@50 | Mean Prec@50 | Mean Kendall's W | Mean Jaccard vs Vor |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `Vorinostat (5 uM)` | 9 | `7/9` | `9/9` | `+0.377` | `0.687` | `0.373` | `0.588` | `1.000` |
| `Trametinib (1 uM)` | 9 | `7/9` | `7/9` | `+0.139` | `0.540` | `0.300` | `0.665` | `0.064` |
| `5-Fluorouracil (5 uM)` | 9 | `7/9` | `7/9` | `+0.224` | `0.640` | `0.253` | `0.495` | `0.065` |
| `Target` | 9 | `4/9` | `0/9` | `-0.057` | `0.478` | `0.218` | `0.635` | `0.046` |
| `Random Decoy` | 9 | `6/9` | `5/9` | `-0.007` | `0.471` | `0.280` | `0.432` | `0.090` |

- **Head-to-head on `split_0` (`n = 9`):** `Vorinostat > Trametinib` in **`7/9`** contrasts (`ΔW-r = +0.238`, `ΔSignAcc@50 = +0.147`); `Vorinostat > 5-Fluorouracil` in **`6/9`** contrasts (`ΔW-r = +0.153`, `ΔSignAcc@50 = +0.047`), including **6/6** high-dose / strong-signal epithelial contrasts (`GSE200309 10 mM butyrate`, `Caco-2 16 h`, `T84 5 mM`, `HCT116 6 h butyrate`, `HCT116 6 h propionate`, `HCT116 HPLM 24 h butyrate`).

#### Covered Non-HDACi Tier 3 Contrasts (`n = 3`: all 3 acetate contrasts)
| Arm | n | Positive `W-r > 0` | Beats Target (`W-r`) | Mean W-Spearman | Mean SignAcc@50 | Mean Prec@50 | Mean Kendall's W | Mean Jaccard vs Vor |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `Vorinostat (5 uM)` | 3 | `0/3` | `1/3` | `-0.208` | `0.400` | `0.087` | `0.646` | `1.000` |
| `Trametinib (1 uM)` | 3 | `0/3` | `1/3` | `-0.116` | `0.393` | `0.087` | `0.643` | `0.070` |
| `5-Fluorouracil (5 uM)` | 3 | `3/3` | `3/3` | `+0.340` | `0.693` | `0.140` | `0.488` | `0.063` |
| `Target` | 3 | `0/3` | `0/3` | `-0.259` | `0.333` | `0.167` | `0.538` | `0.038` |
| `Random Decoy` | 3 | `2/3` | `3/3` | `-0.031` | `0.447` | `0.160` | `0.395` | `0.088` |

#### Shared-Control Tier 1 Entinostat Reference (`n = 1`: `GSE298547__HCT116_HPLM_24h_entinostat`, `split_0`)
- `Target (Entinostat 5 uM)`: `W-r = +0.671`, `SignAcc@50 = 0.860`; `Vorinostat (5 uM)`: `+0.422`, `0.880`; `Trametinib (1 uM)`: `+0.414`, `0.660`; `5-Fluorouracil (5 uM)`: `+0.318`, `0.700`; `Random Decoy`: `-0.158`, `0.460`.

### 6-2. Per-Contrast `split_0` Side-by-Side Matrix (`W-Spearman` / `SignAcc@50`)
| Group | Contrast (`split_0`, `mode_b_tahoe`) | Vorinostat (5 uM) | Trametinib (1 uM) | 5-FU (5 uM) | Target | Random Decoy |
|---|---|---:|---:|---:|---:|---:|
| `hdaci_scfa` | `GSE200309__butyrate_10mM` | `+0.672` / `0.860` | `+0.077` / `0.560` | `+0.258` / `0.740` | `+0.098` / `0.560` | `+0.018` / `0.540` |
| `hdaci_scfa` | `GSE298547__Caco2_16h_butyrate` | `+0.665` / `0.920` | `+0.160` / `0.580` | `-0.048` / `0.400` | `+0.184` / `0.600` | `+0.044` / `0.420` |
| `hdaci_scfa` | `GSE298547__HCT116_HPLM_24h_butyrate` | `+0.482` / `0.840` | `+0.360` / `0.660` | `+0.240` / `0.620` | `+0.224` / `0.760` | `-0.105` / `0.460` |
| `hdaci_scfa` | `GSE298547__HCT116_6h_butyrate` | `+0.462` / `0.580` | `+0.273` / `0.540` | `+0.189` / `0.520` | `-0.209` / `0.420` | `-0.307` / `0.280` |
| `hdaci_scfa` | `GSE298547__HCT116_6h_propionate` | `+0.450` / `0.660` | `+0.310` / `0.620` | `+0.190` / `0.540` | `-0.284` / `0.360` | `-0.279` / `0.300` |
| `hdaci_scfa` | `GSE198478__T84_butyrate_5mM` | `+0.395` / `0.640` | `-0.041` / `0.420` | `-0.086` / `0.560` | `-0.081` / `0.400` | `+0.145` / `0.540` |
| `hdaci_scfa` | `GSE200309__propionate_10mM` | `+0.386` / `0.660` | `+0.137` / `0.560` | `+0.434` / `0.840` | `+0.069` / `0.540` | `+0.121` / `0.580` |
| `hdaci_scfa` | `GSE200309__butyrate_1mM` | `-0.007` / `0.520` | `+0.069` / `0.520` | `+0.275` / `0.720` | `-0.141` / `0.400` | `+0.144` / `0.600` |
| `hdaci_scfa` | `GSE200309__propionate_1mM` | `-0.111` / `0.500` | `-0.095` / `0.400` | `+0.561` / `0.820` | `-0.373` / `0.260` | `+0.156` / `0.520` |
| `non_hdaci_tier3` | `GSE200309__acetate_10mM` | `-0.045` / `0.460` | `-0.094` / `0.380` | `+0.523` / `0.820` | `-0.036` / `0.360` | `+0.267` / `0.660` |
| `non_hdaci_tier3` | `GSE200309__acetate_1mM` | `-0.412` / `0.420` | `-0.164` / `0.420` | `+0.493` / `0.720` | `-0.026` / `0.520` | `+0.094` / `0.520` |
| `non_hdaci_tier3` | `GSE298547__HCT116_6h_acetate` | `-0.168` / `0.320` | `-0.090` / `0.380` | `+0.004` / `0.540` | `-0.715` / `0.120` | `-0.454` / `0.160` |
