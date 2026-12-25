# Gate 1 Quantitative Evaluation Summary (Factual Metrics Only)

> **Scope Notice:** This document reports objective quantitative metrics and statistical tests only. Final Gate 1 Go / Pivot / Switch judgment is reserved for an independent clean-session **Gemini 4 Carbon (High)** Critic audit.
> **Metric Audit Fixes Applied (PIVOT-B Step B1):** (1) `DE AUPRC` now uses exact analytical tie-averaged AP, eliminating the `mergesort` `padj`-order tie leakage detected by the Gate 1 Critic audit; (2) Full-genome zero-padded `DE AUROC` (algebraically capped near `~0.51` under `max_new_tokens=512`) is deprecated in primary tables and replaced by Top-50 `Precision@50`, `Recall@50`, `Fisher Enrichment OR@50`, and `Expressed-Vocab AUROC`.

## 1. Inference Telemetry & Parse Integrity
- **Inference records evaluated:** `2060`
- **Parse-failed records:** `0`
- **Mean `+GENE`/`-GENE` parse success rate:** `0.999992`
- **Generated tokens (`min / median / max`):** `47 / 512 / 512`
- **Output tables directory:** `data/gate1_processed/eval_tables`

## 2. Calibration Mode Overview (Mode A vs Mode B)
| Mode | Contrasts | All SignAcc@50 | All W-Spearman | All Prec@50 | All Fisher OR@50 | All Vocab AUROC | All Tie-Avg AUPRC | Pathway NES r | R=5 Jaccard | Kendall's W | Tier 3 n | Tier 3 SignAcc@50 | Tier 3 W-Spearman |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `mode_a_zero_shift` | 21 | 0.500 | 0.012 | 0.206 | 1.36 | 0.497 | 0.223 | 0.041 | 0.339 | 0.619 | 16 | 0.470 | -0.033 |
| `mode_b_l1000` | 21 | 0.495 | 0.001 | 0.205 | 1.33 | 0.497 | 0.223 | 0.040 | 0.286 | 0.560 | 16 | 0.468 | -0.039 |
| `mode_b_sciplex` | 21 | 0.502 | 0.016 | 0.211 | 1.33 | 0.496 | 0.223 | 0.002 | 0.329 | 0.608 | 16 | 0.472 | -0.024 |
| `mode_b_tahoe` | 21 | 0.504 | 0.010 | 0.204 | 1.29 | 0.497 | 0.223 | 0.038 | 0.332 | 0.611 | 16 | 0.470 | -0.040 |

## 3. 3-Tier Leakage-Aware Stratification (Lin et al. 2026)
| Mode | Tier Group | n | SignAcc@20 | SignAcc@50 | SignAcc@100 | W-Spearman | Prec@50 | Rec@50 | Fisher OR@50 | Vocab AUROC | Tie-Avg AUPRC | Pathway NES r | Jaccard | Kendall's W |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `mode_a_zero_shift` | `tier1_exact_in_dist` | 1 | 0.817 | 0.807 | 0.820 | 0.517 | 0.440 | 0.004 | 1.26 | 0.534 | 0.396 | 0.290 | 0.255 | 0.546 |
| `mode_a_zero_shift` | `tier2_stereoisomer_neighbor` | 0 | NA | NA | NA | NA | NA | NA | NA | NA | NA | NA | NA | NA |
| `mode_a_zero_shift` | `tier3_strict_zero_shot` | 16 | 0.498 | 0.470 | 0.458 | -0.033 | 0.212 | 0.004 | 1.40 | 0.499 | 0.236 | 0.013 | 0.359 | 0.640 |
| `mode_a_zero_shift` | `combinatorial` | 4 | 0.573 | 0.544 | 0.554 | 0.065 | 0.122 | 0.004 | 1.24 | 0.483 | 0.128 | 0.091 | 0.281 | 0.550 |
| `mode_b_l1000` | `tier1_exact_in_dist` | 1 | 0.750 | 0.760 | 0.773 | 0.486 | 0.333 | 0.003 | 0.79 | 0.501 | 0.390 | 0.079 | 0.256 | 0.541 |
| `mode_b_l1000` | `tier2_stereoisomer_neighbor` | 0 | NA | NA | NA | NA | NA | NA | NA | NA | NA | NA | NA | NA |
| `mode_b_l1000` | `tier3_strict_zero_shot` | 16 | 0.494 | 0.468 | 0.449 | -0.039 | 0.217 | 0.004 | 1.37 | 0.500 | 0.237 | 0.044 | 0.294 | 0.568 |
| `mode_b_l1000` | `combinatorial` | 4 | 0.567 | 0.536 | 0.539 | 0.038 | 0.126 | 0.004 | 1.33 | 0.483 | 0.128 | 0.013 | 0.260 | 0.534 |
| `mode_b_sciplex` | `tier1_exact_in_dist` | 1 | 0.800 | 0.773 | 0.793 | 0.521 | 0.407 | 0.003 | 1.08 | 0.527 | 0.395 | -0.009 | 0.287 | 0.577 |
| `mode_b_sciplex` | `tier2_stereoisomer_neighbor` | 0 | NA | NA | NA | NA | NA | NA | NA | NA | NA | NA | NA | NA |
| `mode_b_sciplex` | `tier3_strict_zero_shot` | 16 | 0.509 | 0.472 | 0.467 | -0.024 | 0.216 | 0.004 | 1.28 | 0.496 | 0.236 | 0.004 | 0.354 | 0.632 |
| `mode_b_sciplex` | `combinatorial` | 4 | 0.542 | 0.554 | 0.541 | 0.053 | 0.142 | 0.004 | 1.60 | 0.490 | 0.129 | -0.004 | 0.243 | 0.519 |
| `mode_b_tahoe` | `tier1_exact_in_dist` | 1 | 0.767 | 0.820 | 0.817 | 0.570 | 0.427 | 0.004 | 1.19 | 0.538 | 0.397 | 0.386 | 0.315 | 0.613 |
| `mode_b_tahoe` | `tier2_stereoisomer_neighbor` | 0 | NA | NA | NA | NA | NA | NA | NA | NA | NA | NA | NA | NA |
| `mode_b_tahoe` | `tier3_strict_zero_shot` | 16 | 0.501 | 0.470 | 0.462 | -0.040 | 0.208 | 0.004 | 1.26 | 0.497 | 0.236 | 0.031 | 0.353 | 0.632 |
| `mode_b_tahoe` | `combinatorial` | 4 | 0.544 | 0.563 | 0.565 | 0.070 | 0.133 | 0.004 | 1.44 | 0.488 | 0.128 | -0.019 | 0.251 | 0.525 |

## 4. Baseline Comparisons & Paired Permutation Tests (Contrast-Level)
| Scope | Mode | Baseline | Metric | n | Target Mean | Baseline Mean | Diff | p (greater) | p (two-sided) |
|---|---|---|---|---:|---:|---:|---:|---:|---:|
| `all_contrasts` | `mode_a_zero_shift` | `random_smiles_control` | `sign_acc_top50` | 21 | 0.500 | 0.482 | 0.018 | 0.2477 | 0.4959 |
| `all_contrasts` | `mode_a_zero_shift` | `random_smiles_control` | `weighted_spearman` | 21 | 0.012 | 0.053 | -0.041 | 0.7977 | 0.4065 |
| `all_contrasts` | `mode_a_zero_shift` | `random_smiles_control` | `de_precision_at_50` | 21 | 0.206 | 0.233 | -0.027 | 0.9329 | 0.1379 |
| `all_contrasts` | `mode_a_zero_shift` | `cell_context_null` | `sign_acc_top50` | 21 | 0.500 | 0.418 | 0.082 | 0.0026 | 0.0054 |
| `all_contrasts` | `mode_a_zero_shift` | `cell_context_null` | `weighted_spearman` | 21 | 0.012 | -0.106 | 0.118 | 0.0108 | 0.0197 |
| `all_contrasts` | `mode_a_zero_shift` | `baseline_mean_rank` | `de_precision_at_50` | 21 | 0.206 | 0.172 | 0.034 | 0.0505 | 0.1000 |
| `all_contrasts` | `mode_a_zero_shift` | `baseline_mean_rank` | `de_enrichment_or_at_50` | 21 | 1.364 | 1.981 | -0.617 | 0.9493 | 0.0939 |
| `all_contrasts` | `mode_a_zero_shift` | `baseline_var_rank` | `de_precision_at_50` | 21 | 0.206 | 0.217 | -0.011 | 0.6692 | 0.6816 |
| `all_contrasts` | `mode_a_zero_shift` | `baseline_var_rank` | `de_enrichment_or_at_50` | 21 | 1.364 | 3.918 | -2.553 | 0.9901 | 0.0202 |
| `all_contrasts` | `mode_a_zero_shift` | `vorinostat_positive_control` | `weighted_spearman` | 21 | 0.012 | 0.221 | -0.209 | 0.9975 | 0.0046 |
| `all_contrasts` | `mode_a_zero_shift` | `vorinostat_positive_control` | `de_precision_at_50` | 21 | 0.206 | 0.284 | -0.079 | 0.9969 | 0.0084 |
| `all_contrasts` | `mode_b_l1000` | `mean_global_baseline` | `sign_acc_top50` | 21 | 0.495 | 0.495 | -0.000 | 0.5087 | 0.9922 |
| `all_contrasts` | `mode_b_l1000` | `mean_global_baseline` | `weighted_spearman` | 21 | 0.001 | 0.022 | -0.021 | 0.6412 | 0.7092 |
| `all_contrasts` | `mode_b_l1000` | `baseline_mean_rank` | `de_precision_at_50` | 21 | 0.205 | 0.172 | 0.033 | 0.0553 | 0.1105 |
| `all_contrasts` | `mode_b_l1000` | `baseline_mean_rank` | `de_enrichment_or_at_50` | 21 | 1.333 | 1.981 | -0.649 | 0.9555 | 0.0829 |
| `all_contrasts` | `mode_b_l1000` | `baseline_var_rank` | `de_precision_at_50` | 21 | 0.205 | 0.217 | -0.012 | 0.6817 | 0.6507 |
| `all_contrasts` | `mode_b_l1000` | `baseline_var_rank` | `de_enrichment_or_at_50` | 21 | 1.333 | 3.918 | -2.585 | 0.9920 | 0.0164 |
| `all_contrasts` | `mode_b_sciplex` | `mean_global_baseline` | `sign_acc_top50` | 21 | 0.502 | 0.535 | -0.033 | 0.8094 | 0.3820 |
| `all_contrasts` | `mode_b_sciplex` | `mean_global_baseline` | `weighted_spearman` | 21 | 0.016 | 0.023 | -0.007 | 0.5500 | 0.8941 |
| `all_contrasts` | `mode_b_sciplex` | `baseline_mean_rank` | `de_precision_at_50` | 21 | 0.211 | 0.172 | 0.039 | 0.0431 | 0.0838 |
| `all_contrasts` | `mode_b_sciplex` | `baseline_mean_rank` | `de_enrichment_or_at_50` | 21 | 1.331 | 1.981 | -0.650 | 0.9356 | 0.1229 |
| `all_contrasts` | `mode_b_sciplex` | `baseline_var_rank` | `de_precision_at_50` | 21 | 0.211 | 0.217 | -0.005 | 0.5909 | 0.8373 |
| `all_contrasts` | `mode_b_sciplex` | `baseline_var_rank` | `de_enrichment_or_at_50` | 21 | 1.331 | 3.918 | -2.586 | 0.9857 | 0.0283 |
| `all_contrasts` | `mode_b_tahoe` | `random_smiles_control` | `sign_acc_top50` | 21 | 0.504 | 0.463 | 0.041 | 0.0625 | 0.1254 |
| `all_contrasts` | `mode_b_tahoe` | `random_smiles_control` | `weighted_spearman` | 21 | 0.010 | -0.023 | 0.033 | 0.2549 | 0.5062 |
| `all_contrasts` | `mode_b_tahoe` | `random_smiles_control` | `de_precision_at_50` | 21 | 0.204 | 0.226 | -0.022 | 0.9460 | 0.1175 |
| `all_contrasts` | `mode_b_tahoe` | `cell_context_null` | `sign_acc_top50` | 21 | 0.504 | 0.424 | 0.080 | 0.0014 | 0.0024 |
| `all_contrasts` | `mode_b_tahoe` | `cell_context_null` | `weighted_spearman` | 21 | 0.010 | -0.106 | 0.115 | 0.0040 | 0.0077 |
| `all_contrasts` | `mode_b_tahoe` | `mean_global_baseline` | `sign_acc_top50` | 21 | 0.504 | 0.515 | -0.011 | 0.5887 | 0.8284 |
| `all_contrasts` | `mode_b_tahoe` | `mean_global_baseline` | `weighted_spearman` | 21 | 0.010 | 0.044 | -0.034 | 0.6950 | 0.6181 |
| `all_contrasts` | `mode_b_tahoe` | `baseline_mean_rank` | `de_precision_at_50` | 21 | 0.204 | 0.172 | 0.032 | 0.0562 | 0.1134 |
| `all_contrasts` | `mode_b_tahoe` | `baseline_mean_rank` | `de_enrichment_or_at_50` | 21 | 1.292 | 1.981 | -0.689 | 0.9466 | 0.1002 |
| `all_contrasts` | `mode_b_tahoe` | `baseline_var_rank` | `de_precision_at_50` | 21 | 0.204 | 0.217 | -0.013 | 0.6898 | 0.6315 |
| `all_contrasts` | `mode_b_tahoe` | `baseline_var_rank` | `de_enrichment_or_at_50` | 21 | 1.292 | 3.918 | -2.625 | 0.9884 | 0.0233 |
| `all_contrasts` | `mode_b_tahoe` | `vorinostat_positive_control` | `weighted_spearman` | 21 | 0.010 | 0.241 | -0.231 | 0.9974 | 0.0045 |
| `all_contrasts` | `mode_b_tahoe` | `vorinostat_positive_control` | `de_precision_at_50` | 21 | 0.204 | 0.283 | -0.079 | 0.9968 | 0.0078 |
| `tier3_strict_zero_shot` | `mode_a_zero_shift` | `random_smiles_control` | `sign_acc_top50` | 16 | 0.470 | 0.466 | 0.004 | 0.4470 | 0.8868 |
| `tier3_strict_zero_shot` | `mode_a_zero_shift` | `random_smiles_control` | `weighted_spearman` | 16 | -0.033 | 0.008 | -0.041 | 0.7668 | 0.4671 |
| `tier3_strict_zero_shot` | `mode_a_zero_shift` | `random_smiles_control` | `de_precision_at_50` | 16 | 0.212 | 0.221 | -0.009 | 0.7518 | 0.5170 |
| `tier3_strict_zero_shot` | `mode_a_zero_shift` | `cell_context_null` | `sign_acc_top50` | 16 | 0.470 | 0.393 | 0.077 | 0.0058 | 0.0112 |
| `tier3_strict_zero_shot` | `mode_a_zero_shift` | `cell_context_null` | `weighted_spearman` | 16 | -0.033 | -0.134 | 0.101 | 0.0202 | 0.0380 |
| `tier3_strict_zero_shot` | `mode_a_zero_shift` | `baseline_mean_rank` | `de_precision_at_50` | 16 | 0.212 | 0.181 | 0.032 | 0.0470 | 0.0911 |
| `tier3_strict_zero_shot` | `mode_a_zero_shift` | `baseline_mean_rank` | `de_enrichment_or_at_50` | 16 | 1.401 | 1.971 | -0.570 | 0.9021 | 0.1970 |
| `tier3_strict_zero_shot` | `mode_a_zero_shift` | `baseline_var_rank` | `de_precision_at_50` | 16 | 0.212 | 0.222 | -0.010 | 0.6344 | 0.7437 |
| `tier3_strict_zero_shot` | `mode_a_zero_shift` | `baseline_var_rank` | `de_enrichment_or_at_50` | 16 | 1.401 | 4.405 | -3.004 | 0.9629 | 0.0759 |
| `tier3_strict_zero_shot` | `mode_a_zero_shift` | `vorinostat_positive_control` | `weighted_spearman` | 16 | -0.033 | 0.243 | -0.276 | 0.9993 | 0.0018 |
| `tier3_strict_zero_shot` | `mode_a_zero_shift` | `vorinostat_positive_control` | `de_precision_at_50` | 16 | 0.212 | 0.274 | -0.061 | 0.9594 | 0.0841 |
| `tier3_strict_zero_shot` | `mode_b_l1000` | `mean_global_baseline` | `sign_acc_top50` | 16 | 0.468 | 0.482 | -0.014 | 0.6122 | 0.7763 |
| `tier3_strict_zero_shot` | `mode_b_l1000` | `mean_global_baseline` | `weighted_spearman` | 16 | -0.039 | 0.018 | -0.057 | 0.7931 | 0.4111 |
| `tier3_strict_zero_shot` | `mode_b_l1000` | `baseline_mean_rank` | `de_precision_at_50` | 16 | 0.217 | 0.181 | 0.036 | 0.0590 | 0.1138 |
| `tier3_strict_zero_shot` | `mode_b_l1000` | `baseline_mean_rank` | `de_enrichment_or_at_50` | 16 | 1.367 | 1.971 | -0.604 | 0.9007 | 0.1988 |
| `tier3_strict_zero_shot` | `mode_b_l1000` | `baseline_var_rank` | `de_precision_at_50` | 16 | 0.217 | 0.222 | -0.005 | 0.5674 | 0.8726 |
| `tier3_strict_zero_shot` | `mode_b_l1000` | `baseline_var_rank` | `de_enrichment_or_at_50` | 16 | 1.367 | 4.405 | -3.038 | 0.9622 | 0.0778 |
| `tier3_strict_zero_shot` | `mode_b_sciplex` | `mean_global_baseline` | `sign_acc_top50` | 16 | 0.472 | 0.532 | -0.061 | 0.9243 | 0.1542 |
| `tier3_strict_zero_shot` | `mode_b_sciplex` | `mean_global_baseline` | `weighted_spearman` | 16 | -0.024 | 0.026 | -0.050 | 0.7968 | 0.4023 |
| `tier3_strict_zero_shot` | `mode_b_sciplex` | `baseline_mean_rank` | `de_precision_at_50` | 16 | 0.216 | 0.181 | 0.036 | 0.0664 | 0.1302 |
| `tier3_strict_zero_shot` | `mode_b_sciplex` | `baseline_mean_rank` | `de_enrichment_or_at_50` | 16 | 1.280 | 1.971 | -0.691 | 0.9009 | 0.1990 |
| `tier3_strict_zero_shot` | `mode_b_sciplex` | `baseline_var_rank` | `de_precision_at_50` | 16 | 0.216 | 0.222 | -0.005 | 0.5725 | 0.8605 |
| `tier3_strict_zero_shot` | `mode_b_sciplex` | `baseline_var_rank` | `de_enrichment_or_at_50` | 16 | 1.280 | 4.405 | -3.125 | 0.9638 | 0.0751 |
| `tier3_strict_zero_shot` | `mode_b_tahoe` | `random_smiles_control` | `sign_acc_top50` | 16 | 0.470 | 0.445 | 0.025 | 0.2013 | 0.3929 |
| `tier3_strict_zero_shot` | `mode_b_tahoe` | `random_smiles_control` | `weighted_spearman` | 16 | -0.040 | -0.061 | 0.020 | 0.3431 | 0.6781 |
| `tier3_strict_zero_shot` | `mode_b_tahoe` | `random_smiles_control` | `de_precision_at_50` | 16 | 0.208 | 0.217 | -0.009 | 0.7946 | 0.4419 |
| `tier3_strict_zero_shot` | `mode_b_tahoe` | `cell_context_null` | `sign_acc_top50` | 16 | 0.470 | 0.403 | 0.067 | 0.0066 | 0.0134 |
| `tier3_strict_zero_shot` | `mode_b_tahoe` | `cell_context_null` | `weighted_spearman` | 16 | -0.040 | -0.124 | 0.083 | 0.0394 | 0.0761 |
| `tier3_strict_zero_shot` | `mode_b_tahoe` | `mean_global_baseline` | `sign_acc_top50` | 16 | 0.470 | 0.536 | -0.067 | 0.9165 | 0.1731 |
| `tier3_strict_zero_shot` | `mode_b_tahoe` | `mean_global_baseline` | `weighted_spearman` | 16 | -0.040 | 0.056 | -0.096 | 0.8991 | 0.1998 |
| `tier3_strict_zero_shot` | `mode_b_tahoe` | `baseline_mean_rank` | `de_precision_at_50` | 16 | 0.208 | 0.181 | 0.027 | 0.0792 | 0.1582 |
| `tier3_strict_zero_shot` | `mode_b_tahoe` | `baseline_mean_rank` | `de_enrichment_or_at_50` | 16 | 1.261 | 1.971 | -0.710 | 0.9198 | 0.1613 |
| `tier3_strict_zero_shot` | `mode_b_tahoe` | `baseline_var_rank` | `de_precision_at_50` | 16 | 0.208 | 0.222 | -0.014 | 0.6813 | 0.6475 |
| `tier3_strict_zero_shot` | `mode_b_tahoe` | `baseline_var_rank` | `de_enrichment_or_at_50` | 16 | 1.261 | 4.405 | -3.144 | 0.9704 | 0.0608 |
| `tier3_strict_zero_shot` | `mode_b_tahoe` | `vorinostat_positive_control` | `weighted_spearman` | 16 | -0.040 | 0.256 | -0.296 | 0.9987 | 0.0032 |
| `tier3_strict_zero_shot` | `mode_b_tahoe` | `vorinostat_positive_control` | `de_precision_at_50` | 16 | 0.208 | 0.266 | -0.058 | 0.9562 | 0.0927 |

## 5. Systema-Style Off-Diagonal Cross-Compound Specificity & MRR
| Control System | Mode | Metric | Compounds | Splits | Diag Mean | Off-Diag Mean | Margin | MRR | Top-1 Acc | Perm p |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `GSE198478__Control` | `mode_a_zero_shift` | `weighted_spearman` | 3 | 2 | -0.001 | -0.018 | 0.017 | 0.528 | 0.167 | 0.4175 |
| `GSE198478__Control` | `mode_a_zero_shift` | `sign_acc_top50` | 3 | 2 | 0.470 | 0.488 | -0.018 | 0.611 | 0.333 | 0.6617 |
| `GSE200309__control_water` | `mode_a_zero_shift` | `weighted_spearman` | 6 | 3 | 0.120 | -0.007 | 0.127 | 0.561 | 0.278 | 0.0117 |
| `GSE200309__control_water` | `mode_a_zero_shift` | `sign_acc_top50` | 6 | 3 | 0.532 | 0.483 | 0.049 | 0.473 | 0.222 | 0.0911 |
| `GSE298547__HCT116_6h_vehicle` | `mode_a_zero_shift` | `weighted_spearman` | 3 | 3 | -0.402 | -0.382 | -0.021 | 0.611 | 0.333 | 0.6537 |
| `GSE298547__HCT116_6h_vehicle` | `mode_a_zero_shift` | `sign_acc_top50` | 3 | 3 | 0.271 | 0.274 | -0.003 | 0.611 | 0.333 | 0.7153 |
| `GSE298547__HCT116_HPLM_24h_DMSO` | `mode_a_zero_shift` | `weighted_spearman` | 2 | 3 | 0.391 | 0.316 | 0.075 | 0.833 | 0.667 | 0.4983 |
| `GSE298547__HCT116_HPLM_24h_DMSO` | `mode_a_zero_shift` | `sign_acc_top50` | 2 | 3 | 0.757 | 0.683 | 0.073 | 0.917 | 0.833 | 0.4983 |
| `GSE198478__Control` | `mode_b_l1000` | `weighted_spearman` | 3 | 2 | -0.052 | -0.074 | 0.023 | 0.611 | 0.333 | 0.3288 |
| `GSE198478__Control` | `mode_b_l1000` | `sign_acc_top50` | 3 | 2 | 0.443 | 0.468 | -0.025 | 0.528 | 0.167 | 0.8321 |
| `GSE200309__control_water` | `mode_b_l1000` | `weighted_spearman` | 6 | 3 | 0.103 | -0.035 | 0.137 | 0.624 | 0.389 | 0.0173 |
| `GSE200309__control_water` | `mode_b_l1000` | `sign_acc_top50` | 6 | 3 | 0.537 | 0.473 | 0.064 | 0.573 | 0.278 | 0.0348 |
| `GSE298547__HCT116_6h_vehicle` | `mode_b_l1000` | `weighted_spearman` | 3 | 3 | -0.264 | -0.229 | -0.034 | 0.444 | 0.000 | 0.6442 |
| `GSE298547__HCT116_6h_vehicle` | `mode_b_l1000` | `sign_acc_top50` | 3 | 3 | 0.340 | 0.360 | -0.020 | 0.444 | 0.000 | 0.8226 |
| `GSE298547__HCT116_HPLM_24h_DMSO` | `mode_b_l1000` | `weighted_spearman` | 2 | 3 | 0.357 | 0.254 | 0.103 | 0.833 | 0.667 | 0.4983 |
| `GSE298547__HCT116_HPLM_24h_DMSO` | `mode_b_l1000` | `sign_acc_top50` | 2 | 3 | 0.717 | 0.627 | 0.090 | 1.000 | 1.000 | 0.4983 |
| `GSE198478__Control` | `mode_b_sciplex` | `weighted_spearman` | 3 | 2 | -0.056 | -0.059 | 0.004 | 0.639 | 0.333 | 0.5067 |
| `GSE198478__Control` | `mode_b_sciplex` | `sign_acc_top50` | 3 | 2 | 0.450 | 0.482 | -0.032 | 0.556 | 0.167 | 0.7496 |
| `GSE200309__control_water` | `mode_b_sciplex` | `weighted_spearman` | 6 | 3 | 0.120 | -0.007 | 0.127 | 0.615 | 0.389 | 0.0160 |
| `GSE200309__control_water` | `mode_b_sciplex` | `sign_acc_top50` | 6 | 3 | 0.530 | 0.485 | 0.045 | 0.509 | 0.278 | 0.0823 |
| `GSE298547__HCT116_6h_vehicle` | `mode_b_sciplex` | `weighted_spearman` | 3 | 3 | -0.378 | -0.341 | -0.036 | 0.611 | 0.333 | 0.7631 |
| `GSE298547__HCT116_6h_vehicle` | `mode_b_sciplex` | `sign_acc_top50` | 3 | 3 | 0.291 | 0.292 | -0.001 | 0.611 | 0.333 | 0.6603 |
| `GSE298547__HCT116_HPLM_24h_DMSO` | `mode_b_sciplex` | `weighted_spearman` | 2 | 3 | 0.411 | 0.286 | 0.124 | 0.917 | 0.833 | 0.4983 |
| `GSE298547__HCT116_HPLM_24h_DMSO` | `mode_b_sciplex` | `sign_acc_top50` | 2 | 3 | 0.733 | 0.613 | 0.120 | 1.000 | 1.000 | 0.4983 |
| `GSE198478__Control` | `mode_b_tahoe` | `weighted_spearman` | 3 | 2 | 0.014 | -0.021 | 0.035 | 0.667 | 0.333 | 0.4175 |
| `GSE198478__Control` | `mode_b_tahoe` | `sign_acc_top50` | 3 | 2 | 0.493 | 0.485 | 0.008 | 0.722 | 0.500 | 0.5892 |
| `GSE200309__control_water` | `mode_b_tahoe` | `weighted_spearman` | 6 | 3 | 0.096 | -0.022 | 0.118 | 0.570 | 0.333 | 0.0233 |
| `GSE200309__control_water` | `mode_b_tahoe` | `sign_acc_top50` | 6 | 3 | 0.534 | 0.478 | 0.056 | 0.571 | 0.389 | 0.0470 |
| `GSE298547__HCT116_6h_vehicle` | `mode_b_tahoe` | `weighted_spearman` | 3 | 3 | -0.394 | -0.368 | -0.027 | 0.611 | 0.333 | 0.7631 |
| `GSE298547__HCT116_6h_vehicle` | `mode_b_tahoe` | `sign_acc_top50` | 3 | 3 | 0.291 | 0.298 | -0.007 | 0.611 | 0.333 | 0.6550 |
| `GSE298547__HCT116_HPLM_24h_DMSO` | `mode_b_tahoe` | `weighted_spearman` | 2 | 3 | 0.409 | 0.299 | 0.110 | 0.917 | 0.833 | 0.4983 |
| `GSE298547__HCT116_HPLM_24h_DMSO` | `mode_b_tahoe` | `sign_acc_top50` | 2 | 3 | 0.767 | 0.637 | 0.130 | 0.917 | 0.833 | 0.4983 |

## 6. Stage-1 Active-Token Gating Diagnostic (`mean_delta_global` Inflation Audit; Mane 2026)
| Mode | Splits Audited | Unfiltered `mean_delta` r | Stage-1 Active r | `mean_delta` on Active r | Stage-1 vs `mean_delta` Sign Agree | Inflation Gap |
|---|---:|---:|---:|---:|---:|---:|
| `mode_b_l1000` | 58 | 0.051 | 0.007 | -0.024 | 0.556 | 0.044 |
| `mode_b_sciplex` | 58 | 0.006 | 0.012 | 0.011 | 0.484 | -0.006 |
| `mode_b_tahoe` | 58 | 0.019 | 0.004 | 0.018 | 0.528 | 0.015 |

## 7. Inflammatory Context Shift (`GSE312490` Primary & `GSE135428` Auxiliary)
| Pair | Role | Mode | Splits | Uninflamed W-Spearman | Inflamed W-Spearman | Delta-Delta r | Delta-Delta SignAcc |
|---|---|---|---:|---:|---:|---:|---:|
| `GSE312490_WT_vs_NEC_UrolithinA` | `primary_human_enteroid` | `mode_a_zero_shift` | 2 | -0.050 | -0.169 | 0.119 | 0.527 |
| `GSE312490_WT_vs_NEC_UrolithinA` | `primary_human_enteroid` | `mode_b_l1000` | 2 | -0.164 | -0.265 | -0.016 | 0.509 |
| `GSE312490_WT_vs_NEC_UrolithinA` | `primary_human_enteroid` | `mode_b_sciplex` | 2 | -0.090 | -0.159 | 0.115 | 0.560 |
| `GSE312490_WT_vs_NEC_UrolithinA` | `primary_human_enteroid` | `mode_b_tahoe` | 2 | -0.091 | -0.134 | 0.121 | 0.548 |
| `GSE135428_LiverMPS_NoTCell_vs_TregTh17_SCFA` | `secondary_liver_mps_auxiliary` | `mode_a_zero_shift` | 3 | -0.034 | 0.121 | -0.065 | 0.526 |
| `GSE135428_LiverMPS_NoTCell_vs_TregTh17_SCFA` | `secondary_liver_mps_auxiliary` | `mode_b_l1000` | 3 | 0.029 | 0.115 | -0.042 | 0.512 |
| `GSE135428_LiverMPS_NoTCell_vs_TregTh17_SCFA` | `secondary_liver_mps_auxiliary` | `mode_b_sciplex` | 3 | 0.193 | -0.033 | 0.023 | 0.555 |
| `GSE135428_LiverMPS_NoTCell_vs_TregTh17_SCFA` | `secondary_liver_mps_auxiliary` | `mode_b_tahoe` | 3 | 0.137 | -0.034 | -0.116 | 0.504 |

## 8. Per-Contrast Breakdown (Mode A & Mode B Tahoe)
| Contrast | Tier | Mode | SignAcc@20 | SignAcc@50 | W-Spearman | Prec@50 | Fisher OR@50 | Vocab AUROC | Tie-Avg AUPRC | Pathway NES r | Jaccard | Kendall's W | RandSMILES W-r | CtxNull W-r |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `GSE135428__LiverMPS_SCFA_no_tcell` | `combinatorial` | `mode_a_zero_shift` | 0.550 | 0.520 | -0.034 | 0.040 | 1.51 | 0.471 | 0.021 | 0.369 | 0.226 | 0.489 | 0.029 | 0.341 |
| `GSE135428__LiverMPS_SCFA_with_TregTh17` | `combinatorial` | `mode_a_zero_shift` | 0.617 | 0.587 | 0.121 | 0.087 | 2.09 | 0.499 | 0.046 | -0.041 | 0.113 | 0.359 | 0.298 | -0.161 |
| `GSE198478__T84_bile_acid_mix` | `combinatorial` | `mode_a_zero_shift` | 0.650 | 0.640 | 0.153 | 0.050 | 0.57 | 0.467 | 0.084 | -0.356 | 0.372 | 0.653 | 0.236 | -0.149 |
| `GSE198478__T84_butyrate_5mM` | `tier3_strict_zero_shot` | `mode_a_zero_shift` | 0.375 | 0.340 | -0.175 | 0.190 | 0.44 | 0.468 | 0.341 | -0.060 | 0.387 | 0.680 | 0.204 | -0.146 |
| `GSE198478__T84_butyrate_plus_bile_acids` | `combinatorial` | `mode_a_zero_shift` | 0.475 | 0.430 | 0.019 | 0.310 | 0.81 | 0.497 | 0.362 | 0.392 | 0.412 | 0.697 | 0.302 | -0.271 |
| `GSE200309__acetate_10mM` | `tier3_strict_zero_shot` | `mode_a_zero_shift` | 0.567 | 0.507 | 0.095 | 0.013 | 3.24 | 0.711 | 0.005 | -0.053 | 0.303 | 0.575 | 0.299 | -0.190 |
| `GSE200309__acetate_1mM` | `tier3_strict_zero_shot` | `mode_a_zero_shift` | 0.600 | 0.533 | 0.103 | 0.013 | 3.36 | 0.632 | 0.007 | 0.463 | 0.321 | 0.597 | 0.187 | -0.327 |
| `GSE200309__butyrate_10mM` | `tier3_strict_zero_shot` | `mode_a_zero_shift` | 0.683 | 0.627 | 0.271 | 0.427 | 1.03 | 0.466 | 0.430 | -0.038 | 0.375 | 0.660 | -0.001 | 0.177 |
| `GSE200309__butyrate_1mM` | `tier3_strict_zero_shot` | `mode_a_zero_shift` | 0.600 | 0.513 | 0.079 | 0.047 | 0.57 | 0.489 | 0.078 | -0.009 | 0.356 | 0.641 | 0.019 | 0.001 |
| `GSE200309__propionate_10mM` | `tier3_strict_zero_shot` | `mode_a_zero_shift` | 0.683 | 0.560 | 0.177 | 0.113 | 0.64 | 0.501 | 0.165 | -0.118 | 0.209 | 0.477 | 0.087 | -0.036 |
| `GSE200309__propionate_1mM` | `tier3_strict_zero_shot` | `mode_a_zero_shift` | 0.450 | 0.453 | -0.005 | 0.020 | 5.81 | 0.549 | 0.010 | -0.112 | 0.193 | 0.461 | 0.247 | -0.385 |
| `GSE228409__SW480_LPS_ila` | `tier3_strict_zero_shot` | `mode_a_zero_shift` | 0.467 | 0.467 | -0.127 | 0.060 | 0.57 | 0.487 | 0.100 | 0.164 | 0.334 | 0.629 | -0.353 | -0.058 |
| `GSE298547__Caco2_16h_butyrate` | `tier3_strict_zero_shot` | `mode_a_zero_shift` | 0.600 | 0.613 | 0.164 | 0.287 | 0.38 | 0.453 | 0.503 | 0.205 | 0.571 | 0.813 | 0.063 | 0.039 |
| `GSE298547__HCT116_24h_butyrate` | `tier3_strict_zero_shot` | `mode_a_zero_shift` | 0.500 | 0.460 | 0.056 | 0.487 | 0.80 | 0.449 | 0.539 | -0.073 | 0.282 | 0.595 | -0.119 | -0.146 |
| `GSE298547__HCT116_6h_acetate` | `tier3_strict_zero_shot` | `mode_a_zero_shift` | 0.100 | 0.147 | -0.653 | 0.473 | 2.80 | 0.565 | 0.260 | 0.128 | 0.342 | 0.639 | -0.444 | -0.532 |
| `GSE298547__HCT116_6h_butyrate` | `tier3_strict_zero_shot` | `mode_a_zero_shift` | 0.433 | 0.387 | -0.196 | 0.413 | 0.84 | 0.477 | 0.455 | -0.217 | 0.387 | 0.693 | -0.281 | -0.321 |
| `GSE298547__HCT116_6h_propionate` | `tier3_strict_zero_shot` | `mode_a_zero_shift` | 0.300 | 0.280 | -0.358 | 0.280 | 0.83 | 0.457 | 0.312 | 0.227 | 0.380 | 0.666 | -0.239 | -0.117 |
| `GSE298547__HCT116_HPLM_24h_butyrate` | `tier3_strict_zero_shot` | `mode_a_zero_shift` | 0.633 | 0.707 | 0.264 | 0.573 | 1.10 | 0.449 | 0.546 | -0.120 | 0.480 | 0.755 | 0.052 | 0.135 |
| `GSE298547__HCT116_HPLM_24h_entinostat` | `tier1_exact_in_dist` | `mode_a_zero_shift` | 0.817 | 0.807 | 0.517 | 0.440 | 1.26 | 0.534 | 0.396 | 0.290 | 0.255 | 0.546 | 0.124 | 0.156 |
| `GSE312490__enteroid_NEC_urolithin_a` | `tier3_strict_zero_shot` | `mode_a_zero_shift` | 0.500 | 0.440 | -0.169 | 0.000 | 0.00 | 0.425 | 0.013 | -0.271 | 0.413 | 0.685 | 0.262 | -0.164 |
| `GSE312490__enteroid_WT_urolithin_a` | `tier3_strict_zero_shot` | `mode_a_zero_shift` | 0.475 | 0.490 | -0.050 | 0.000 | 0.00 | 0.403 | 0.019 | 0.091 | 0.404 | 0.679 | 0.144 | -0.073 |
| `GSE135428__LiverMPS_SCFA_no_tcell` | `combinatorial` | `mode_b_tahoe` | 0.617 | 0.640 | 0.137 | 0.053 | 1.95 | 0.478 | 0.021 | 0.128 | 0.182 | 0.449 | 0.074 | -0.035 |
| `GSE135428__LiverMPS_SCFA_with_TregTh17` | `combinatorial` | `mode_b_tahoe` | 0.483 | 0.523 | -0.034 | 0.078 | 1.94 | 0.497 | 0.045 | -0.051 | 0.093 | 0.343 | 0.226 | 0.026 |
| `GSE198478__T84_bile_acid_mix` | `combinatorial` | `mode_b_tahoe` | 0.625 | 0.670 | 0.148 | 0.090 | 1.08 | 0.471 | 0.085 | -0.258 | 0.341 | 0.637 | 0.154 | -0.167 |
| `GSE198478__T84_butyrate_5mM` | `tier3_strict_zero_shot` | `mode_b_tahoe` | 0.400 | 0.390 | -0.136 | 0.190 | 0.44 | 0.466 | 0.340 | 0.368 | 0.360 | 0.638 | -0.040 | -0.154 |
| `GSE198478__T84_butyrate_plus_bile_acids` | `combinatorial` | `mode_b_tahoe` | 0.450 | 0.420 | 0.031 | 0.310 | 0.78 | 0.504 | 0.363 | 0.104 | 0.389 | 0.671 | 0.028 | -0.266 |
| `GSE200309__acetate_10mM` | `tier3_strict_zero_shot` | `mode_b_tahoe` | 0.483 | 0.500 | 0.082 | 0.013 | 3.24 | 0.692 | 0.005 | 0.007 | 0.255 | 0.518 | 0.170 | -0.169 |
| `GSE200309__acetate_1mM` | `tier3_strict_zero_shot` | `mode_b_tahoe` | 0.567 | 0.500 | 0.062 | 0.007 | 2.88 | 0.632 | 0.008 | 0.577 | 0.255 | 0.520 | 0.155 | -0.309 |
| `GSE200309__butyrate_10mM` | `tier3_strict_zero_shot` | `mode_b_tahoe` | 0.717 | 0.627 | 0.210 | 0.413 | 0.93 | 0.470 | 0.430 | -0.118 | 0.360 | 0.653 | -0.029 | 0.124 |
| `GSE200309__butyrate_1mM` | `tier3_strict_zero_shot` | `mode_b_tahoe` | 0.533 | 0.533 | 0.087 | 0.047 | 0.60 | 0.471 | 0.077 | 0.078 | 0.369 | 0.653 | -0.001 | 0.021 |
| `GSE200309__propionate_10mM` | `tier3_strict_zero_shot` | `mode_b_tahoe` | 0.733 | 0.633 | 0.207 | 0.113 | 0.69 | 0.503 | 0.164 | -0.324 | 0.235 | 0.515 | 0.006 | -0.036 |
| `GSE200309__propionate_1mM` | `tier3_strict_zero_shot` | `mode_b_tahoe` | 0.500 | 0.413 | -0.072 | 0.020 | 4.18 | 0.553 | 0.010 | -0.069 | 0.180 | 0.443 | 0.072 | -0.382 |
| `GSE228409__SW480_LPS_ila` | `tier3_strict_zero_shot` | `mode_b_tahoe` | 0.500 | 0.467 | -0.095 | 0.060 | 0.58 | 0.480 | 0.099 | 0.109 | 0.377 | 0.659 | -0.418 | 0.043 |
| `GSE298547__Caco2_16h_butyrate` | `tier3_strict_zero_shot` | `mode_b_tahoe` | 0.600 | 0.547 | 0.151 | 0.260 | 0.33 | 0.454 | 0.504 | 0.161 | 0.570 | 0.818 | 0.033 | 0.078 |
| `GSE298547__HCT116_24h_butyrate` | `tier3_strict_zero_shot` | `mode_b_tahoe` | 0.483 | 0.447 | 0.017 | 0.493 | 0.85 | 0.446 | 0.538 | -0.211 | 0.317 | 0.633 | -0.131 | -0.226 |
| `GSE298547__HCT116_6h_acetate` | `tier3_strict_zero_shot` | `mode_b_tahoe` | 0.100 | 0.127 | -0.661 | 0.467 | 2.76 | 0.561 | 0.260 | 0.082 | 0.307 | 0.599 | -0.423 | -0.379 |
| `GSE298547__HCT116_6h_butyrate` | `tier3_strict_zero_shot` | `mode_b_tahoe` | 0.433 | 0.413 | -0.161 | 0.453 | 1.01 | 0.478 | 0.455 | -0.292 | 0.376 | 0.677 | -0.314 | -0.290 |
| `GSE298547__HCT116_6h_propionate` | `tier3_strict_zero_shot` | `mode_b_tahoe` | 0.283 | 0.333 | -0.361 | 0.260 | 0.76 | 0.463 | 0.313 | 0.347 | 0.396 | 0.678 | -0.298 | -0.229 |
| `GSE298547__HCT116_HPLM_24h_butyrate` | `tier3_strict_zero_shot` | `mode_b_tahoe` | 0.650 | 0.713 | 0.248 | 0.533 | 0.94 | 0.454 | 0.546 | -0.154 | 0.451 | 0.733 | -0.028 | 0.177 |
| `GSE298547__HCT116_HPLM_24h_entinostat` | `tier1_exact_in_dist` | `mode_b_tahoe` | 0.767 | 0.820 | 0.570 | 0.427 | 1.19 | 0.538 | 0.397 | 0.386 | 0.315 | 0.613 | 0.004 | 0.206 |
| `GSE312490__enteroid_NEC_urolithin_a` | `tier3_strict_zero_shot` | `mode_b_tahoe` | 0.450 | 0.390 | -0.134 | 0.000 | 0.00 | 0.424 | 0.013 | -0.232 | 0.422 | 0.693 | 0.194 | -0.119 |
| `GSE312490__enteroid_WT_urolithin_a` | `tier3_strict_zero_shot` | `mode_b_tahoe` | 0.575 | 0.480 | -0.091 | 0.000 | 0.00 | 0.404 | 0.019 | 0.166 | 0.415 | 0.687 | 0.081 | -0.131 |
