# PIVOT-B Causal Dissection Diagnostic Report (450-Prompt Evaluation)

## 1. Inference Telemetry & Integrity
- **Diagnostic records evaluated:** `450`
- **Parse-failed records:** `0`
- **Mean `+GENE`/`-GENE` parse success rate:** `0.999957`
- **Generated tokens (`min / median / max`):** `512 / 512 / 512`
- **Paired Gate 1 baseline source:** `data/gate1_processed/inference_outputs/gate1_outputs.jsonl`
- **Output tables directory:** `data/gate1_processed/eval_tables/pivot_b`
- **Colab GPU / CU Telemetry:** NVIDIA A100-SXM4-40GB, 1,069.46 s (17.8 min), peak VRAM 30.34 GB; Colab CU balance 100.84 -> 97.65 (consumed 3.19 CU; active sessions 0 confirmed)

## 2. Sub-Experiment 4a: Name vs. SMILES 2×2 Causal Decomposition (Lexical vs. Structural Probe)

Evaluated across 6 matched epithelial butyrate cells (`GSE200309__butyrate_10mM` & `GSE298547__Caco2_16h_butyrate`; `mode_b_tahoe` `split_0/1` + `mode_a_zero_shift` `split_0`).

### 2-1. Arm-Level Performance & Consensus Overlap with Intact Vorinostat / Butyrate
| Arm | Role | Cells (`n`) | SignAcc@50 | W-Spearman | Prec@50 | Fisher OR@50 | Vocab AUROC | Pathway NES r | Kendall's W | Jaccard vs Vor | Jaccard vs But |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Vorinostat name + Vorinostat SMILES (5 uM) [Gate 1] | `2x2_cell_VV` | 6 | 0.907 | 0.677 | 0.603 | 1.88 | 0.567 | 0.403 | 0.625 | 1.000 | 0.040 |
| Vorinostat name + Butyrate SMILES (5 uM) [Swap] | `2x2_cell_VB` | 6 | 0.617 | 0.214 | 0.350 | 0.63 | 0.452 | -0.021 | 0.751 | 0.046 | 0.582 |
| Butyric acid name + Vorinostat SMILES (5 uM) [Swap] | `2x2_cell_BV` | 6 | 0.897 | 0.684 | 0.593 | 1.91 | 0.568 | 0.191 | 0.616 | 0.522 | 0.040 |
| Butyric acid name + Butyrate SMILES (5–10 mM) [Gate 1] | `2x2_cell_BB` | 6 | 0.613 | 0.193 | 0.323 | 0.56 | 0.458 | 0.041 | 0.741 | 0.040 | 1.000 |
| Vorinostat name + Random Decoy SMILES (5 uM) [Lexical] | `lexical_only` | 6 | 0.530 | 0.079 | 0.320 | 0.55 | 0.476 | 0.299 | 0.560 | 0.085 | 0.143 |
| Unknown compound + Vorinostat SMILES (5 uM) [Structural] | `structural_only` | 6 | 0.863 | 0.625 | 0.547 | 1.41 | 0.560 | 0.297 | 0.577 | 0.500 | 0.049 |
| Vorinostat name + Vorinostat SMILES (5000 uM) [Conc Ctrl] | `conc_control` | 6 | 0.897 | 0.690 | 0.580 | 1.94 | 0.571 | 0.143 | 0.619 | 0.537 | 0.032 |
| Sodium butyrate + CCCC(=O)[O-].[Na+] (5000 uM) [Salt] | `butyrate_form` | 6 | 0.577 | 0.148 | 0.307 | 0.53 | 0.458 | 0.149 | 0.707 | 0.063 | 0.491 |
| Butyric acid + O=C(O)CCC (5000 uM) [Non-Canonical] | `butyrate_form` | 6 | 0.563 | 0.143 | 0.393 | 0.72 | 0.491 | 0.176 | 0.495 | 0.061 | 0.038 |
| Random Decoy SMILES (50 uM) [Gate 1] | `negative_control` | 6 | 0.480 | 0.037 | 0.353 | 0.62 | 0.482 | -0.058 | 0.574 | 0.050 | 0.196 |

### 2-2. Exact 2×2 Main-Effect Decomposition (`Drug name` vs. `Drug SMILES`)
| Metric | VV (`Vor+Vor`) | VB (`VorName+ButSMI`) | BV (`ButName+VorSMI`) | BB (`But+But`) | **Name Main Effect** | **SMILES Main Effect** | Interaction | Name Share | SMILES Share |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `sign_acc_top50` | 0.907 | 0.617 | 0.897 | 0.613 | **0.007** | **0.287** | 0.007 | 0.02 | 0.98 |
| `weighted_spearman` | 0.677 | 0.214 | 0.684 | 0.193 | **0.007** | **0.477** | -0.029 | 0.01 | 0.99 |
| `de_precision_at_50` | 0.603 | 0.350 | 0.593 | 0.323 | **0.018** | **0.262** | -0.017 | 0.07 | 0.93 |
| `pathway_nes_spearman` | 0.403 | -0.021 | 0.191 | 0.041 | **0.075** | **0.287** | 0.275 | 0.21 | 0.79 |
| `kendall_w` | 0.625 | 0.751 | 0.616 | 0.741 | **0.010** | **-0.125** | -0.001 | 0.07 | 0.93 |

## 3. Sub-Experiment 4b: In-Distribution Carboxylic Acid & HDACi Structural Boundary Ladder

Ranked by `W-Spearman` against real epithelial butyrate Ground Truth DEGs across the same 6 matched cells:

| Compound | Chemical Class | Training Corpora | Cells (`n`) | SignAcc@50 | W-Spearman | Prec@50 | Fisher OR@50 | Vocab AUROC | Pathway NES r | Kendall's W | Jaccard vs Vor |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Panobinostat (1 uM) | Hydroxamate HDACi | `tahoe,l1000,sciplex` | 6 | 0.897 | 0.730 | 0.670 | 2.79 | 0.586 | 0.218 | 0.708 | 0.302 |
| Belinostat (1 uM) | Hydroxamate HDACi | `tahoe,l1000,sciplex` | 6 | 0.913 | 0.725 | 0.697 | 3.23 | 0.591 | 0.276 | 0.688 | 0.337 |
| Vorinostat (5 uM) [Gate 1] | Hydroxamate HDACi | `l1000` | 6 | 0.907 | 0.677 | 0.603 | 1.88 | 0.567 | 0.403 | 0.625 | 1.000 |
| Trichostatin A (1 uM) | Hydroxamate HDACi | `l1000,sciplex` | 6 | 0.863 | 0.638 | 0.557 | 1.46 | 0.549 | 0.333 | 0.635 | 0.177 |
| Butyric acid (5–10 mM) [Gate 1] | Zero-Shot C4 SCFA | `none (zero_shot)` | 6 | 0.613 | 0.193 | 0.323 | 0.56 | 0.458 | 0.041 | 0.741 | 0.040 |
| Valproic acid (1000 uM) | Branched C8 Carboxylic HDACi | `l1000,sciplex` | 6 | 0.593 | 0.177 | 0.367 | 0.66 | 0.468 | 0.094 | 0.703 | 0.036 |
| Sodium butyrate salt (5000 uM) | Zero-Shot C4 SCFA Salt | `none (zero_shot)` | 6 | 0.577 | 0.148 | 0.307 | 0.53 | 0.458 | 0.149 | 0.707 | 0.063 |
| Sodium Phenylbutyrate (1000 uM) | Aromatic Carboxylic HDACi | `l1000,sciplex` | 6 | 0.557 | 0.056 | 0.447 | 0.90 | 0.526 | -0.090 | 0.658 | 0.031 |
| Random Decoy SMILES [Gate 1] | Negative Decoy | `none (decoy)` | 6 | 0.480 | 0.037 | 0.353 | 0.62 | 0.482 | -0.058 | 0.574 | 0.050 |
| Valeric acid (5000 uM) | Zero-Shot C5 SCFA | `none (zero_shot)` | 6 | 0.500 | 0.017 | 0.363 | 0.64 | 0.481 | 0.152 | 0.540 | 0.078 |
| Tacedinaline (5 uM) | Benzamide HDACi | `l1000,sciplex` | 6 | 0.487 | -0.011 | 0.397 | 0.73 | 0.492 | 0.040 | 0.550 | 0.074 |

## 4. Sub-Experiment 4c: Entinostat Concentration-Matched Check (`1 uM` Actual vs. Gate 1 `5 uM`)

Paired across all 3 Split-Control splits (`split_0`, `split_1`, `split_2`) on `GSE298547__HCT116_HPLM_24h_entinostat`:

| Mode | Splits | `1 uM` SignAcc@50 | `5 uM` SignAcc@50 | Δ SignAcc@50 | `1 uM` W-r | `5 uM` W-r | Δ W-r | `1 uM` Prec@50 | `5 uM` Prec@50 | `1 uM` Pathway NES r | `5 uM` Pathway NES r | `1 uM` Kendall's W | `1 uM vs 5 uM` Jaccard |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `mode_a_zero_shift` | 3 | 0.767 | 0.807 | -0.040 | 0.478 | 0.517 | -0.039 | 0.467 | 0.440 | -0.107 | 0.290 | 0.496 | 0.195 |
| `mode_b_tahoe` | 3 | 0.787 | 0.820 | -0.033 | 0.518 | 0.570 | -0.052 | 0.413 | 0.427 | -0.105 | 0.386 | 0.482 | 0.245 |
