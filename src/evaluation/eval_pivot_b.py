"""Quantitative causal dissection evaluator for PIVOT-B diagnostic inference outputs.

Pairs the 450-prompt PIVOT-B diagnostic outputs (``pivot_b_diagnostic_outputs.jsonl``) against
frozen Gate 1 baseline outputs (``gate1_outputs.jsonl``) on identical ``(contrast_id, split_id, mode)``
cells using the leak-free metrics from ``src/evaluation/eval_gate1.py``:
  - 4a: Name-vs-SMILES 2x2 causal factorial decomposition (Drug name main effect vs Drug SMILES
    main effect, pure lexical/structural probes, 5000 uM concentration control, salt/non-canonical
    butyrate SMILES forms, and signed consensus Jaccard overlap with intact Vorinostat & Butyrate).
  - 4b: In-Distribution short-chain carboxylic acid & HDACi structural boundary ladder ranked
    alongside intact Gate 1 Vorinostat, Butyrate, Random SMILES, and 4a Sodium butyrate.
  - 4c: Entinostat 1 uM (wet-lab matched) vs Gate 1 5 uM reproducibility check across all 3 splits
    x 2 calibration modes.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
import json
from pathlib import Path
from typing import Any, Sequence

import numpy as np
import pandas as pd

from src.evaluation.eval_gate1 import (
    DEFAULT_PROCESSED_DIR,
    compute_de_recovery_metrics,
    compute_pathway_nes_concordance,
    compute_repeat_stability,
    compute_sign_accuracy,
    compute_weighted_spearman,
)


DEFAULT_DIAGNOSTIC_JSONL = DEFAULT_PROCESSED_DIR / "inference_outputs" / "pivot_b_diagnostic_outputs.jsonl"
DEFAULT_NEGCTRL_4D_JSONL = DEFAULT_PROCESSED_DIR / "inference_outputs" / "pivot_b_negctrl_4d_outputs.jsonl"
DEFAULT_GATE1_JSONL = DEFAULT_PROCESSED_DIR / "inference_outputs" / "gate1_outputs.jsonl"
DEFAULT_PIVOT_B_REPORT = Path("docs/PIVOT_B_DIAGNOSTIC_REPORT.md")
DEFAULT_NEGCTRL_4D_TABLE = DEFAULT_PROCESSED_DIR / "eval_tables" / "manuscript" / "table_negctrl_4d.csv"

NEGCTRL_4D_ARMS_ORDER: tuple[tuple[str, str], ...] = (
    ("vorinostat_positive_control", "Vorinostat (5 uM)"),
    ("diag_4d__trametinib__1uM", "Trametinib (1 uM)"),
    ("diag_4d__5fu__5uM", "5-Fluorouracil (5 uM)"),
    ("target", "Target"),
    ("random_smiles_control", "Random Decoy"),
)

HDACI_SCFA_COMPOUNDS: frozenset[str] = frozenset({"butyrate", "propionate"})
NON_HDACI_TIER3_COMPOUNDS: frozenset[str] = frozenset({"acetate", "ila", "urolithin_a"})

ARM_4A_META: dict[str, dict[str, str]] = {
    "vorinostat_positive_control": {
        "arm_label": "vor_name__vor_smiles__5uM",
        "display_name": "Vorinostat name + Vorinostat SMILES (5 uM) [Gate 1]",
        "role": "2x2_cell_VV",
    },
    "diag_4a__swap_vor_name__but_smiles__5uM": {
        "arm_label": "vor_name__but_smiles__5uM",
        "display_name": "Vorinostat name + Butyrate SMILES (5 uM) [Swap]",
        "role": "2x2_cell_VB",
    },
    "diag_4a__swap_but_name__vor_smiles__5uM": {
        "arm_label": "but_name__vor_smiles__5uM",
        "display_name": "Butyric acid name + Vorinostat SMILES (5 uM) [Swap]",
        "role": "2x2_cell_BV",
    },
    "target": {
        "arm_label": "but_name__but_smiles__gate1",
        "display_name": "Butyric acid name + Butyrate SMILES (5–10 mM) [Gate 1]",
        "role": "2x2_cell_BB",
    },
    "diag_4a__swap_vor_name__rand_smiles__5uM": {
        "arm_label": "vor_name__rand_smiles__5uM",
        "display_name": "Vorinostat name + Random Decoy SMILES (5 uM) [Lexical]",
        "role": "lexical_only",
    },
    "diag_4a__swap_unknown_name__vor_smiles__5uM": {
        "arm_label": "unknown_name__vor_smiles__5uM",
        "display_name": "Unknown compound + Vorinostat SMILES (5 uM) [Structural]",
        "role": "structural_only",
    },
    "diag_4a__swap_vor_name__vor_smiles__5000uM": {
        "arm_label": "vor_name__vor_smiles__5000uM",
        "display_name": "Vorinostat name + Vorinostat SMILES (5000 uM) [Conc Ctrl]",
        "role": "conc_control",
    },
    "diag_4a__butyrate_form_sodium_salt__5000uM": {
        "arm_label": "sodium_butyrate__salt_smiles__5000uM",
        "display_name": "Sodium butyrate + CCCC(=O)[O-].[Na+] (5000 uM) [Salt]",
        "role": "butyrate_form",
    },
    "diag_4a__butyrate_form_noncanonical__5000uM": {
        "arm_label": "butyric_acid__noncan_smiles__5000uM",
        "display_name": "Butyric acid + O=C(O)CCC (5000 uM) [Non-Canonical]",
        "role": "butyrate_form",
    },
    "random_smiles_control": {
        "arm_label": "random_smiles_control__gate1",
        "display_name": "Random Decoy SMILES (50 uM) [Gate 1]",
        "role": "negative_control",
    },
}

ARM_4B_LADDER_META: list[tuple[str, str, str, str]] = [
    ("vorinostat_positive_control", "Vorinostat (5 uM) [Gate 1]", "Hydroxamate HDACi", "l1000"),
    ("diag_4b__panobinostat__1uM", "Panobinostat (1 uM)", "Hydroxamate HDACi", "tahoe,l1000,sciplex"),
    ("diag_4b__belinostat__1uM", "Belinostat (1 uM)", "Hydroxamate HDACi", "tahoe,l1000,sciplex"),
    ("diag_4b__trichostatin_a__1uM", "Trichostatin A (1 uM)", "Hydroxamate HDACi", "l1000,sciplex"),
    ("diag_4b__tacedinaline__5uM", "Tacedinaline (5 uM)", "Benzamide HDACi", "l1000,sciplex"),
    ("diag_4b__sodium_phenylbutyrate__1000uM", "Sodium Phenylbutyrate (1000 uM)", "Aromatic Carboxylic HDACi", "l1000,sciplex"),
    ("diag_4b__valproic_acid__1000uM", "Valproic acid (1000 uM)", "Branched C8 Carboxylic HDACi", "l1000,sciplex"),
    ("diag_4b__valerate__5000uM", "Valeric acid (5000 uM)", "Zero-Shot C5 SCFA", "none (zero_shot)"),
    ("target", "Butyric acid (5–10 mM) [Gate 1]", "Zero-Shot C4 SCFA", "none (zero_shot)"),
    ("diag_4a__butyrate_form_sodium_salt__5000uM", "Sodium butyrate salt (5000 uM)", "Zero-Shot C4 SCFA Salt", "none (zero_shot)"),
    ("random_smiles_control", "Random Decoy SMILES [Gate 1]", "Negative Decoy", "none (decoy)"),
]


def _signed_set(up: Sequence[str], dn: Sequence[str]) -> set[str]:
    return {*(f"+{str(g).upper()}" for g in up), *(f"-{str(g).upper()}" for g in dn)}


def _signed_jaccard(
    pred_a: tuple[Sequence[str], Sequence[str]] | None,
    pred_b: tuple[Sequence[str], Sequence[str]] | None,
) -> float:
    if pred_a is None or pred_b is None:
        return float("nan")
    sa = _signed_set(*pred_a)
    sb = _signed_set(*pred_b)
    union = sa | sb
    if not union:
        return float("nan")
    return float(len(sa & sb) / len(union))


def compute_2x2_causal_decomposition(
    arm_summary_df: pd.DataFrame,
    metrics: Sequence[str] = (
        "sign_acc_top50",
        "weighted_spearman",
        "de_precision_at_50",
        "pathway_nes_spearman",
        "kendall_w",
    ),
) -> pd.DataFrame:
    """Compute exact 2x2 factorial main effects (Name vs SMILES) & interaction term.

    Uses the four 2x2 cells:
      - VV: vor_name__vor_smiles__5uM
      - VB: vor_name__but_smiles__5uM
      - BV: but_name__vor_smiles__5uM
      - BB: but_name__but_smiles__gate1

    Name main effect   = ((VV + VB) / 2) - ((BV + BB) / 2)
    SMILES main effect = ((VV + BV) / 2) - ((VB + BB) / 2)
    Interaction        = (VV - VB) - (BV - BB)
    """
    by_label = {str(r["arm_label"]): r for _, r in arm_summary_df.iterrows()}
    rows: list[dict[str, Any]] = []
    for m in metrics:
        if m not in arm_summary_df.columns:
            continue
        vv = float(by_label["vor_name__vor_smiles__5uM"][m]) if "vor_name__vor_smiles__5uM" in by_label else float("nan")
        vb = float(by_label["vor_name__but_smiles__5uM"][m]) if "vor_name__but_smiles__5uM" in by_label else float("nan")
        bv = float(by_label["but_name__vor_smiles__5uM"][m]) if "but_name__vor_smiles__5uM" in by_label else float("nan")
        bb = float(by_label["but_name__but_smiles__gate1"][m]) if "but_name__but_smiles__gate1" in by_label else float("nan")

        name_eff = 0.5 * ((vv + vb) - (bv + bb))
        smiles_eff = 0.5 * ((vv + bv) - (vb + bb))
        interaction = (vv - vb) - (bv - bb)
        denom = abs(name_eff) + abs(smiles_eff)
        name_share = abs(name_eff) / denom if np.isfinite(denom) and denom > 1e-12 else float("nan")
        smiles_share = abs(smiles_eff) / denom if np.isfinite(denom) and denom > 1e-12 else float("nan")

        rows.append(
            {
                "metric": m,
                "cell_VV_vor_name_vor_smiles": vv,
                "cell_VB_vor_name_but_smiles": vb,
                "cell_BV_but_name_vor_smiles": bv,
                "cell_BB_but_name_but_smiles": bb,
                "name_main_effect": name_eff,
                "smiles_main_effect": smiles_eff,
                "interaction_term": interaction,
                "name_relative_share": name_share,
                "smiles_relative_share": smiles_share,
            }
        )
    return pd.DataFrame(rows)


def _load_jsonl(path: Path) -> list[dict[str, Any]]:
    records: list[dict[str, Any]] = []
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            records.append(json.loads(s))
    return records


def _evaluate_consensus_against_gt(
    recs: list[dict[str, Any]],
    gt_df: pd.DataFrame,
    candidate_vocab: Sequence[str],
) -> tuple[dict[str, Any], tuple[list[str], list[str]]]:
    valid_recs = [r for r in recs if not r.get("parse_failed", False)]
    runs = [(r.get("up_genes", []), r.get("down_genes", [])) for r in valid_recs]
    stab = compute_repeat_stability(runs, min_recall=0.60)
    c_up = stab["consensus_up"]
    c_dn = stab["consensus_down"]

    sa = compute_sign_accuracy(c_up, c_dn, gt_df, ks=(20, 50, 100))
    ws = compute_weighted_spearman(c_up, c_dn, gt_df)
    dr = compute_de_recovery_metrics(c_up, c_dn, gt_df, candidate_genes=candidate_vocab, top_k=50)
    pw = compute_pathway_nes_concordance(c_up, c_dn, gt_df, min_genes=4)

    metrics = {
        "n_repeats_total": len(recs),
        "n_repeats_valid": len(valid_recs),
        "parse_fail_rate": float(1.0 - len(valid_recs) / max(len(recs), 1)),
        "mean_gen_tokens": float(np.mean([r.get("generated_tokens", 0) for r in recs])) if recs else float("nan"),
        "n_consensus_up": stab["n_consensus_up"],
        "n_consensus_down": stab["n_consensus_down"],
        "mean_pairwise_jaccard": stab["mean_pairwise_jaccard"],
        "kendall_w": stab["kendall_w"],
        "sign_acc_top20": sa["sign_acc_top20"],
        "sign_acc_top50": sa["sign_acc_top50"],
        "sign_acc_top100": sa["sign_acc_top100"],
        "weighted_spearman": ws["weighted_spearman"],
        "de_precision_at_50": dr["de_precision_at_50"],
        "de_recall_at_50": dr["de_recall_at_50"],
        "de_enrichment_or_at_50": dr["de_enrichment_or_at_50"],
        "de_auroc_expressed_vocab": dr["de_auroc_expressed_vocab"],
        "de_auprc": dr["de_auprc"],
        "pathway_nes_spearman": pw["pathway_nes_spearman"],
        "pathway_sign_acc": pw["pathway_sign_acc"],
    }
    return metrics, (c_up, c_dn)


def _fmt(val: Any, digits: int = 3) -> str:
    if val is None or (isinstance(val, float) and not np.isfinite(val)):
        return "NA"
    if isinstance(val, (int, np.integer)):
        return str(int(val))
    return f"{float(val):.{digits}f}"


def _render_pivot_b_markdown(
    summary: dict[str, Any],
    df_4a: pd.DataFrame,
    df_4a_eff: pd.DataFrame,
    df_4b: pd.DataFrame,
    df_4c: pd.DataFrame,
    cu_note: str | None = None,
) -> str:
    lines: list[str] = [
        "# PIVOT-B Causal Dissection Diagnostic Report (450-Prompt Evaluation)",
        "",
        "## 1. Inference Telemetry & Integrity",
        f"- **Diagnostic records evaluated:** `{summary['n_diagnostic_records']}`",
        f"- **Parse-failed records:** `{summary['parse_fail_records']}`",
        f"- **Mean `+GENE`/`-GENE` parse success rate:** `{_fmt(summary['parse_success_rate_mean'], 6)}`",
        f"- **Generated tokens (`min / median / max`):** `{summary['generated_tokens_min']} / {summary['generated_tokens_median']} / {summary['generated_tokens_max']}`",
        f"- **Paired Gate 1 baseline source:** `{summary['gate1_jsonl']}`",
        f"- **Output tables directory:** `{summary['output_tables_dir']}`",
    ]
    if cu_note:
        lines.append(f"- **Colab GPU / CU Telemetry:** {cu_note}")

    lines += [
        "",
        "## 2. Sub-Experiment 4a: Name vs. SMILES 2×2 Causal Decomposition (Lexical vs. Structural Probe)",
        "",
        "Evaluated across 6 matched epithelial butyrate cells (`GSE200309__butyrate_10mM` & `GSE298547__Caco2_16h_butyrate`; `mode_b_tahoe` `split_0/1` + `mode_a_zero_shift` `split_0`).",
        "",
        "### 2-1. Arm-Level Performance & Consensus Overlap with Intact Vorinostat / Butyrate",
        "| Arm | Role | Cells (`n`) | SignAcc@50 | W-Spearman | Prec@50 | Fisher OR@50 | Vocab AUROC | Pathway NES r | Kendall's W | Jaccard vs Vor | Jaccard vs But |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for _, r in df_4a.iterrows():
        lines.append(
            f"| {r['display_name']} | `{r['role']}` | {int(r['n_cells'])} | "
            f"{_fmt(r['sign_acc_top50'])} | {_fmt(r['weighted_spearman'])} | {_fmt(r['de_precision_at_50'])} | "
            f"{_fmt(r['de_enrichment_or_at_50'], 2)} | {_fmt(r['de_auroc_expressed_vocab'])} | "
            f"{_fmt(r['pathway_nes_spearman'])} | {_fmt(r['kendall_w'])} | "
            f"{_fmt(r['jaccard_vs_vorinostat'])} | {_fmt(r['jaccard_vs_butyrate'])} |"
        )

    lines += [
        "",
        "### 2-2. Exact 2×2 Main-Effect Decomposition (`Drug name` vs. `Drug SMILES`)",
        "| Metric | VV (`Vor+Vor`) | VB (`VorName+ButSMI`) | BV (`ButName+VorSMI`) | BB (`But+But`) | **Name Main Effect** | **SMILES Main Effect** | Interaction | Name Share | SMILES Share |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for _, r in df_4a_eff.iterrows():
        lines.append(
            f"| `{r['metric']}` | {_fmt(r['cell_VV_vor_name_vor_smiles'])} | {_fmt(r['cell_VB_vor_name_but_smiles'])} | "
            f"{_fmt(r['cell_BV_but_name_vor_smiles'])} | {_fmt(r['cell_BB_but_name_but_smiles'])} | "
            f"**{_fmt(r['name_main_effect'])}** | **{_fmt(r['smiles_main_effect'])}** | "
            f"{_fmt(r['interaction_term'])} | {_fmt(r['name_relative_share'], 2)} | {_fmt(r['smiles_relative_share'], 2)} |"
        )

    lines += [
        "",
        "## 3. Sub-Experiment 4b: In-Distribution Carboxylic Acid & HDACi Structural Boundary Ladder",
        "",
        "Ranked by `W-Spearman` against real epithelial butyrate Ground Truth DEGs across the same 6 matched cells:",
        "",
        "| Compound | Chemical Class | Training Corpora | Cells (`n`) | SignAcc@50 | W-Spearman | Prec@50 | Fisher OR@50 | Vocab AUROC | Pathway NES r | Kendall's W | Jaccard vs Vor |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for _, r in df_4b.iterrows():
        lines.append(
            f"| {r['display_name']} | {r['chem_class']} | `{r['training_corpora']}` | {int(r['n_cells'])} | "
            f"{_fmt(r['sign_acc_top50'])} | {_fmt(r['weighted_spearman'])} | {_fmt(r['de_precision_at_50'])} | "
            f"{_fmt(r['de_enrichment_or_at_50'], 2)} | {_fmt(r['de_auroc_expressed_vocab'])} | "
            f"{_fmt(r['pathway_nes_spearman'])} | {_fmt(r['kendall_w'])} | {_fmt(r['jaccard_vs_vorinostat'])} |"
        )

    lines += [
        "",
        "## 4. Sub-Experiment 4c: Entinostat Concentration-Matched Check (`1 uM` Actual vs. Gate 1 `5 uM`)",
        "",
        "Paired across all 3 Split-Control splits (`split_0`, `split_1`, `split_2`) on `GSE298547__HCT116_HPLM_24h_entinostat`:",
        "",
        "| Mode | Splits | `1 uM` SignAcc@50 | `5 uM` SignAcc@50 | Δ SignAcc@50 | `1 uM` W-r | `5 uM` W-r | Δ W-r | `1 uM` Prec@50 | `5 uM` Prec@50 | `1 uM` Pathway NES r | `5 uM` Pathway NES r | `1 uM` Kendall's W | `1 uM vs 5 uM` Jaccard |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for _, r in df_4c.iterrows():
        lines.append(
            f"| `{r['mode']}` | {int(r['n_splits'])} | {_fmt(r['sign_acc_top50_1uM'])} | {_fmt(r['sign_acc_top50_5uM'])} | "
            f"{_fmt(r['delta_sign_acc_top50'])} | {_fmt(r['weighted_spearman_1uM'])} | {_fmt(r['weighted_spearman_5uM'])} | "
            f"{_fmt(r['delta_weighted_spearman'])} | {_fmt(r['de_precision_at_50_1uM'])} | {_fmt(r['de_precision_at_50_5uM'])} | "
            f"{_fmt(r['pathway_nes_spearman_1uM'])} | {_fmt(r['pathway_nes_spearman_5uM'])} | "
            f"{_fmt(r['kendall_w_1uM'])} | {_fmt(r['consensus_jaccard_1uM_vs_5uM'])} |"
        )

    lines.append("")
    return "\n".join(lines)


def evaluate_pivot_b_directory(
    processed_dir: Path = DEFAULT_PROCESSED_DIR,
    diagnostic_jsonl: Path | None = None,
    gate1_jsonl: Path | None = None,
    markdown_report_path: Path | None = DEFAULT_PIVOT_B_REPORT,
    cu_note: str | None = None,
) -> dict[str, Any]:
    """Run paired PIVOT-B diagnostic evaluation (4a, 4b, 4c) against Gate 1 baselines."""
    diag_path = diagnostic_jsonl if diagnostic_jsonl is not None else (processed_dir / "inference_outputs" / "pivot_b_diagnostic_outputs.jsonl")
    g1_path = gate1_jsonl if gate1_jsonl is not None else (processed_dir / "inference_outputs" / "gate1_outputs.jsonl")
    if not diag_path.exists():
        raise FileNotFoundError(f"Diagnostic output JSONL not found: {diag_path}")
    if not g1_path.exists():
        raise FileNotFoundError(f"Gate 1 baseline output JSONL not found: {g1_path}")

    deg_dir = processed_dir / "ground_truth_degs"
    base_dir = processed_dir / "baselines"
    out_dir = processed_dir / "eval_tables" / "pivot_b"
    out_dir.mkdir(parents=True, exist_ok=True)

    diag_recs = _load_jsonl(diag_path)
    g1_recs = _load_jsonl(g1_path)

    # Index Gate 1 target records by (contrast_id, split_id, mode)
    # and Gate 1 shared control records by (control_group_key, split_id, mode, control_arm)
    g1_target: dict[tuple[str, str, str], list[dict[str, Any]]] = defaultdict(list)
    g1_ctrl: dict[tuple[str, str, str, str], list[dict[str, Any]]] = defaultdict(list)
    g1_contrast_to_cgk: dict[str, str] = {}
    for r in g1_recs:
        arm = str(r["control_arm"])
        cid_g1 = str(r["contrast_id"])
        cgk_g1 = str(r["control_group_key"])
        g1_contrast_to_cgk[cid_g1] = cgk_g1
        if arm == "target":
            g1_target[(cid_g1, str(r["split_id"]), str(r["mode"]))].append(r)
        else:
            g1_ctrl[(cgk_g1, str(r["split_id"]), str(r["mode"]), arm)].append(r)

    # Index diagnostic records by (contrast_id, split_id, mode, control_arm)
    diag_groups: dict[tuple[str, str, str, str], list[dict[str, Any]]] = defaultdict(list)
    cell_cgk: dict[tuple[str, str, str], str] = {}
    for r in diag_recs:
        cid = str(r["contrast_id"])
        sp = str(r["split_id"])
        mode = str(r["mode"])
        arm = str(r["control_arm"])
        diag_groups[(cid, sp, mode, arm)].append(r)
        cell_cgk[(cid, sp, mode)] = str(r["control_group_key"])

    gt_cache: dict[tuple[str, str], pd.DataFrame] = {}
    vocab_cache: dict[tuple[str, str, str], list[str]] = {}

    def _get_gt(cid: str, sp: str) -> pd.DataFrame:
        k = (cid, sp)
        if k not in gt_cache:
            gt_cache[k] = pd.read_parquet(deg_dir / f"{cid}__{sp}.parquet")
        return gt_cache[k]

    def _get_vocab(cid: str, sp: str, mode: str) -> list[str]:
        k = (cid, sp, mode)
        if k not in vocab_cache:
            payload = json.loads((base_dir / f"{cid}__{sp}.json").read_text(encoding="utf-8"))
            src = list(payload.get("source_genes", []))
            if mode.startswith("mode_b_"):
                rk = mode.replace("mode_b_", "")
                mg = list(payload.get("mode_b_genes", {}).get(rk, []))
            else:
                mg = src
            vocab_cache[k] = list(dict.fromkeys([*src, *mg]))
        return vocab_cache[k]

    # Collect epithelial cells (non-entinostat) and entinostat cells present in diagnostic outputs
    epithelial_cells = sorted({(c, s, m) for (c, s, m, _) in diag_groups if "entinostat" not in c.lower()})
    entinostat_cells = sorted({(c, s, m) for (c, s, m, _) in diag_groups if "entinostat" in c.lower()})

    per_split_rows: list[dict[str, Any]] = []
    consensus_map: dict[tuple[str, str, str, str], tuple[list[str], list[str]]] = {}

    # 1. Evaluate all epithelial cells across Gate 1 baseline arms + all 4a/4b diagnostic arms
    for cid, sp, mode in epithelial_cells:
        cgk = g1_contrast_to_cgk.get(cid, cell_cgk[(cid, sp, mode)])
        gt_df = _get_gt(cid, sp)
        vocab = _get_vocab(cid, sp, mode)

        # Gate 1 baseline arms on this exact cell
        baseline_arm_recs: dict[str, list[dict[str, Any]]] = {
            "target": g1_target.get((cid, sp, mode), []),
            "vorinostat_positive_control": g1_ctrl.get((cgk, sp, mode, "vorinostat_positive_control"), []),
            "random_smiles_control": g1_ctrl.get((cgk, sp, mode, "random_smiles_control"), []),
        }
        for arm_name, recs in baseline_arm_recs.items():
            if not recs:
                continue
            met, cons = _evaluate_consensus_against_gt(recs, gt_df, vocab)
            consensus_map[(cid, sp, mode, arm_name)] = cons
            per_split_rows.append(
                {
                    "source": "gate1_baseline",
                    "diagnostic_experiment": "gate1_baseline",
                    "contrast_id": cid,
                    "split_id": sp,
                    "mode": mode,
                    "control_arm": arm_name,
                    "compound_id": str(recs[0].get("compound_id", arm_name)),
                    **met,
                }
            )

        # All diagnostic arms on this cell
        for (dc, ds, dm, arm_name), recs in sorted(diag_groups.items()):
            if (dc, ds, dm) != (cid, sp, mode):
                continue
            met, cons = _evaluate_consensus_against_gt(recs, gt_df, vocab)
            consensus_map[(cid, sp, mode, arm_name)] = cons
            exp_name = str(recs[0].get("diagnostic_experiment", "diag_4a" if arm_name.startswith("diag_4a") else "diag_4b"))
            per_split_rows.append(
                {
                    "source": "pivot_b_diagnostic",
                    "diagnostic_experiment": exp_name,
                    "contrast_id": cid,
                    "split_id": sp,
                    "mode": mode,
                    "control_arm": arm_name,
                    "compound_id": str(recs[0].get("compound_id", arm_name)),
                    **met,
                }
            )

    # 2. Evaluate Entinostat 4c cells (1 uM diagnostic vs Gate 1 5 uM target)
    ent_split_rows: list[dict[str, Any]] = []
    for cid, sp, mode in entinostat_cells:
        gt_df = _get_gt(cid, sp)
        vocab = _get_vocab(cid, sp, mode)
        recs_1u = diag_groups.get((cid, sp, mode, "diag_4c__entinostat_1uM_matched"), [])
        recs_5u = g1_target.get((cid, sp, mode), [])
        if not recs_1u or not recs_5u:
            continue
        m1, c1 = _evaluate_consensus_against_gt(recs_1u, gt_df, vocab)
        m5, c5 = _evaluate_consensus_against_gt(recs_5u, gt_df, vocab)
        j_1_5 = _signed_jaccard(c1, c5)

        per_split_rows.append(
            {
                "source": "pivot_b_diagnostic",
                "diagnostic_experiment": "4c_entinostat_1uM_conc_check",
                "contrast_id": cid,
                "split_id": sp,
                "mode": mode,
                "control_arm": "diag_4c__entinostat_1uM_matched",
                "compound_id": "entinostat_1uM",
                **m1,
            }
        )
        per_split_rows.append(
            {
                "source": "gate1_baseline",
                "diagnostic_experiment": "gate1_baseline",
                "contrast_id": cid,
                "split_id": sp,
                "mode": mode,
                "control_arm": "entinostat_5uM_gate1",
                "compound_id": "entinostat_5uM",
                **m5,
            }
        )
        ent_split_rows.append(
            {
                "contrast_id": cid,
                "split_id": sp,
                "mode": mode,
                "sign_acc_top50_1uM": m1["sign_acc_top50"],
                "sign_acc_top50_5uM": m5["sign_acc_top50"],
                "delta_sign_acc_top50": m1["sign_acc_top50"] - m5["sign_acc_top50"],
                "weighted_spearman_1uM": m1["weighted_spearman"],
                "weighted_spearman_5uM": m5["weighted_spearman"],
                "delta_weighted_spearman": m1["weighted_spearman"] - m5["weighted_spearman"],
                "de_precision_at_50_1uM": m1["de_precision_at_50"],
                "de_precision_at_50_5uM": m5["de_precision_at_50"],
                "pathway_nes_spearman_1uM": m1["pathway_nes_spearman"],
                "pathway_nes_spearman_5uM": m5["pathway_nes_spearman"],
                "kendall_w_1uM": m1["kendall_w"],
                "kendall_w_5uM": m5["kendall_w"],
                "consensus_jaccard_1uM_vs_5uM": j_1_5,
            }
        )

    # Add cross-arm consensus Jaccard overlap vs intact Vorinostat & Butyrate on epithelial rows
    for row in per_split_rows:
        cid, sp, mode, arm = row["contrast_id"], row["split_id"], row["mode"], row["control_arm"]
        if (cid, sp, mode, arm) in consensus_map:
            row["jaccard_vs_vorinostat"] = _signed_jaccard(
                consensus_map[(cid, sp, mode, arm)],
                consensus_map.get((cid, sp, mode, "vorinostat_positive_control")),
            )
            row["jaccard_vs_butyrate"] = _signed_jaccard(
                consensus_map[(cid, sp, mode, arm)],
                consensus_map.get((cid, sp, mode, "target")),
            )
        else:
            row["jaccard_vs_vorinostat"] = float("nan")
            row["jaccard_vs_butyrate"] = float("nan")

    per_split_df = pd.DataFrame(per_split_rows)
    per_split_df.to_csv(out_dir / "pivot_b_per_split_metrics.csv", index=False)

    # 3. Assemble 4a summary table & 2x2 causal main-effect decomposition
    epi_df = per_split_df[per_split_df["contrast_id"].isin({c for c, _, _ in epithelial_cells})].copy()
    agg_cols = [
        "sign_acc_top20",
        "sign_acc_top50",
        "sign_acc_top100",
        "weighted_spearman",
        "de_precision_at_50",
        "de_recall_at_50",
        "de_enrichment_or_at_50",
        "de_auroc_expressed_vocab",
        "de_auprc",
        "pathway_nes_spearman",
        "mean_pairwise_jaccard",
        "kendall_w",
        "jaccard_vs_vorinostat",
        "jaccard_vs_butyrate",
    ]
    rows_4a: list[dict[str, Any]] = []
    for arm_key, meta in ARM_4A_META.items():
        sub = epi_df[epi_df["control_arm"] == arm_key]
        if sub.empty:
            continue
        r_dict: dict[str, Any] = {
            "control_arm": arm_key,
            "arm_label": meta["arm_label"],
            "display_name": meta["display_name"],
            "role": meta["role"],
            "n_cells": int(len(sub)),
        }
        for col in agg_cols:
            r_dict[col] = float(sub[col].mean())
        rows_4a.append(r_dict)
    df_4a = pd.DataFrame(rows_4a)
    df_4a.to_csv(out_dir / "pivot_b_4a_name_smiles_2x2.csv", index=False)

    df_4a_eff = compute_2x2_causal_decomposition(df_4a)
    df_4a_eff.to_csv(out_dir / "pivot_b_4a_causal_effects.csv", index=False)

    # 4. Assemble 4b structural boundary ladder (sorted by W-Spearman descending)
    rows_4b: list[dict[str, Any]] = []
    for arm_key, display_name, chem_class, corpora in ARM_4B_LADDER_META:
        sub = epi_df[epi_df["control_arm"] == arm_key]
        if sub.empty:
            continue
        r_dict = {
            "control_arm": arm_key,
            "display_name": display_name,
            "chem_class": chem_class,
            "training_corpora": corpora,
            "n_cells": int(len(sub)),
        }
        for col in agg_cols:
            r_dict[col] = float(sub[col].mean())
        rows_4b.append(r_dict)
    df_4b = pd.DataFrame(rows_4b).sort_values("weighted_spearman", ascending=False).reset_index(drop=True)
    df_4b.to_csv(out_dir / "pivot_b_4b_hdaci_boundary_ladder.csv", index=False)

    # 5. Assemble 4c Entinostat 1 uM vs 5 uM summary per mode
    ent_split_df = pd.DataFrame(ent_split_rows)
    if not ent_split_df.empty:
        num_ent_cols = [c for c in ent_split_df.columns if c not in ("contrast_id", "split_id", "mode")]
        df_4c = ent_split_df.groupby("mode", as_index=False)[num_ent_cols].mean()
        n_sp_map = ent_split_df.groupby("mode")["split_id"].nunique().to_dict()
        df_4c.insert(1, "n_splits", df_4c["mode"].map(n_sp_map))
    else:
        df_4c = pd.DataFrame()
    df_4c.to_csv(out_dir / "pivot_b_4c_entinostat_conc_check.csv", index=False)

    summary = {
        "n_diagnostic_records": len(diag_recs),
        "parse_fail_records": int(sum(1 for r in diag_recs if r.get("parse_failed", False))),
        "parse_success_rate_mean": float(np.mean([r.get("parse_success_rate", 0.0) for r in diag_recs])) if diag_recs else 0.0,
        "generated_tokens_min": int(min(r.get("generated_tokens", 0) for r in diag_recs)) if diag_recs else 0,
        "generated_tokens_median": int(np.median([r.get("generated_tokens", 0) for r in diag_recs])) if diag_recs else 0,
        "generated_tokens_max": int(max(r.get("generated_tokens", 0) for r in diag_recs)) if diag_recs else 0,
        "gate1_jsonl": str(g1_path),
        "output_tables_dir": str(out_dir),
        "causal_2x2_effects": df_4a_eff.to_dict(orient="records"),
        "entinostat_1uM_vs_5uM": df_4c.to_dict(orient="records"),
    }
    (out_dir / "pivot_b_eval_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False),
        encoding="utf-8",
    )

    if markdown_report_path is not None:
        md = _render_pivot_b_markdown(
            summary=summary,
            df_4a=df_4a,
            df_4a_eff=df_4a_eff,
            df_4b=df_4b,
            df_4c=df_4c,
            cu_note=cu_note,
        )
        markdown_report_path.parent.mkdir(parents=True, exist_ok=True)
        markdown_report_path.write_text(md, encoding="utf-8")

    return summary


def evaluate_negctrl_4d(
    processed_dir: Path = DEFAULT_PROCESSED_DIR,
    negctrl_jsonl: Path | None = None,
    gate1_jsonl: Path | None = None,
    output_csv: Path | None = None,
    mirror_csv: Path | None = None,
    cu_note: str | None = None,
) -> dict[str, Any]:
    """Evaluate Sub-Experiment 4d non-HDACi negative controls strictly side-by-side on split_0."""
    neg_path = negctrl_jsonl if negctrl_jsonl is not None else (processed_dir / "inference_outputs" / "pivot_b_negctrl_4d_outputs.jsonl")
    g1_path = gate1_jsonl if gate1_jsonl is not None else (processed_dir / "inference_outputs" / "gate1_outputs.jsonl")
    if not neg_path.exists():
        raise FileNotFoundError(f"4d negative-control output JSONL not found: {neg_path}")
    if not g1_path.exists():
        raise FileNotFoundError(f"Gate 1 baseline output JSONL not found: {g1_path}")

    deg_dir = processed_dir / "ground_truth_degs"
    base_dir = processed_dir / "baselines"
    out_dir = processed_dir / "eval_tables" / "pivot_b"
    out_dir.mkdir(parents=True, exist_ok=True)
    csv_path = output_csv if output_csv is not None else (processed_dir / "eval_tables" / "manuscript" / "table_negctrl_4d.csv")
    csv_path.parent.mkdir(parents=True, exist_ok=True)

    neg_recs = _load_jsonl(neg_path)
    g1_recs = _load_jsonl(g1_path)

    # Index 4d outputs by (control_group_key, split_id, mode, control_arm)
    neg_by_cgk: dict[tuple[str, str, str, str], list[dict[str, Any]]] = defaultdict(list)
    covered_slots: set[tuple[str, str, str]] = set()
    for r in neg_recs:
        cgk = str(r["control_group_key"])
        sp = str(r["split_id"])
        mode = str(r["mode"])
        arm = str(r["control_arm"])
        neg_by_cgk[(cgk, sp, mode, arm)].append(r)
        covered_slots.add((cgk, sp, mode))

    # Index Gate 1 target & shared controls
    g1_target: dict[tuple[str, str, str], list[dict[str, Any]]] = defaultdict(list)
    g1_ctrl: dict[tuple[str, str, str, str], list[dict[str, Any]]] = defaultdict(list)
    contrast_meta: dict[str, dict[str, str]] = {}
    for r in g1_recs:
        arm = str(r["control_arm"])
        cid = str(r["contrast_id"])
        cgk = str(r["control_group_key"])
        sp = str(r["split_id"])
        mode = str(r["mode"])
        if arm == "target":
            g1_target[(cid, sp, mode)].append(r)
            if cid not in contrast_meta:
                contrast_meta[cid] = {
                    "cohort": str(r.get("cohort", "")),
                    "control_group_key": cgk,
                    "compound_id": str(r.get("compound_id", "")),
                    "leakage_tier": str(r.get("leakage_tier", "")),
                }
        else:
            g1_ctrl[(cgk, sp, mode, arm)].append(r)

    def _classify_group(compound_id: str, leakage_tier: str) -> str:
        if leakage_tier == "tier3_strict_zero_shot" and compound_id in HDACI_SCFA_COMPOUNDS:
            return "hdaci_scfa"
        if leakage_tier == "tier3_strict_zero_shot" and compound_id in NON_HDACI_TIER3_COMPOUNDS:
            return "non_hdaci_tier3"
        if leakage_tier == "tier1_exact_in_dist":
            return "tier1_positive_control"
        return "combinatorial_other"

    gt_cache: dict[tuple[str, str], pd.DataFrame] = {}
    vocab_cache: dict[tuple[str, str, str], list[str]] = {}

    def _get_gt(cid: str, sp: str) -> pd.DataFrame:
        k = (cid, sp)
        if k not in gt_cache:
            gt_cache[k] = pd.read_parquet(deg_dir / f"{cid}__{sp}.parquet")
        return gt_cache[k]

    def _get_vocab(cid: str, sp: str, mode: str) -> list[str]:
        k = (cid, sp, mode)
        if k not in vocab_cache:
            payload = json.loads((base_dir / f"{cid}__{sp}.json").read_text(encoding="utf-8"))
            src = list(payload.get("source_genes", []))
            if mode.startswith("mode_b_"):
                rk = mode.replace("mode_b_", "")
                mg = list(payload.get("mode_b_genes", {}).get(rk, []))
            else:
                mg = src
            vocab_cache[k] = list(dict.fromkeys([*src, *mg]))
        return vocab_cache[k]

    # Evaluate every Gate 1 contrast whose (control_group_key, split_id, mode) is covered by 4d
    long_rows: list[dict[str, Any]] = []
    for cid, meta in sorted(contrast_meta.items()):
        cgk = meta["control_group_key"]
        for slot_cgk, sp, mode in sorted(covered_slots):
            if slot_cgk != cgk:
                continue
            target_recs = g1_target.get((cid, sp, mode), [])
            if not target_recs:
                continue

            gt_df = _get_gt(cid, sp)
            vocab = _get_vocab(cid, sp, mode)
            grp = _classify_group(meta["compound_id"], meta["leakage_tier"])

            arm_recs_map: dict[str, list[dict[str, Any]]] = {
                "vorinostat_positive_control": g1_ctrl.get((cgk, sp, mode, "vorinostat_positive_control"), []),
                "diag_4d__trametinib__1uM": neg_by_cgk.get((cgk, sp, mode, "diag_4d__trametinib__1uM"), []),
                "diag_4d__5fu__5uM": neg_by_cgk.get((cgk, sp, mode, "diag_4d__5fu__5uM"), []),
                "target": target_recs,
                "random_smiles_control": g1_ctrl.get((cgk, sp, mode, "random_smiles_control"), []),
            }
            cons_by_arm: dict[str, tuple[list[str], list[str]]] = {}
            metrics_by_arm: dict[str, dict[str, Any]] = {}
            for arm_key, _ in NEGCTRL_4D_ARMS_ORDER:
                recs = arm_recs_map.get(arm_key, [])
                if not recs:
                    continue
                met, cons = _evaluate_consensus_against_gt(recs, gt_df, vocab)
                cons_by_arm[arm_key] = cons
                metrics_by_arm[arm_key] = met

            target_wr = metrics_by_arm.get("target", {}).get("weighted_spearman", float("nan"))
            for arm_key, arm_label in NEGCTRL_4D_ARMS_ORDER:
                if arm_key not in metrics_by_arm:
                    continue
                met = metrics_by_arm[arm_key]
                j_vor = _signed_jaccard(cons_by_arm[arm_key], cons_by_arm.get("vorinostat_positive_control"))
                j_tgt = _signed_jaccard(cons_by_arm[arm_key], cons_by_arm.get("target"))
                long_rows.append(
                    {
                        "contrast_id": cid,
                        "cohort": meta["cohort"],
                        "control_group_key": cgk,
                        "compound_id": meta["compound_id"],
                        "leakage_tier": meta["leakage_tier"],
                        "contrast_group": grp,
                        "split_id": sp,
                        "mode": mode,
                        "control_arm": arm_key,
                        "arm_label": arm_label,
                        "weighted_spearman": met["weighted_spearman"],
                        "sign_acc_top50": met["sign_acc_top50"],
                        "de_precision_at_50": met["de_precision_at_50"],
                        "de_enrichment_or_at_50": met["de_enrichment_or_at_50"],
                        "de_auroc_expressed_vocab": met["de_auroc_expressed_vocab"],
                        "pathway_nes_spearman": met["pathway_nes_spearman"],
                        "kendall_w": met["kendall_w"],
                        "jaccard_vs_vorinostat": j_vor,
                        "jaccard_vs_target": j_tgt,
                        "positive_wspearman": bool(np.isfinite(met["weighted_spearman"]) and met["weighted_spearman"] > 0.0),
                        "beats_target_wspearman": bool(
                            np.isfinite(met["weighted_spearman"])
                            and np.isfinite(target_wr)
                            and met["weighted_spearman"] > target_wr
                        ),
                    }
                )

    df_long = pd.DataFrame(long_rows)
    df_long.to_csv(csv_path, index=False)
    if mirror_csv is not None:
        mirror_csv.parent.mkdir(parents=True, exist_ok=True)
        df_long.to_csv(mirror_csv, index=False)

    # Group summaries
    group_summaries: dict[str, list[dict[str, Any]]] = {}
    for grp_name in ("hdaci_scfa", "non_hdaci_tier3", "tier1_positive_control", "combinatorial_other"):
        gsub = df_long[df_long["contrast_group"] == grp_name]
        if gsub.empty:
            continue
        arm_rows: list[dict[str, Any]] = []
        for arm_key, arm_label in NEGCTRL_4D_ARMS_ORDER:
            asub = gsub[gsub["control_arm"] == arm_key]
            if asub.empty:
                continue
            arm_rows.append(
                {
                    "control_arm": arm_key,
                    "arm_label": arm_label,
                    "n_contrasts": int(len(asub)),
                    "n_positive_wspearman": int(asub["positive_wspearman"].sum()),
                    "n_beats_target_wspearman": int(asub["beats_target_wspearman"].sum()),
                    "mean_weighted_spearman": float(asub["weighted_spearman"].mean()),
                    "mean_sign_acc_top50": float(asub["sign_acc_top50"].mean()),
                    "mean_de_precision_at_50": float(asub["de_precision_at_50"].mean()),
                    "mean_kendall_w": float(asub["kendall_w"].mean()),
                    "mean_jaccard_vs_vorinostat": float(asub["jaccard_vs_vorinostat"].mean()),
                    "mean_jaccard_vs_target": float(asub["jaccard_vs_target"].mean()),
                }
            )
        group_summaries[grp_name] = arm_rows

    summary = {
        "n_negctrl_records": len(neg_recs),
        "parse_fail_records": int(sum(1 for r in neg_recs if r.get("parse_failed", False))),
        "parse_success_rate_mean": float(np.mean([r.get("parse_success_rate", 0.0) for r in neg_recs])) if neg_recs else 0.0,
        "generated_tokens_min": int(min(r.get("generated_tokens", 0) for r in neg_recs)) if neg_recs else 0,
        "generated_tokens_median": int(np.median([r.get("generated_tokens", 0) for r in neg_recs])) if neg_recs else 0,
        "generated_tokens_max": int(max(r.get("generated_tokens", 0) for r in neg_recs)) if neg_recs else 0,
        "covered_control_group_slots": sorted([list(s) for s in covered_slots]),
        "n_covered_contrasts_total": int(df_long["contrast_id"].nunique()) if not df_long.empty else 0,
        "table_csv": str(csv_path),
        "cu_note": cu_note,
        "group_summaries": group_summaries,
    }
    (out_dir / "pivot_b_4d_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False),
        encoding="utf-8",
    )
    return summary


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Evaluate PIVOT-B diagnostic outputs against frozen Gate 1 baselines.")
    parser.add_argument("--processed-dir", type=Path, default=DEFAULT_PROCESSED_DIR)
    parser.add_argument("--diagnostic-jsonl", type=Path, default=None)
    parser.add_argument("--negctrl-4d-jsonl", type=Path, default=None)
    parser.add_argument("--gate1-jsonl", type=Path, default=None)
    parser.add_argument("--markdown-report", type=Path, default=DEFAULT_PIVOT_B_REPORT)
    parser.add_argument("--negctrl-4d-csv", type=Path, default=None)
    parser.add_argument("--mirror-4d-csv", type=Path, default=None)
    parser.add_argument("--cu-note", type=str, default=None)
    args = parser.parse_args(argv)

    if args.negctrl_4d_jsonl is not None:
        summary = evaluate_negctrl_4d(
            processed_dir=args.processed_dir,
            negctrl_jsonl=args.negctrl_4d_jsonl,
            gate1_jsonl=args.gate1_jsonl,
            output_csv=args.negctrl_4d_csv,
            mirror_csv=args.mirror_4d_csv,
            cu_note=args.cu_note,
        )
    else:
        summary = evaluate_pivot_b_directory(
            processed_dir=args.processed_dir,
            diagnostic_jsonl=args.diagnostic_jsonl,
            gate1_jsonl=args.gate1_jsonl,
            markdown_report_path=args.markdown_report,
            cu_note=args.cu_note,
        )
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
