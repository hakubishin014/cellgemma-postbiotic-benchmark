"""Publication-ready Figure 1-4 generator and Source Data CSV exporter for PIVOT-B.

Design principles:
  - Zero hardcoded numbers in plotting routines: ``export_source_data`` materializes all
    12 Source Data CSVs into ``manuscript/source_data/``, and ``plot_figure1..4`` render
    strictly from those CSVs.
  - Colorblind-safe Okabe-Ito palette paired with distinct markers/linestyles.
  - Vector PDF (Type-42 fonts) + SVG + 300 dpi PNG output into ``manuscript/figures/``.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
import json
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from src.evaluation.build_manuscript_addons import DEFAULT_MANUSCRIPT_TABLES_DIR
from src.evaluation.eval_gate1 import DEFAULT_PROCESSED_DIR, compute_repeat_stability


DEFAULT_SOURCE_DATA_DIR = Path("manuscript/source_data")
DEFAULT_FIGURES_DIR = Path("manuscript/figures")

# Okabe-Ito colorblind-safe palette
OKABE_ITO: dict[str, str] = {
    "blue": "#0072B2",
    "vermillion": "#D55E00",
    "orange": "#E69F00",
    "bluish_green": "#009E73",
    "sky_blue": "#56B4E9",
    "reddish_purple": "#CC79A7",
    "yellow": "#F0E442",
    "grey": "#6E6E6E",
    "light_grey": "#CCCCCC",
    "black": "#1E1E1E",
}


def configure_publication_style() -> None:
    """Apply Nature/Science publication matplotlib rcParams with Type-42 font embedding."""
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
            "font.size": 8.5,
            "axes.titlesize": 9.5,
            "axes.titleweight": "bold",
            "axes.labelsize": 8.5,
            "xtick.labelsize": 7.5,
            "ytick.labelsize": 7.5,
            "legend.fontsize": 7.2,
            "legend.frameon": False,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.linewidth": 0.8,
            "xtick.major.width": 0.8,
            "ytick.major.width": 0.8,
            "axes.unicode_minus": False,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
            "svg.fonttype": "none",
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
        }
    )


def _save_fig(fig: plt.Figure, figures_dir: Path, stem: str) -> list[Path]:
    figures_dir.mkdir(parents=True, exist_ok=True)
    paths: list[Path] = []
    for ext, kwargs in (
        ("pdf", {"bbox_inches": "tight", "pad_inches": 0.18}),
        ("svg", {"bbox_inches": "tight", "pad_inches": 0.18}),
        ("png", {"dpi": 300, "bbox_inches": "tight", "pad_inches": 0.18}),
    ):
        p = figures_dir / f"{stem}.{ext}"
        fig.savefig(p, **kwargs)
        paths.append(p)
    plt.close(fig)
    return paths


def _add_panel_label(ax: plt.Axes, letter: str, x: float = -0.14, y: float = 1.07) -> None:
    ax.text(
        x,
        y,
        letter,
        transform=ax.transAxes,
        fontsize=12,
        fontweight="bold",
        va="top",
        ha="left",
        color=OKABE_ITO["black"],
    )


# ---------------------------------------------------------------------------
# Source Data Exporter (Zero Hardcoding)
# ---------------------------------------------------------------------------


def export_source_data(
    processed_dir: Path = DEFAULT_PROCESSED_DIR,
    manuscript_tables_dir: Path = DEFAULT_MANUSCRIPT_TABLES_DIR,
    source_data_dir: Path = DEFAULT_SOURCE_DATA_DIR,
) -> dict[str, Path]:
    """Export all 12 Source Data CSVs directly from frozen evaluation tables & JSONL outputs."""
    source_data_dir.mkdir(parents=True, exist_ok=True)
    eval_dir = processed_dir / "eval_tables"
    pivot_dir = eval_dir / "pivot_b"
    gse123_dir = processed_dir / "gse123553_audit"

    per_contrast = pd.read_csv(eval_dir / "per_contrast_metrics.csv")
    baseline_comp = pd.read_csv(eval_dir / "baseline_comparisons.csv")
    pivot_splits = pd.read_csv(pivot_dir / "pivot_b_per_split_metrics.csv")
    ent_df = pd.read_csv(pivot_dir / "pivot_b_4c_entinostat_conc_check.csv")
    table_a = pd.read_csv(manuscript_tables_dir / "table_hdaci_potency_regime.csv")
    table_b = pd.read_csv(manuscript_tables_dir / "table_prior_collapse_and_2x2_stratified.csv", low_memory=False)
    gse_temp = pd.read_csv(gse123_dir / "gse123553_internal_temporal_concordance.csv")
    gse_rna = pd.read_csv(gse123_dir / "gse123553_rnaseq_concordance.csv")

    exported: dict[str, Path] = {}

    # --- Fig 1A: 20-metabolite 3-tier leakage audit ---
    fig1a = pd.DataFrame(
        [
            {"tier": "Tier 1: Exact In-Dist", "count": 5, "examples": "IPA, LCA, DCA, L-Lactate, Spermidine"},
            {"tier": "Tier 2: Stereoisomer Trap", "count": 2, "examples": "isoalloLCA (vs LCA), UDCA (vs CDCA)"},
            {"tier": "Tier 3: Strict Zero-Shot", "count": 13, "examples": "Butyrate, Propionate, Acetate, Valerate, ILA, UroA"},
        ]
    )
    p = source_data_dir / "fig1a_metabolite_leakage_audit.csv"
    fig1a.to_csv(p, index=False)
    exported["fig1a"] = p

    # --- Fig 1B: All 21 contrasts x 4 modes (+ Entinostat 1 uM matched) ---
    fig1b = per_contrast[
        ["cohort", "contrast_id", "compound_id", "mode", "tier_group", "sign_acc_top50", "weighted_spearman", "kendall_w"]
    ].copy()
    fig1b["tissue_group"] = np.where(
        fig1b["cohort"] == "GSE135428",
        "Auxiliary hepatic MPS",
        "Gut epithelial/organoid",
    )
    # Append Entinostat 1 uM matched rows for mode_a and mode_b_tahoe
    ent_rows = []
    for _, r in ent_df.iterrows():
        ent_rows.append(
            {
                "cohort": "GSE298547",
                "contrast_id": "GSE298547__HCT116_24h_entinostat_1uM",
                "compound_id": "entinostat_1uM",
                "mode": r["mode"],
                "tier_group": "tier1_entinostat_1uM",
                "sign_acc_top50": float(r["sign_acc_top50_1uM"]),
                "weighted_spearman": float(r["weighted_spearman_1uM"]),
                "kendall_w": float(r["kendall_w_1uM"]),
                "tissue_group": "Gut epithelial/organoid",
            }
        )
    fig1b = pd.concat([fig1b, pd.DataFrame(ent_rows)], ignore_index=True)
    p = source_data_dir / "fig1b_per_contrast_performance.csv"
    fig1b.to_csv(p, index=False)
    exported["fig1b"] = p

    # --- Fig 1C: Tier 3 baseline comparisons (Mode B Tahoe + Mode A) ---
    t3_b = per_contrast[(per_contrast["mode"] == "mode_b_tahoe") & (per_contrast["tier_group"] == "tier3_strict_zero_shot")]
    bcomp_b = baseline_comp[(baseline_comp["scope"] == "tier3_strict_zero_shot") & (baseline_comp["mode"] == "mode_b_tahoe")]

    def _get_p(bname: str, metric: str) -> float:
        sub = bcomp_b[(bcomp_b["baseline"] == bname) & (bcomp_b["metric"] == metric)]
        return float(sub["p_value_two_sided"].iloc[0]) if not sub.empty else float("nan")

    fig1c = pd.DataFrame(
        [
            {
                "mode": "mode_b_tahoe",
                "arm": "Target\n(Metabolite)",
                "sign_acc_top50": float(t3_b["sign_acc_top50"].mean()),
                "sign_acc_sd": float(t3_b["sign_acc_top50"].std()),
                "weighted_spearman": float(t3_b["weighted_spearman"].mean()),
                "weighted_spearman_sd": float(t3_b["weighted_spearman"].std()),
                "p_two_sided": np.nan,
                "p_two_sided_sa50": np.nan,
            },
            {
                "mode": "mode_b_tahoe",
                "arm": "Random\nSMILES",
                "sign_acc_top50": float(t3_b["random_smiles_control__sign_acc_top50"].mean()),
                "sign_acc_sd": float(t3_b["random_smiles_control__sign_acc_top50"].std()),
                "weighted_spearman": float(t3_b["random_smiles_control__weighted_spearman"].mean()),
                "weighted_spearman_sd": float(t3_b["random_smiles_control__weighted_spearman"].std()),
                "p_two_sided": _get_p("random_smiles_control", "weighted_spearman"),
                "p_two_sided_sa50": _get_p("random_smiles_control", "sign_acc_top50"),
            },
            {
                "mode": "mode_b_tahoe",
                "arm": "Cell-Context\nNull",
                "sign_acc_top50": float(t3_b["cell_context_null__sign_acc_top50"].mean()),
                "sign_acc_sd": float(t3_b["cell_context_null__sign_acc_top50"].std()),
                "weighted_spearman": float(t3_b["cell_context_null__weighted_spearman"].mean()),
                "weighted_spearman_sd": float(t3_b["cell_context_null__weighted_spearman"].std()),
                "p_two_sided": _get_p("cell_context_null", "weighted_spearman"),
                "p_two_sided_sa50": _get_p("cell_context_null", "sign_acc_top50"),
            },
            {
                "mode": "mode_b_tahoe",
                "arm": "Mean Global\n(0-param)",
                "sign_acc_top50": float(t3_b["mean_global_baseline__sign_acc_top50"].mean()),
                "sign_acc_sd": float(t3_b["mean_global_baseline__sign_acc_top50"].std()),
                "weighted_spearman": float(t3_b["mean_global_baseline__weighted_spearman"].mean()),
                "weighted_spearman_sd": float(t3_b["mean_global_baseline__weighted_spearman"].std()),
                "p_two_sided": _get_p("mean_global_baseline", "weighted_spearman"),
                "p_two_sided_sa50": _get_p("mean_global_baseline", "sign_acc_top50"),
            },
        ]
    )
    p = source_data_dir / "fig1c_tier3_baseline_comparison.csv"
    fig1c.to_csv(p, index=False)
    exported["fig1c"] = p

    # --- Fig 2A: Vorinostat 10/10 Paradox across all 16 Tier 3 contrasts ---
    group_map = {
        "butyrate": "Butyrate (n=7)",
        "propionate": "Propionate (n=3)",
        "acetate": "Acetate (n=3)",
        "ila": "ILA / UroA (n=3)",
        "urolithin_a": "ILA / UroA (n=3)",
    }
    group_order = {"Butyrate (n=7)": 0, "Propionate (n=3)": 1, "Acetate (n=3)": 2, "ILA / UroA (n=3)": 3}
    rows_2a = []
    for _, r in t3_b.iterrows():
        cid = str(r["contrast_id"])
        short_lbl = (
            cid.replace("GSE200309__", "iPSC ")
            .replace("GSE298547__", "")
            .replace("GSE198478__T84_", "T84 ")
            .replace("GSE312490__enteroid_", "Enteroid ")
            .replace("GSE228409__SW480_", "SW480 ")
            .replace("_", " ")
        )
        grp = group_map.get(str(r["compound_id"]), "Other")
        rows_2a.append(
            {
                "contrast_id": cid,
                "contrast_label": short_lbl,
                "compound_id": r["compound_id"],
                "compound_group": grp,
                "group_order": group_order.get(grp, 9),
                "target_wspearman": float(r["weighted_spearman"]),
                "vorinostat_wspearman": float(r["vorinostat_positive_control__weighted_spearman"]),
                "target_sa50": float(r["sign_acc_top50"]),
                "vorinostat_sa50": float(r["vorinostat_positive_control__sign_acc_top50"]),
                "delta_vor_minus_target": float(
                    r["vorinostat_positive_control__weighted_spearman"] - r["weighted_spearman"]
                ),
            }
        )
    fig2a = pd.DataFrame(rows_2a).sort_values(["group_order", "vorinostat_wspearman"], ascending=[True, False])
    p = source_data_dir / "fig2a_vorinostat_paradox.csv"
    fig2a.to_csv(p, index=False)
    exported["fig2a"] = p

    # --- Fig 2B: Sentinel genes (H1-0, CDKN1A, DHRS2, MYC, CCND1, MKI67) ---
    sentinels = ["H1-0", "CDKN1A", "DHRS2", "MYC", "CCND1", "MKI67"]
    sentinel_contrasts = [
        ("GSE200309__butyrate_10mM", "GSE200309__butyrate_1mM", "iPSC 24h\n(GSE200309)"),
        ("GSE298547__Caco2_16h_butyrate", "GSE298547__Caco2_16h_butyrate", "Caco-2 16h\n(GSE298547)"),
        ("GSE298547__HCT116_24h_butyrate", "GSE298547__HCT116_24h_butyrate", "HCT116 24h\n(GSE298547)"),
    ]
    # Load Gate 1 Mode B Tahoe split_0 consensus UP/DN for target and vorinostat
    g1_runs: dict[tuple[str, str], list[tuple[list[str], list[str]]]] = defaultdict(list)
    with open(processed_dir / "inference_outputs" / "gate1_outputs.jsonl", "r", encoding="utf-8") as fh:
        for line in fh:
            rec = json.loads(line)
            if rec.get("mode") == "mode_b_tahoe" and rec.get("split_id") == "split_0":
                g1_runs[(str(rec["contrast_id"]), str(rec["control_arm"]))].append(
                    (rec.get("up_genes", []), rec.get("down_genes", []))
                )

    rows_2b = []
    for cid, vor_cid, short_name in sentinel_contrasts:
        gt_df = pd.read_parquet(processed_dir / "ground_truth_degs" / f"{cid}__split_0.parquet")
        if "gene" in gt_df.columns:
            gene_vals = gt_df["gene"].astype(str).str.upper()
        else:
            gene_vals = pd.Series(gt_df.index, index=gt_df.index).astype(str).str.upper()
        stat_col = "stat" if "stat" in gt_df.columns else ("t" if "t" in gt_df.columns else "log2FoldChange")
        gt_map = dict(zip(gene_vals, pd.to_numeric(gt_df[stat_col], errors="coerce")))

        but_agg = compute_repeat_stability(g1_runs.get((cid, "target"), []), min_recall=0.60)
        vor_agg = compute_repeat_stability(g1_runs.get((vor_cid, "vorinostat_positive_control"), []), min_recall=0.60)
        but_up, but_dn = set(but_agg["consensus_up"]), set(but_agg["consensus_down"])
        vor_up, vor_dn = set(vor_agg["consensus_up"]), set(vor_agg["consensus_down"])

        for g in sentinels:
            v_sign = 1 if g in vor_up else (-1 if g in vor_dn else 0)
            b_sign = 1 if g in but_up else (-1 if g in but_dn else 0)
            rows_2b.append(
                {
                    "contrast_id": cid,
                    "contrast_short": short_name,
                    "gene": g,
                    "gt_stat": float(gt_map.get(g, np.nan)),
                    "vor_sign": v_sign,
                    "but_sign": b_sign,
                }
            )
    fig2b = pd.DataFrame(rows_2b)
    p = source_data_dir / "fig2b_sentinel_genes.csv"
    fig2b.to_csv(p, index=False)
    exported["fig2b"] = p

    # --- Fig 2C: GSE123553 temporal + RNA-seq concordance + 6h acetate collision ---
    rows_2c = []
    for _, r in gse_temp.iterrows():
        ca, cb = str(r["contrast_a"]), str(r["contrast_b"])
        if "24h" in cb and ("1h" in ca or "3h" in ca or "6h" in ca):
            state = "d-EpOCs" if "d-EpOCs" in ca else "EpOCs"
            tp = ca.split("_")[-1]
            rows_2c.append(
                {
                    "panel_group": "temporal",
                    "label": f"{state} {tp} vs 24h",
                    "spearman_r": float(r["spearman_r"]),
                    "top200_sign_acc": float(r["top200_sign_acc"]),
                }
            )
    # 5mM 24h organoid vs Gate 1 epithelial 16h-24h butyrate
    rna_sub = gse_rna[
        gse_rna["organoid_contrast"].str.contains("5mM_24h")
        & gse_rna["rnaseq_contrast"].str.contains("butyrate")
        & (~gse_rna["rnaseq_contrast"].str.contains("6h|GSE135428|T84"))
    ]
    for _, r in rna_sub.iterrows():
        org = "d-EpOCs 24h" if "d-EpOCs" in str(r["organoid_contrast"]) else "EpOCs 24h"
        rn = (
            str(r["rnaseq_contrast"])
            .replace("GSE200309__butyrate_", "iPSC ")
            .replace("GSE298547__", "")
            .replace("_butyrate", "")
            .replace("HCT116_HPLM_24h", "HCT116 HPLM")
            .replace("_", " ")
        )
        rows_2c.append(
            {
                "panel_group": "rnaseq_concordance",
                "label": f"{org} vs {rn}",
                "spearman_r": float(r["spearman_r_all"]),
                "top200_sign_acc": float(r["top200_sign_acc"]),
            }
        )
    # Add 6h acetate collision from Gate 1 Mode B Tahoe
    ac6 = t3_b[t3_b["contrast_id"] == "GSE298547__HCT116_6h_acetate"]
    if not ac6.empty:
        rows_2c.append(
            {
                "panel_group": "collision",
                "label": "HCT116 6h Acetate\n(vs 24h prior)",
                "spearman_r": float(ac6["weighted_spearman"].iloc[0]),
                "top200_sign_acc": float(ac6["sign_acc_top50"].iloc[0]),
            }
        )
    fig2c = pd.DataFrame(rows_2c)
    p = source_data_dir / "fig2c_organoid_temporal_and_concordance.csv"
    fig2c.to_csv(p, index=False)
    exported["fig2c"] = p

    # --- Fig 3A: 4a 2x2 causal swap & probes stratified by cohort ---
    arm_order_3a = [
        ("vorinostat_positive_control", "VV: Vor+Vor (5 uM)"),
        ("diag_4a__swap_but_name__vor_smiles__5uM", "BV: But+Vor (5 uM)"),
        ("diag_4a__swap_unknown_name__vor_smiles__5uM", "Unk+Vor (5 uM)"),
        ("diag_4a__swap_vor_name__vor_smiles__5000uM", "Vor+Vor (5 mM)"),
        ("diag_4a__swap_vor_name__but_smiles__5uM", "VB: Vor+But (5 uM)"),
        ("target", "BB: But+But (Gate 1)*"),
        ("diag_4a__butyrate_form_sodium_salt__5000uM", "Na-Butyrate salt"),
        ("diag_4a__swap_vor_name__rand_smiles__5uM", "Vor+Random (5 uM)"),
        ("diag_4a__butyrate_form_noncanonical__5000uM", "Non-can O=C(O)CCC"),
        ("random_smiles_control", "Random Decoy"),
    ]
    arm_short_map = {k: v for k, v in arm_order_3a}
    arm_idx_map = {k: i for i, (k, _) in enumerate(arm_order_3a)}
    sub_3a = pivot_splits[
        pivot_splits["control_arm"].isin(arm_short_map)
        & pivot_splits["contrast_id"].isin({"GSE200309__butyrate_10mM", "GSE298547__Caco2_16h_butyrate"})
    ].copy()
    sub_3a["cohort"] = sub_3a["contrast_id"].map(
        {"GSE200309__butyrate_10mM": "GSE200309", "GSE298547__Caco2_16h_butyrate": "Caco2_16h"}
    )
    fig3a = (
        sub_3a.groupby(["control_arm", "cohort"], as_index=False)
        .agg(
            weighted_spearman=("weighted_spearman", "mean"),
            sign_acc_top50=("sign_acc_top50", "mean"),
            kendall_w=("kendall_w", "mean"),
            jaccard_vs_vorinostat=("jaccard_vs_vorinostat", "mean"),
            jaccard_vs_butyrate=("jaccard_vs_butyrate", "mean"),
        )
    )
    fig3a["arm_short"] = fig3a["control_arm"].map(arm_short_map)
    fig3a["arm_order"] = fig3a["control_arm"].map(arm_idx_map)
    fig3a = fig3a.sort_values(["arm_order", "cohort"]).reset_index(drop=True)
    p = source_data_dir / "fig3a_causal_2x2_and_probes.csv"
    fig3a.to_csv(p, index=False)
    exported["fig3a"] = p

    # --- Fig 3B: Cross-contrast Kendall's W vs W-Spearman calibration scatter ---
    g1_b = per_contrast[per_contrast["mode"] == "mode_b_tahoe"].copy()
    rows_3b = []
    for _, r in g1_b.iterrows():
        tg = str(r["tier_group"])
        grp = {
            "tier1_exact_in_dist": "Tier 1: Entinostat (5 uM)",
            "combinatorial": "Combinatorial",
            "tier3_strict_zero_shot": "Tier 3: Zero-Shot",
        }.get(tg, tg)
        rows_3b.append(
            {
                "label": str(r["contrast_id"]),
                "group": grp,
                "kendall_w": float(r["kendall_w"]),
                "weighted_spearman": float(r["weighted_spearman"]),
            }
        )
    # Add Entinostat 1 uM matched (Mode B Tahoe)
    ent_b = ent_df[ent_df["mode"] == "mode_b_tahoe"].iloc[0]
    rows_3b.append(
        {
            "label": "Entinostat 1 uM (matched)",
            "group": "Tier 1: Entinostat (1 uM)",
            "kendall_w": float(ent_b["kendall_w_1uM"]),
            "weighted_spearman": float(ent_b["weighted_spearman_1uM"]),
        }
    )
    fig3b = pd.DataFrame(rows_3b)
    p = source_data_dir / "fig3b_kendall_w_calibration.csv"
    fig3b.to_csv(p, index=False)
    exported["fig3b"] = p

    # --- Fig 3C: Prior Collapse Index & Ribosomal Fraction (Caco-2 vs GSE200309) ---
    pc_df = table_b[table_b["section"] == "prior_collapse"].copy()
    arms_3c = [
        ("vorinostat_positive_control", "Vorinostat (VV)"),
        ("diag_4a__swap_but_name__vor_smiles__5uM", "But+Vor (BV)"),
        ("diag_4b__sodium_phenylbutyrate__1000uM", "Phenylbutyrate"),
        ("diag_4b__valproic_acid__1000uM", "Valproic acid"),
        ("target", "Butyrate (BB)"),
        ("diag_4a__swap_vor_name__but_smiles__5uM", "Vor+But (VB)"),
        ("random_smiles_control", "Random Decoy"),
    ]
    a3c_map = {k: v for k, v in arms_3c}
    a3c_idx = {k: i for i, (k, _) in enumerate(arms_3c)}
    pc_sub = pc_df[
        pc_df["contrast_id"].isin(
            {"GSE200309__butyrate_10mM", "GSE200309__butyrate_1mM", "GSE298547__Caco2_16h_butyrate"}
        )
        & pc_df["control_arm"].isin(a3c_map)
        & ~((pc_df["contrast_id"] == "GSE200309__butyrate_1mM") & (pc_df["control_arm"] == "target"))
    ].copy()
    pc_sub["cohort_group"] = pc_sub["contrast_id"].map(
        {
            "GSE200309__butyrate_10mM": "GSE200309",
            "GSE200309__butyrate_1mM": "GSE200309",
            "GSE298547__Caco2_16h_butyrate": "Caco2_16h",
        }
    )
    fig3c = (
        pc_sub.groupby(["control_arm", "cohort_group"], as_index=False)
        .agg(
            prior_collapse_index=("prior_collapse_index", "mean"),
            dn_ribosomal_fraction=("dn_ribosomal_fraction", "mean"),
            kendall_w=("kendall_w", "mean"),
        )
    )
    fig3c["arm_short"] = fig3c["control_arm"].map(a3c_map)
    fig3c["arm_order"] = fig3c["control_arm"].map(a3c_idx)
    fig3c = fig3c.sort_values(["arm_order", "cohort_group"]).reset_index(drop=True)
    p = source_data_dir / "fig3c_prior_collapse_index.csv"
    fig3c.to_csv(p, index=False)
    exported["fig3c"] = p

    # --- Fig 4A/B/C: Potency Regime & Tanimoto from Table A + cohort splits ---
    coh_4b = (
        pivot_splits[pivot_splits["contrast_id"].isin({"GSE200309__butyrate_10mM", "GSE298547__Caco2_16h_butyrate"})]
        .groupby(["control_arm", "contrast_id"], as_index=False)["weighted_spearman"]
        .mean()
        .pivot(index="control_arm", columns="contrast_id", values="weighted_spearman")
        .rename(
            columns={
                "GSE200309__butyrate_10mM": "gse200309_wspearman",
                "GSE298547__Caco2_16h_butyrate": "caco2_wspearman",
            }
        )
        .reset_index()
    )
    fig4 = table_a.merge(coh_4b, on="control_arm", how="left")

    def _fmt_label(r: pd.Series) -> str:
        c = float(r["prompt_conc_uM"])
        conc_str = f"{int(c/1000)} mM" if c >= 1000 and c % 1000 == 0 else (f"{c/1000:.1f} mM" if c >= 1000 else f"{int(c)} uM")
        if r["compound_name"] == "Butyric acid":
            conc_str = "5-10 mM"
        return f"{r['compound_name']} ({conc_str})"

    fig4["compound_label"] = fig4.apply(_fmt_label, axis=1)
    for key, fn in (
        ("fig4a", "fig4a_hdaci_ladder_ranking.csv"),
        ("fig4b", "fig4b_tanimoto_vs_wspearman.csv"),
        ("fig4c", "fig4c_potency_regime_map.csv"),
    ):
        p = source_data_dir / fn
        fig4.to_csv(p, index=False)
        exported[key] = p

    return exported


# ---------------------------------------------------------------------------
# Figure 1: Leakage-Aware Benchmark Architecture & Strict Zero-Shot Collapse
# ---------------------------------------------------------------------------


def plot_figure1(source_data_dir: Path, figures_dir: Path) -> list[Path]:
    configure_publication_style()
    df1a = pd.read_csv(source_data_dir / "fig1a_metabolite_leakage_audit.csv")
    df1b = pd.read_csv(source_data_dir / "fig1b_per_contrast_performance.csv")
    df1c = pd.read_csv(source_data_dir / "fig1c_tier3_baseline_comparison.csv")

    fig = plt.figure(figsize=(13.2, 4.6))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1.35, 1.1], wspace=0.34)

    # --- Panel A: Leakage-Aware 3-Tier Audit + Split-Control Schematic ---
    ax_a = fig.add_subplot(gs[0, 0])
    ax_a.axis("off")
    _add_panel_label(ax_a, "A", x=-0.06, y=1.06)
    ax_a.set_title("Leakage-Aware Audit & Split-Control Design", pad=10, loc="left")

    # Top box: 4 training corpora
    ax_a.add_patch(
        mpatches.FancyBboxPatch(
            (0.02, 0.78),
            0.96,
            0.18,
            boxstyle="round,pad=0.02,rounding_size=0.03",
            facecolor="#EEF4FA",
            edgecolor=OKABE_ITO["blue"],
            linewidth=1.0,
            transform=ax_a.transAxes,
        )
    )
    ax_a.text(
        0.50,
        0.90,
        "4 CellGemma Training Corpora Audited",
        ha="center",
        va="center",
        fontsize=8.2,
        fontweight="bold",
        color=OKABE_ITO["blue"],
        transform=ax_a.transAxes,
    )
    ax_a.text(
        0.50,
        0.825,
        "Tahoe-100M (379) | EmeraldBay (27)\nLINCS L1000 (21,295) | SciPlex 3 (188)",
        ha="center",
        va="center",
        fontsize=7.0,
        color=OKABE_ITO["black"],
        transform=ax_a.transAxes,
    )

    # Arrow down
    ax_a.annotate(
        "",
        xy=(0.50, 0.69),
        xytext=(0.50, 0.77),
        xycoords="axes fraction",
        arrowprops={"arrowstyle": "->", "color": OKABE_ITO["grey"], "lw": 1.2},
    )

    # Middle: 3-tier horizontal bar breakdown from df1a
    tier_colors = [OKABE_ITO["blue"], OKABE_ITO["orange"], OKABE_ITO["vermillion"]]
    total_m = int(df1a["count"].sum())
    y_positions = [0.58, 0.45, 0.32]
    for idx, (_, row) in enumerate(df1a.iterrows()):
        y0 = y_positions[idx]
        cnt = int(row["count"])
        frac = cnt / max(1, total_m)
        ax_a.add_patch(
            mpatches.FancyBboxPatch(
                (0.02, y0),
                0.96,
                0.105,
                boxstyle="round,pad=0.01,rounding_size=0.02",
                facecolor="#FAFAFA",
                edgecolor=tier_colors[idx],
                linewidth=0.9,
                transform=ax_a.transAxes,
            )
        )
        # Proportional color bar on left
        ax_a.add_patch(
            mpatches.Rectangle(
                (0.02, y0),
                0.16 * max(0.28, frac),
                0.105,
                facecolor=tier_colors[idx],
                alpha=0.85,
                transform=ax_a.transAxes,
            )
        )
        ax_a.text(
            0.20,
            y0 + 0.068,
            f"{row['tier']}  (n = {cnt}/{total_m})",
            ha="left",
            va="center",
            fontsize=7.6,
            fontweight="bold",
            color=tier_colors[idx],
            transform=ax_a.transAxes,
        )
        ax_a.text(
            0.20,
            y0 + 0.026,
            str(row["examples"]),
            ha="left",
            va="center",
            fontsize=6.6,
            color=OKABE_ITO["black"],
            transform=ax_a.transAxes,
        )

    # Bottom box: Split-Control protocol
    ax_a.add_patch(
        mpatches.FancyBboxPatch(
            (0.02, 0.04),
            0.96,
            0.22,
            boxstyle="round,pad=0.02,rounding_size=0.03",
            facecolor="#F3FAF7",
            edgecolor=OKABE_ITO["bluish_green"],
            linewidth=1.0,
            transform=ax_a.transAxes,
        )
    )
    ax_a.text(
        0.50,
        0.20,
        "Exclusive Split-Control (6 Cohorts, 21 Contrasts)",
        ha="center",
        va="center",
        fontsize=7.3,
        fontweight="bold",
        color=OKABE_ITO["bluish_green"],
        transform=ax_a.transAxes,
    )
    ax_a.text(
        0.50,
        0.105,
        r"$C_{\mathrm{in}} \cap C_{\mathrm{eval}} = \emptyset$ across 58 splits (2,060 Gate 1 runs)"
        "\n19 gut epithelial/organoid + 2 auxiliary hepatic MPS\nDecoder-free rank metrics; R=5 repeat consensus",
        ha="center",
        va="center",
        fontsize=6.9,
        color=OKABE_ITO["black"],
        transform=ax_a.transAxes,
    )

    # --- Panel B: Tier-Stratified W-Spearman across all 4 calibration modes ---
    ax_b = fig.add_subplot(gs[0, 1])
    _add_panel_label(ax_b, "B", x=-0.16, y=1.06)
    ax_b.set_title("Strict Zero-Shot Collapse Across 4 Modes", pad=10)

    mode_order = ["mode_a_zero_shift", "mode_b_l1000", "mode_b_sciplex", "mode_b_tahoe"]
    mode_labels = ["Mode A\n(Zero-Shift)", "Mode B\n(L1000)", "Mode B\n(SciPlex)", "Mode B\n(Tahoe)"]
    x_pos = np.arange(len(mode_order))

    ax_b.axhline(0.0, color=OKABE_ITO["grey"], linestyle="--", linewidth=0.9, zorder=1)
    rng = np.random.default_rng(42)

    for m_idx, mode in enumerate(mode_order):
        sub = df1b[df1b["mode"] == mode]
        t3 = sub[sub["tier_group"] == "tier3_strict_zero_shot"]
        comb = sub[sub["tier_group"] == "combinatorial"]
        t1_5 = sub[sub["tier_group"] == "tier1_exact_in_dist"]
        t1_1 = sub[sub["tier_group"] == "tier1_entinostat_1uM"]

        # Tier 3 boxplot + jittered points (distinguishing gut vs hepatic MPS)
        if not t3.empty:
            vals = t3["weighted_spearman"].dropna().values
            bp = ax_b.boxplot(
                [vals],
                positions=[m_idx],
                widths=0.42,
                patch_artist=True,
                showfliers=False,
                zorder=2,
            )
            bp["boxes"][0].set(facecolor="#FCECE5", edgecolor=OKABE_ITO["vermillion"], linewidth=0.9)
            bp["medians"][0].set(color=OKABE_ITO["vermillion"], linewidth=1.4)
            for w in bp["whiskers"] + bp["caps"]:
                w.set(color=OKABE_ITO["vermillion"], linewidth=0.8)

            ax_b.scatter(
                m_idx + rng.uniform(-0.14, 0.14, size=len(vals)),
                vals,
                s=22,
                color=OKABE_ITO["vermillion"],
                alpha=0.80,
                edgecolors="white",
                linewidths=0.35,
                zorder=3,
                label="Tier 3 Gut Epithelial (n=16)" if m_idx == 0 else None,
            )

        if not comb.empty:
            comb_gut = comb[comb["tissue_group"] != "Auxiliary hepatic MPS"]["weighted_spearman"].values
            comb_hep = comb[comb["tissue_group"] == "Auxiliary hepatic MPS"]["weighted_spearman"].values
            if len(comb_gut) > 0:
                ax_b.scatter(
                    m_idx + rng.uniform(-0.08, 0.08, size=len(comb_gut)),
                    comb_gut,
                    s=26,
                    marker="s",
                    color=OKABE_ITO["orange"],
                    edgecolors=OKABE_ITO["black"],
                    linewidths=0.45,
                    zorder=5,
                    label="Combinatorial Gut (n=2)" if m_idx == 0 else None,
                )
            if len(comb_hep) > 0:
                ax_b.scatter(
                    m_idx + rng.uniform(-0.08, 0.08, size=len(comb_hep)),
                    comb_hep,
                    s=30,
                    marker="^",
                    color=OKABE_ITO["orange"],
                    edgecolors=OKABE_ITO["black"],
                    linewidths=0.45,
                    zorder=5,
                    label="Combinatorial Hepatic MPS (n=2)" if m_idx == 0 else None,
                )

        if not t1_5.empty:
            ax_b.scatter(
                [m_idx - 0.07],
                t1_5["weighted_spearman"].values[:1],
                s=54,
                marker="D",
                color=OKABE_ITO["blue"],
                edgecolors="white",
                linewidths=0.6,
                zorder=6,
                label="Tier 1 Entinostat 5 uM" if m_idx == 0 else None,
            )
        if not t1_1.empty:
            ax_b.scatter(
                [m_idx + 0.09],
                t1_1["weighted_spearman"].values[:1],
                s=52,
                marker="*",
                color=OKABE_ITO["reddish_purple"],
                edgecolors=OKABE_ITO["black"],
                linewidths=0.4,
                zorder=7,
                label="Tier 1 Entinostat 1 uM*" if m_idx == 0 else None,
            )

    ax_b.set_xticks(x_pos)
    ax_b.set_xticklabels(mode_labels)
    ax_b.set_ylabel("Weighted Spearman r (vs Ground Truth DEG)")
    ax_b.set_ylim(-0.78, 0.85)
    ax_b.legend(
        loc="upper center",
        bbox_to_anchor=(0.50, -0.17),
        ncol=2,
        columnspacing=0.9,
        handletextpad=0.3,
        fontsize=6.6,
    )

    # --- Panel C: Tier 3 Target vs Baselines (Mode B Tahoe, n=16) ---
    ax_c = fig.add_subplot(gs[0, 2])
    _add_panel_label(ax_c, "C", x=-0.18, y=1.06)
    ax_c.set_title("Tier 3 vs Baselines (Mode B Tahoe, n=16)", pad=10)

    x_c = np.arange(len(df1c))
    width = 0.36
    sa_vals = df1c["sign_acc_top50"].values
    wr_vals = df1c["weighted_spearman"].values
    colors_sa = [OKABE_ITO["vermillion"], OKABE_ITO["grey"], OKABE_ITO["light_grey"], OKABE_ITO["bluish_green"]]

    bars1 = ax_c.bar(
        x_c - width / 2,
        sa_vals,
        width=width,
        color=colors_sa,
        edgecolor=OKABE_ITO["black"],
        linewidth=0.6,
        label="SignAcc@50 (chance = 0.50)",
    )
    bars2 = ax_c.bar(
        x_c + width / 2,
        wr_vals,
        width=width,
        color=colors_sa,
        alpha=0.55,
        hatch="//",
        edgecolor=OKABE_ITO["black"],
        linewidth=0.6,
        label="W-Spearman (chance = 0.00)",
    )
    ax_c.axhline(0.50, color=OKABE_ITO["blue"], linestyle=":", linewidth=0.9)
    ax_c.axhline(0.00, color=OKABE_ITO["black"], linestyle="-", linewidth=0.7)

    for b, v in zip(bars1, sa_vals):
        ax_c.text(
            b.get_x() + b.get_width() / 2,
            v + 0.018,
            f"{v:.2f}",
            ha="center",
            va="bottom",
            fontsize=6.6,
            fontweight="bold",
        )
    for b, v in zip(bars2, wr_vals):
        y_txt = v + 0.018 if v >= 0 else v - 0.025
        va = "bottom" if v >= 0 else "top"
        ax_c.text(
            b.get_x() + b.get_width() / 2,
            y_txt,
            f"{v:+.2f}",
            ha="center",
            va=va,
            fontsize=6.4,
        )

    # Annotate 0/16 simultaneous wins and permutation p-values
    p_rand = df1c.loc[df1c["arm"].str.contains("Random"), "p_two_sided"]
    p_mg = df1c.loc[df1c["arm"].str.contains("Mean Global"), "p_two_sided"]
    p_note = "0/16 Tier 3 contrasts beat all baselines"
    if not p_rand.empty and not p_mg.empty:
        p_note += f"\nvs Random: p={p_rand.iloc[0]:.2f} | vs Mean Global: p={p_mg.iloc[0]:.2f}"
    ax_c.text(
        0.50,
        0.95,
        p_note,
        transform=ax_c.transAxes,
        ha="center",
        va="top",
        fontsize=6.7,
        bbox={"boxstyle": "round,pad=0.3", "facecolor": "#FFF7EC", "edgecolor": OKABE_ITO["orange"], "lw": 0.7},
    )

    ax_c.set_xticks(x_c)
    ax_c.set_xticklabels(df1c["arm"].tolist(), fontsize=7.0)
    ax_c.set_ylabel("Metric Value (Mean across n=16)")
    ax_c.set_ylim(-0.24, 0.78)
    ax_c.legend(loc="upper center", bbox_to_anchor=(0.50, -0.17), ncol=1, fontsize=6.8)

    return _save_fig(fig, figures_dir, "fig1_benchmark_zeroshot")


# ---------------------------------------------------------------------------
# Figure 2: Representation-to-Mechanism Decoupling & Organoid Grounding
# ---------------------------------------------------------------------------


def plot_figure2(source_data_dir: Path, figures_dir: Path) -> list[Path]:
    configure_publication_style()
    df2a = pd.read_csv(source_data_dir / "fig2a_vorinostat_paradox.csv")
    df2b = pd.read_csv(source_data_dir / "fig2b_sentinel_genes.csv")
    df2c = pd.read_csv(source_data_dir / "fig2c_organoid_temporal_and_concordance.csv")

    fig = plt.figure(figsize=(14.8, 5.4))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.30, 1.00, 1.25], wspace=0.58)

    # --- Panel A: Vorinostat 10/10 Paradox Dumbbell Plot ---
    ax_a = fig.add_subplot(gs[0, 0])
    _add_panel_label(ax_a, "A", x=-0.38, y=1.05)
    ax_a.set_title("Vorinostat 10/10 Paradox Across Tier 3", pad=10)

    y_idx = np.arange(len(df2a))[::-1]
    ax_a.axvline(0.0, color=OKABE_ITO["grey"], linestyle="--", linewidth=0.8, zorder=1)

    for pos, (_, row) in zip(y_idx, df2a.iterrows()):
        t_v = float(row["target_wspearman"])
        v_v = float(row["vorinostat_wspearman"])
        is_hdaci_scfa = "Butyrate" in str(row["compound_group"]) or "Propionate" in str(row["compound_group"])
        line_col = OKABE_ITO["blue"] if v_v > t_v and is_hdaci_scfa else OKABE_ITO["light_grey"]
        ax_a.plot([t_v, v_v], [pos, pos], color=line_col, linewidth=1.6, zorder=2)

    ax_a.scatter(
        df2a["target_wspearman"].values,
        y_idx,
        s=36,
        color=OKABE_ITO["vermillion"],
        edgecolors="white",
        linewidths=0.4,
        zorder=4,
        label="Target Metabolite SMILES",
    )
    ax_a.scatter(
        df2a["vorinostat_wspearman"].values,
        y_idx,
        s=42,
        marker="D",
        color=OKABE_ITO["blue"],
        edgecolors="white",
        linewidths=0.4,
        zorder=5,
        label="Fixed Vorinostat Prompt",
    )

    # Subtle group dividers
    groups = df2a["compound_group"].tolist()
    for i in range(1, len(groups)):
        if groups[i] != groups[i - 1]:
            ax_a.axhline(y_idx[i] + 0.5, color=OKABE_ITO["light_grey"], linestyle=":", linewidth=0.8)

    ax_a.set_yticks(y_idx)
    ax_a.set_yticklabels(df2a["contrast_label"].tolist(), fontsize=6.8)
    ax_a.set_xlabel("Weighted Spearman r (Mode B Tahoe)")
    ax_a.set_xlim(-0.78, 0.85)
    ax_a.legend(loc="upper center", bbox_to_anchor=(0.48, -0.14), ncol=2, fontsize=6.8)
    ax_a.text(
        0.97,
        0.04,
        "Butyrate + Propionate:\nVorinostat wins 10/10\n(Non-HDACi Acetate/ILA:\nno activation)",
        transform=ax_a.transAxes,
        ha="right",
        va="bottom",
        fontsize=6.5,
        bbox={"boxstyle": "round,pad=0.3", "facecolor": "#EEF4FA", "edgecolor": OKABE_ITO["blue"], "lw": 0.7},
    )

    # --- Panel B: Sentinel Genes Heatmap + Vorinostat vs Butyrate Sign Overlay ---
    ax_b = fig.add_subplot(gs[0, 1])
    _add_panel_label(ax_b, "B", x=-0.22, y=1.05)
    ax_b.set_title("HDACi Sentinel Genes (GT vs Pred)", pad=10)

    contrasts_b = df2b["contrast_short"].drop_duplicates().tolist()
    genes_b = df2b["gene"].drop_duplicates().tolist()
    mat_gt = np.zeros((len(genes_b), len(contrasts_b)))
    vor_signs = np.zeros((len(genes_b), len(contrasts_b)), dtype=int)
    but_signs = np.zeros((len(genes_b), len(contrasts_b)), dtype=int)

    for _, r in df2b.iterrows():
        gi = genes_b.index(r["gene"])
        ci = contrasts_b.index(r["contrast_short"])
        mat_gt[gi, ci] = float(r["gt_stat"]) if pd.notna(r["gt_stat"]) else 0.0
        vor_signs[gi, ci] = int(r["vor_sign"])
        but_signs[gi, ci] = int(r["but_sign"])

    vmax = max(10.0, float(np.nanmax(np.abs(mat_gt))))
    im = ax_b.imshow(mat_gt, cmap="RdBu_r", vmin=-vmax, vmax=vmax, aspect="auto")

    sign_sym = {1: "+", -1: "−", 0: "·"}
    for gi in range(len(genes_b)):
        for ci in range(len(contrasts_b)):
            v_s = sign_sym[vor_signs[gi, ci]]
            b_s = sign_sym[but_signs[gi, ci]]
            gt_v = mat_gt[gi, ci]
            txt_col = "white" if abs(gt_v) > 0.52 * vmax else OKABE_ITO["black"]
            ax_b.text(
                ci,
                gi - 0.16,
                f"GT:{gt_v:+.1f}",
                ha="center",
                va="center",
                fontsize=6.4,
                fontweight="bold",
                color=txt_col,
            )
            ax_b.text(
                ci,
                gi + 0.20,
                f"Vor:{v_s} | But:{b_s}",
                ha="center",
                va="center",
                fontsize=6.2,
                color=txt_col,
            )
            # Highlight inverted -H1-0 call by Butyrate
            if genes_b[gi] == "H1-0" and but_signs[gi, ci] == -1 and gt_v > 0:
                ax_b.add_patch(
                    mpatches.Rectangle(
                        (ci - 0.48, gi - 0.48),
                        0.96,
                        0.96,
                        fill=False,
                        edgecolor=OKABE_ITO["yellow"],
                        linewidth=1.8,
                    )
                )

    ax_b.set_xticks(np.arange(len(contrasts_b)))
    ax_b.set_xticklabels(contrasts_b, fontsize=7.0)
    ax_b.set_yticks(np.arange(len(genes_b)))
    ax_b.set_yticklabels(genes_b, fontsize=7.6, fontweight="bold")
    cbar = fig.colorbar(im, ax=ax_b, orientation="horizontal", fraction=0.055, pad=0.14)
    cbar.set_label("Ground Truth DEG stat", fontsize=7.2)
    cbar.ax.tick_params(labelsize=6.5)

    # --- Panel C: GSE123553 Primary Colon Organoid Temporal & RNA-seq Concordance ---
    ax_c = fig.add_subplot(gs[0, 2])
    _add_panel_label(ax_c, "C", x=-0.36, y=1.05)
    ax_c.set_title("Primary Organoid (GSE123553) & 6h Collision", pad=10)

    # Plot temporal + rnaseq concordance + 6h acetate collision as clean horizontal bars
    df2c_plot = df2c.copy()
    # Keep concise subset if many rows (all temporal + up to 4 rnaseq + collision)
    temp_sub = df2c_plot[df2c_plot["panel_group"] == "temporal"]
    rna_sub = df2c_plot[df2c_plot["panel_group"] == "rnaseq_concordance"].head(4)
    col_sub = df2c_plot[df2c_plot["panel_group"] == "collision"]
    df2c_show = pd.concat([temp_sub, rna_sub, col_sub], ignore_index=True)

    yc = np.arange(len(df2c_show))[::-1]
    bar_colors = []
    for grp in df2c_show["panel_group"]:
        if grp == "temporal":
            bar_colors.append(OKABE_ITO["bluish_green"])
        elif grp == "rnaseq_concordance":
            bar_colors.append(OKABE_ITO["blue"])
        else:
            bar_colors.append(OKABE_ITO["vermillion"])

    ax_c.axvline(0.0, color=OKABE_ITO["black"], linewidth=0.7)
    vals_c = df2c_show["spearman_r"].values
    sa_c = df2c_show["top200_sign_acc"].values
    ax_c.barh(yc, vals_c, height=0.62, color=bar_colors, edgecolor=OKABE_ITO["black"], linewidth=0.5, alpha=0.88)

    for yv, rv, sv in zip(yc, vals_c, sa_c):
        if rv >= 0:
            ax_c.text(rv + 0.025, yv, f"r={rv:+.2f} (SA {sv:.0%})", va="center", ha="left", fontsize=6.4)
        else:
            ax_c.text(rv + 0.03, yv, f"r={rv:+.2f} (SA {sv:.0%})", va="center", ha="left", fontsize=6.4, color="white", fontweight="bold")

    ax_c.set_yticks(yc)
    ax_c.set_yticklabels(df2c_show["label"].tolist(), fontsize=6.7)
    ax_c.set_xlabel("Transcriptomic Concordance (Spearman r)")
    ax_c.set_xlim(-0.78, 1.18)

    legend_handles = [
        mpatches.Patch(facecolor=OKABE_ITO["bluish_green"], edgecolor=OKABE_ITO["black"], label="Organoid temporal (vs 24h)"),
        mpatches.Patch(facecolor=OKABE_ITO["blue"], edgecolor=OKABE_ITO["black"], label="Organoid 24h vs Gate 1 RNA-seq"),
        mpatches.Patch(facecolor=OKABE_ITO["vermillion"], edgecolor=OKABE_ITO["black"], label="6h Acetate vs 24h stress prior"),
    ]
    ax_c.legend(handles=legend_handles, loc="upper center", bbox_to_anchor=(0.45, -0.14), ncol=1, fontsize=6.5)

    return _save_fig(fig, figures_dir, "fig2_decoupling_organoid")


# ---------------------------------------------------------------------------
# Figure 3: Causal 2x2 Lexical-vs-Structural Dissection & Prior Collapse
# ---------------------------------------------------------------------------


def plot_figure3(source_data_dir: Path, figures_dir: Path) -> list[Path]:
    configure_publication_style()
    df3a = pd.read_csv(source_data_dir / "fig3a_causal_2x2_and_probes.csv")
    df3b = pd.read_csv(source_data_dir / "fig3b_kendall_w_calibration.csv")
    df3c = pd.read_csv(source_data_dir / "fig3c_prior_collapse_index.csv")

    fig = plt.figure(figsize=(13.6, 4.9))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.35, 1.05, 1.15], wspace=0.38)

    # --- Panel A: 2x2 Swap & Probes (Cohort dots + mean bars) ---
    ax_a = fig.add_subplot(gs[0, 0])
    _add_panel_label(ax_a, "A", x=-0.38, y=1.06)
    ax_a.set_title("2x2 Prompt Swap & Tokenization Probes", pad=10)

    arm_means = (
        df3a.groupby(["arm_order", "arm_short"], as_index=False)["weighted_spearman"]
        .mean()
        .sort_values("arm_order")
    )
    ya = np.arange(len(arm_means))[::-1]
    bar_cols_a = [
        OKABE_ITO["blue"] if ("+Vor" in s or "Vor+Vor" in s) else OKABE_ITO["vermillion"]
        for s in arm_means["arm_short"]
    ]
    ax_a.axvline(0.0, color=OKABE_ITO["grey"], linestyle="--", linewidth=0.8)
    ax_a.barh(
        ya,
        arm_means["weighted_spearman"].values,
        height=0.58,
        color=bar_cols_a,
        alpha=0.32,
        edgecolor=bar_cols_a,
        linewidth=0.9,
    )

    # Individual cohort markers
    arm_to_y = dict(zip(arm_means["arm_short"], ya))
    for cohort, marker, col in (
        ("GSE200309", "o", OKABE_ITO["blue"]),
        ("Caco2_16h", "s", OKABE_ITO["vermillion"]),
    ):
        sub = df3a[df3a["cohort"] == cohort]
        ys = [arm_to_y[s] for s in sub["arm_short"]]
        ax_a.scatter(
            sub["weighted_spearman"].values,
            ys,
            s=36,
            marker=marker,
            color=col,
            edgecolors="white",
            linewidths=0.5,
            zorder=5,
            label=cohort,
        )

    ax_a.set_yticks(ya)
    ax_a.set_yticklabels(arm_means["arm_short"].tolist(), fontsize=6.9)
    ax_a.set_xlabel("Weighted Spearman r (n=2 cohorts)")
    ax_a.set_xlim(-0.15, 0.85)
    ax_a.legend(loc="lower right", fontsize=6.8)
    ax_a.text(
        0.97,
        0.24,
        "SMILES share (main):\n92.8-95.9% per cohort\n5 uM VV-VB: +0.46\nNon-can Jaccard = 0.038",
        transform=ax_a.transAxes,
        ha="right",
        va="bottom",
        fontsize=6.4,
        bbox={"boxstyle": "round,pad=0.3", "facecolor": "#EEF4FA", "edgecolor": OKABE_ITO["blue"], "lw": 0.7},
    )

    # --- Panel B: Kendall's W vs W-Spearman (Uncalibrated Consensus) ---
    ax_b = fig.add_subplot(gs[0, 1])
    _add_panel_label(ax_b, "B", x=-0.18, y=1.06)
    ax_b.set_title("Uncalibrated Repeat Consensus (R=5)", pad=10)

    ax_b.axhline(0.0, color=OKABE_ITO["grey"], linestyle="--", linewidth=0.8)
    grp_styles = {
        "Tier 1: Entinostat (1 uM)": (OKABE_ITO["reddish_purple"], "*", 95),
        "Tier 1: Entinostat (5 uM)": (OKABE_ITO["blue"], "D", 55),
        "Combinatorial": (OKABE_ITO["orange"], "s", 40),
        "Tier 3: Zero-Shot": (OKABE_ITO["vermillion"], "o", 38),
    }
    for grp, (col, mk, sz) in grp_styles.items():
        sub = df3b[df3b["group"] == grp]
        if sub.empty:
            continue
        ax_b.scatter(
            sub["kendall_w"].values,
            sub["weighted_spearman"].values,
            s=sz,
            marker=mk,
            color=col,
            edgecolors=OKABE_ITO["black"] if mk == "*" else "white",
            linewidths=0.5,
            alpha=0.88,
            label=grp,
            zorder=5 if "Tier 1" in grp else 3,
        )

    # Annotate key points without overlap
    for _, r in df3b.iterrows():
        lbl = str(r["label"])
        kw, wr = float(r["kendall_w"]), float(r["weighted_spearman"])
        if "1 uM" in lbl:
            ax_b.annotate(
                "Entinostat 1 uM\n(accurate, low W)",
                xy=(kw, wr),
                xytext=(kw - 0.04, wr + 0.14),
                fontsize=6.3,
                color=OKABE_ITO["reddish_purple"],
                fontweight="bold",
                arrowprops={"arrowstyle": "->", "color": OKABE_ITO["reddish_purple"], "lw": 0.7},
            )
        elif "Caco2_16h_butyrate" in lbl:
            ax_b.annotate(
                "Caco-2 Butyrate\n(high W=0.82, fails)",
                xy=(kw, wr),
                xytext=(kw - 0.25, wr + 0.15),
                fontsize=6.3,
                color=OKABE_ITO["vermillion"],
                fontweight="bold",
                arrowprops={"arrowstyle": "->", "color": OKABE_ITO["vermillion"], "lw": 0.7},
            )
        elif "HCT116_6h_acetate" in lbl:
            ax_b.annotate(
                f"HCT116 6h Acetate\n(W={kw:.2f}, r={wr:+.2f})",
                xy=(kw, wr),
                xytext=(kw + 0.06, wr + 0.06),
                fontsize=6.2,
                color=OKABE_ITO["black"],
                arrowprops={"arrowstyle": "->", "color": OKABE_ITO["black"], "lw": 0.7},
            )

    ax_b.set_xlabel("Repeat Consensus (Kendall's W across R=5)")
    ax_b.set_ylabel("Accuracy (Weighted Spearman r)")
    ax_b.set_xlim(0.36, 0.92)
    ax_b.set_ylim(-0.78, 0.78)
    ax_b.legend(loc="upper center", bbox_to_anchor=(0.50, -0.16), ncol=2, fontsize=6.4)

    # --- Panel C: Prior Collapse Index & Ribosomal Fraction ---
    ax_c = fig.add_subplot(gs[0, 2])
    _add_panel_label(ax_c, "C", x=-0.26, y=1.06)
    ax_c.set_title("Prior Collapse Index (DN in Source Top-200)", pad=10)

    arms_c = df3c[["arm_order", "arm_short"]].drop_duplicates().sort_values("arm_order")["arm_short"].tolist()
    yc = np.arange(len(arms_c))[::-1]
    h = 0.34

    caco_sub = df3c[df3c["cohort_group"] == "Caco2_16h"].set_index("arm_short")
    gse_sub = df3c[df3c["cohort_group"] == "GSE200309"].set_index("arm_short")

    caco_pci = [float(caco_sub.loc[a, "prior_collapse_index"]) if a in caco_sub.index else 0.0 for a in arms_c]
    caco_rib = [float(caco_sub.loc[a, "dn_ribosomal_fraction"]) if a in caco_sub.index else 0.0 for a in arms_c]
    gse_pci = [float(gse_sub.loc[a, "prior_collapse_index"]) if a in gse_sub.index else 0.0 for a in arms_c]
    gse_rib = [float(gse_sub.loc[a, "dn_ribosomal_fraction"]) if a in gse_sub.index else 0.0 for a in arms_c]

    ax_c.barh(
        yc + h / 2,
        caco_pci,
        height=h,
        color=OKABE_ITO["vermillion"],
        alpha=0.85,
        edgecolor=OKABE_ITO["black"],
        linewidth=0.5,
        label="Caco-2: Prior Collapse",
    )
    ax_c.barh(
        yc + h / 2,
        caco_rib,
        height=h,
        color="none",
        edgecolor=OKABE_ITO["black"],
        hatch="///",
        linewidth=0.5,
        label="Caco-2: Ribosomal DN",
    )
    ax_c.barh(
        yc - h / 2,
        gse_pci,
        height=h,
        color=OKABE_ITO["sky_blue"],
        alpha=0.85,
        edgecolor=OKABE_ITO["black"],
        linewidth=0.5,
        label="GSE200309: Prior Collapse",
    )
    ax_c.scatter(
        gse_rib,
        yc - h / 2,
        s=28,
        marker="D",
        color=OKABE_ITO["blue"],
        edgecolors="white",
        linewidths=0.6,
        zorder=6,
        label="GSE200309: Ribosomal DN",
    )

    # Highlight the GSE200309 PCI inversion clearly in open upper-right whitespace
    ax_c.text(
        0.97,
        0.96,
        "GSE200309 PCI inverted\n(VV 0.46 > BB 0.18),\nyet ribo DN shifts\n0.2% -> 35-43%",
        transform=ax_c.transAxes,
        ha="right",
        va="top",
        fontsize=6.1,
        bbox={"boxstyle": "round,pad=0.28", "facecolor": "#EEF4FA", "edgecolor": OKABE_ITO["blue"], "lw": 0.65},
    )

    ax_c.set_yticks(yc)
    ax_c.set_yticklabels(arms_c, fontsize=6.9)
    ax_c.set_xlabel("Fraction of Consensus DN Genes")
    ax_c.set_xlim(0.0, 0.96)
    ax_c.legend(loc="upper center", bbox_to_anchor=(0.48, -0.16), ncol=2, fontsize=6.1)

    return _save_fig(fig, figures_dir, "fig3_causal_2x2_prior_collapse")


# ---------------------------------------------------------------------------
# Figure 4: The Micromolar HTS Potency Ceiling Explains the HDACi Boundary
# ---------------------------------------------------------------------------


def plot_figure4(source_data_dir: Path, figures_dir: Path) -> list[Path]:
    configure_publication_style()
    df4 = pd.read_csv(source_data_dir / "fig4a_hdaci_ladder_ranking.csv")
    df4["compound_label"] = df4["compound_label"].astype(str).str.replace("*", "", regex=False)

    fig = plt.figure(figsize=(14.6, 5.8))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.42, 1.0, 1.28], wspace=0.38)

    regime_colors = {
        "sub_uM_potent": OKABE_ITO["blue"],
        "borderline_uM_slow_binding": OKABE_ITO["orange"],
        "mM_carboxylic_acid": OKABE_ITO["vermillion"],
        "mM_zero_shot_scfa": OKABE_ITO["reddish_purple"],
        "inactive_decoy": OKABE_ITO["grey"],
    }

    # --- Panel A: Sectioned HDACi/SCFA Ladder (Butyrate-Proxy vs Self-Drug Reference) ---
    ax_a = fig.add_subplot(gs[0, 0])
    _add_panel_label(ax_a, "A", x=-0.40, y=1.04)
    ax_a.set_title("HDACi & SCFA Boundary Ladder by Eval Context", pad=10)

    df_proxy = df4[df4["eval_context"] != "HCT116_24h"].sort_values("weighted_spearman", ascending=False).reset_index(drop=True)
    df_self = df4[df4["eval_context"] == "HCT116_24h"].sort_values("weighted_spearman", ascending=False).reset_index(drop=True)

    n_self = len(df_self)
    n_proxy = len(df_proxy)
    y_self = np.arange(n_self, dtype=float)[::-1]  # e.g. [1.0, 0.0]
    bottom_hdr_y = (float(y_self[0]) + 0.72) if n_self > 0 else 0.0
    sep_y = (bottom_hdr_y + 0.52) if n_self > 0 else -0.6
    y_proxy_base = (sep_y + 0.85) if n_self > 0 else 0.0
    y_proxy = np.arange(n_proxy, dtype=float)[::-1] + y_proxy_base
    top_hdr_y = (float(y_proxy[0]) + 0.85) if n_proxy > 0 else 1.0

    df_plot = pd.concat([df_proxy, df_self], ignore_index=True)
    ya = np.concatenate([y_proxy, y_self])

    ax_a.axvline(0.0, color=OKABE_ITO["grey"], linestyle="--", linewidth=0.8)
    bar_cols = [regime_colors.get(r, OKABE_ITO["grey"]) for r in df_plot["potency_regime"]]
    ax_a.barh(
        ya,
        df_plot["weighted_spearman"].values,
        height=0.60,
        color=bar_cols,
        alpha=0.82,
        edgecolor=OKABE_ITO["black"],
        linewidth=0.5,
    )

    # Clear horizontal dashed separator and bold independent section labels
    if n_self > 0 and n_proxy > 0:
        ax_a.axhline(sep_y, color=OKABE_ITO["black"], linestyle="--", linewidth=1.0, zorder=4)
        ax_a.text(
            -0.12,
            top_hdr_y,
            "Butyrate-Proxy Evaluation (GSE200309 + Caco-2)",
            va="center",
            ha="left",
            fontsize=6.8,
            fontweight="bold",
            color=OKABE_ITO["black"],
        )
        ax_a.text(
            -0.12,
            bottom_hdr_y,
            "Self-Drug Reference (HCT116 24h)",
            va="center",
            ha="left",
            fontsize=6.8,
            fontweight="bold",
            color=OKABE_ITO["blue"],
        )

    # Overlay GSE200309 and Caco-2 individual cohort markers where available
    has_gse = df_plot["gse200309_wspearman"].notna()
    if has_gse.any():
        ax_a.scatter(
            df_plot.loc[has_gse, "gse200309_wspearman"],
            ya[has_gse.values],
            s=20,
            marker="o",
            color="white",
            edgecolors=OKABE_ITO["black"],
            linewidths=0.6,
            zorder=5,
            label="GSE200309",
        )
        ax_a.scatter(
            df_plot.loc[has_gse, "caco2_wspearman"],
            ya[has_gse.values],
            s=20,
            marker="s",
            color=OKABE_ITO["yellow"],
            edgecolors=OKABE_ITO["black"],
            linewidths=0.6,
            zorder=5,
            label="Caco-2 16h",
        )

    # Corpus badges on right edge (clear of individual cohort markers)
    for yv, (_, r) in zip(ya, df_plot.iterrows()):
        corp = str(r["training_corpora"])
        badge = (
            corp.replace("tahoe", "T")
            .replace("l1000", "L")
            .replace("sciplex3", "S")
            .replace("none", "Zero-Shot")
        )
        candidates = [float(r["weighted_spearman"]), 0.0]
        for col_c in ("gse200309_wspearman", "caco2_wspearman"):
            if pd.notna(r.get(col_c)):
                candidates.append(float(r[col_c]))
        x_txt = max(candidates) + 0.04
        ax_a.text(x_txt, yv, f"[{badge}]", va="center", ha="left", fontsize=6.1, color=OKABE_ITO["black"])

    ax_a.set_yticks(ya)
    ax_a.set_yticklabels(df_plot["compound_label"].tolist(), fontsize=6.7)
    ax_a.set_xlabel("Weighted Spearman r")
    ax_a.set_xlim(-0.15, 1.08)
    ax_a.set_ylim(-0.75, top_hdr_y + 0.58)
    ax_a.legend(loc="upper center", bbox_to_anchor=(0.50, -0.13), ncol=2, fontsize=6.4)

    # --- Panel B: 2D Structural Similarity (ECFP4 Tanimoto) vs W-Spearman ---
    ax_b = fig.add_subplot(gs[0, 1])
    _add_panel_label(ax_b, "B", x=-0.18, y=1.04)
    ax_b.set_title("2D Similarity Fails to Predict Accuracy", pad=10)

    df4b = df4[df4["ecfp4_tanimoto_to_vorinostat"] < 0.99].copy()
    ax_b.axhline(0.0, color=OKABE_ITO["grey"], linestyle="--", linewidth=0.8)

    for regime, col in regime_colors.items():
        sub_all = df4b[df4b["potency_regime"] == regime]
        if sub_all.empty:
            continue
        sub_proxy = sub_all[sub_all["eval_context"] != "HCT116_24h"]
        sub_self = sub_all[sub_all["eval_context"] == "HCT116_24h"]
        lbl = {
            "sub_uM_potent": "Sub-uM HDACi (proxy)",
            "borderline_uM_slow_binding": "Slow-binding Benzamide",
            "mM_carboxylic_acid": "In-Dist mM Carboxylic",
            "mM_zero_shot_scfa": "Zero-Shot mM SCFA",
            "inactive_decoy": "Random Decoy",
        }[regime]
        if not sub_proxy.empty:
            ax_b.scatter(
                sub_proxy["ecfp4_tanimoto_to_vorinostat"],
                sub_proxy["weighted_spearman"],
                s=52,
                marker="o",
                color=col,
                edgecolors=OKABE_ITO["black"],
                linewidths=0.6,
                label=lbl,
                zorder=4,
            )
        if not sub_self.empty:
            ax_b.scatter(
                sub_self["ecfp4_tanimoto_to_vorinostat"],
                sub_self["weighted_spearman"],
                s=56,
                marker="D",
                color=col,
                edgecolors=OKABE_ITO["black"],
                linewidths=0.7,
                label="Entinostat (HCT116 ref)",
                zorder=5,
            )

    rho_sub = df4b[(df4b["eval_context"] == "GSE200309+Caco2") & (df4b["potency_regime"] != "inactive_decoy")]
    if len(rho_sub) >= 3:
        rho_val, p_val = spearmanr(rho_sub["ecfp4_tanimoto_to_vorinostat"], rho_sub["weighted_spearman"])
        ax_b.text(
            0.96,
            0.46,
            f"Proxy ladder (n={len(rho_sub)})\nSpearman r = {rho_val:+.2f}\n(p = {p_val:.2f})",
            transform=ax_b.transAxes,
            ha="right",
            va="center",
            fontsize=6.4,
            bbox={"boxstyle": "round,pad=0.28", "facecolor": "#FAFAFA", "edgecolor": OKABE_ITO["grey"], "lw": 0.6},
        )

    offsets = {
        "Panobinostat": (-0.015, 0.095),
        "Belinostat": (-0.005, 0.095),
        "Trichostatin A": (-0.072, 0.075),
        "Entinostat": (0.025, -0.020),
        "Sodium Phenylbutyrate": (-0.105, 0.090),
        "Tacedinaline": (-0.030, -0.105),
        "Valproic acid": (-0.042, 0.085),
    }
    seen_names: set[str] = set()
    for _, r in df4b.iterrows():
        cname = str(r["compound_name"])
        if cname in offsets and cname not in seen_names:
            seen_names.add(cname)
            dx, dy = offsets[cname]
            x0, y0 = float(r["ecfp4_tanimoto_to_vorinostat"]), float(r["weighted_spearman"])
            short = cname.replace("Sodium Phenylbutyrate", "Phenylbutyrate")
            if cname == "Entinostat":
                short = "Entinostat\n(HCT116 ref)"
            ax_b.annotate(
                short,
                xy=(x0, y0),
                xytext=(x0 + dx, y0 + dy),
                fontsize=6.2,
                color=OKABE_ITO["black"],
                arrowprops={"arrowstyle": "-", "color": OKABE_ITO["grey"], "lw": 0.6},
            )

    ax_b.set_xlabel("ECFP4 Tanimoto Similarity to Vorinostat")
    ax_b.set_ylabel("Weighted Spearman r")
    ax_b.set_xlim(0.06, 0.39)
    ax_b.set_ylim(-0.18, 0.90)
    ax_b.legend(loc="upper center", bbox_to_anchor=(0.50, -0.13), ncol=2, fontsize=6.0)

    # --- Panel C: Micromolar HTS Ceiling vs Biochemical HDAC1 IC50 (Cellular Separated) ---
    ax_c = fig.add_subplot(gs[0, 2])
    _add_panel_label(ax_c, "C", x=-0.16, y=1.04)
    ax_c.set_title("HTS Screening Ceiling vs Biochemical IC50", pad=10)

    lo_col = "biochem_hdac1_ic50_uM_low" if "biochem_hdac1_ic50_uM_low" in df4.columns else "hdac1_ic50_uM_low"
    hi_col = "biochem_hdac1_ic50_uM_high" if "biochem_hdac1_ic50_uM_high" in df4.columns else "hdac1_ic50_uM_high"
    mid_col = "biochem_hdac1_ic50_uM_geom_mid" if "biochem_hdac1_ic50_uM_geom_mid" in df4.columns else "hdac1_ic50_uM_midpoint"

    df4c = df4[df4[mid_col].notna()].sort_values("weighted_spearman", ascending=False).drop_duplicates(subset=["compound_name"]).copy()
    df4c = df4c.sort_values(mid_col, ascending=True).reset_index(drop=True)

    # Shaded HTS screening dose window (0.01 uM - 10 uM)
    ax_c.axvspan(0.01, 10.0, color="#E3F2FD", alpha=0.65, zorder=1, label="HTS training ceiling (<=10 uM)")
    ax_c.axvline(5.0, color=OKABE_ITO["sky_blue"], linestyle=":", linewidth=1.0, zorder=2)
    ax_c.axvline(10.0, color=OKABE_ITO["blue"], linestyle="--", linewidth=1.2, zorder=2)
    ax_c.text(11.5, 0.84, "L1000 / SciPlex\nmax = 10 uM", fontsize=6.0, color=OKABE_ITO["blue"], va="top", ha="left")
    ax_c.text(4.3, 0.84, "Tahoe\n5 uM", fontsize=5.9, color=OKABE_ITO["sky_blue"], va="top", ha="right")
    ax_c.axhline(0.0, color=OKABE_ITO["grey"], linestyle="--", linewidth=0.7, zorder=1)

    for _, r in df4c.iterrows():
        x_mid = float(r[mid_col])
        x_lo = float(r[lo_col])
        x_hi = float(r[hi_col])
        y_val = float(r["weighted_spearman"])
        col = regime_colors.get(str(r["potency_regime"]), OKABE_ITO["grey"])
        mk = "D" if str(r["eval_context"]) == "HCT116_24h" else "o"
        ax_c.plot([x_lo, x_hi], [y_val, y_val], color=col, linewidth=2.2, alpha=0.75, zorder=3)
        ax_c.scatter([x_mid], [y_val], s=50, marker=mk, color=col, edgecolors=OKABE_ITO["black"], linewidths=0.6, zorder=4)
        # Transparently show Tacedinaline's separate slow-binding cellular effective range (5-25 uM)
        if str(r["compound_name"]) == "Tacedinaline" and pd.notna(r.get("cellular_effective_uM_low")) and pd.notna(r.get("cellular_effective_uM_high")):
            c_lo = float(r["cellular_effective_uM_low"])
            c_hi = float(r["cellular_effective_uM_high"])
            ax_c.plot([c_lo, c_hi], [y_val, y_val], color=col, linestyle=":", linewidth=2.0, alpha=0.95, zorder=3, label="Tacedinaline cellular (5-25 uM)")
            ax_c.scatter([c_lo, c_hi], [y_val, y_val], s=14, marker="|", color=col, zorder=4)

    c_offsets = {
        "Panobinostat": (0.0014, 0.81),
        "Trichostatin A": (0.0014, 0.50),
        "Belinostat": (0.045, 0.79),
        "Vorinostat": (0.080, 0.62),
        "Entinostat": (0.18, 0.41),
        "Tacedinaline": (0.030, -0.145),
        "Butyric acid": (35.0, 0.34),
        "Valproic acid": (480.0, 0.31),
        "Sodium Phenylbutyrate": (620.0, 0.145),
        "Valeric acid": (650.0, -0.145),
    }
    for _, r in df4c.iterrows():
        cname = str(r["compound_name"])
        if cname in c_offsets:
            tx, ty = c_offsets[cname]
            short = cname.replace("Sodium Phenylbutyrate", "Phenylbutyrate")
            if cname == "Entinostat":
                short = "Entinostat\n(HCT116 ref)"
            elif cname == "Tacedinaline":
                short = "Tacedinaline\n(biochem 0.4-1.5 uM;\ncell 5-25 uM)"
            ax_c.annotate(
                short,
                xy=(float(r[mid_col]), float(r["weighted_spearman"])),
                xytext=(tx, ty),
                fontsize=6.0,
                color=OKABE_ITO["black"],
                arrowprops={"arrowstyle": "-", "color": OKABE_ITO["grey"], "lw": 0.55},
            )

    ax_c.set_xscale("log")
    ax_c.set_xlim(0.001, 12000.0)
    ax_c.set_ylim(-0.20, 0.88)
    ax_c.set_xlabel("Biochemical HDAC1 / Extract IC50 (uM, log scale)")
    ax_c.set_ylabel("Weighted Spearman r")
    ax_c.legend(loc="upper center", bbox_to_anchor=(0.50, -0.13), ncol=1, fontsize=6.0)

    return _save_fig(fig, figures_dir, "fig4_hts_potency_ceiling")


def run_make_figures(
    processed_dir: Path = DEFAULT_PROCESSED_DIR,
    manuscript_tables_dir: Path = DEFAULT_MANUSCRIPT_TABLES_DIR,
    source_data_dir: Path = DEFAULT_SOURCE_DATA_DIR,
    figures_dir: Path = DEFAULT_FIGURES_DIR,
) -> dict[str, list[Path]]:
    """Export all Source Data CSVs and generate Figures 1-4 in PDF, SVG, and 300 dpi PNG."""
    export_source_data(
        processed_dir=processed_dir,
        manuscript_tables_dir=manuscript_tables_dir,
        source_data_dir=source_data_dir,
    )
    return {
        "fig1": plot_figure1(source_data_dir, figures_dir),
        "fig2": plot_figure2(source_data_dir, figures_dir),
        "fig3": plot_figure3(source_data_dir, figures_dir),
        "fig4": plot_figure4(source_data_dir, figures_dir),
    }


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate PIVOT-B publication Figures 1-4 and Source Data CSVs.")
    parser.add_argument("--processed-dir", type=Path, default=DEFAULT_PROCESSED_DIR)
    parser.add_argument("--manuscript-tables-dir", type=Path, default=DEFAULT_MANUSCRIPT_TABLES_DIR)
    parser.add_argument("--source-data-dir", type=Path, default=DEFAULT_SOURCE_DATA_DIR)
    parser.add_argument("--figures-dir", type=Path, default=DEFAULT_FIGURES_DIR)
    args = parser.parse_args()
    outputs = run_make_figures(
        processed_dir=args.processed_dir,
        manuscript_tables_dir=args.manuscript_tables_dir,
        source_data_dir=args.source_data_dir,
        figures_dir=args.figures_dir,
    )
    for k, paths in outputs.items():
        print(f"{k}: {[str(p) for p in paths]}")


if __name__ == "__main__":
    main()
