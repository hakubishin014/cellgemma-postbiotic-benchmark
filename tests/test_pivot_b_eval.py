"""Unit tests for PIVOT-B causal dissection evaluation pipeline (4a, 4b, 4c)."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pandas as pd
import pytest

from src.evaluation.eval_pivot_b import (
    compute_2x2_causal_decomposition,
    evaluate_negctrl_4d,
    evaluate_pivot_b_directory,
)


def _synthetic_deg_df(up_genes: list[str], down_genes: list[str], neutral_genes: list[str]) -> pd.DataFrame:
    rows = []
    for idx, g in enumerate(up_genes):
        lfc = 3.0 - 0.04 * idx
        rows.append({"gene": g, "baseMean": 500.0, "log2FoldChange": lfc, "lfcSE": 0.2, "stat": lfc * 5.0, "pvalue": 1e-6, "padj": 1e-4})
    for idx, g in enumerate(down_genes):
        lfc = -3.0 + 0.04 * idx
        rows.append({"gene": g, "baseMean": 500.0, "log2FoldChange": lfc, "lfcSE": 0.2, "stat": lfc * 5.0, "pvalue": 1e-6, "padj": 1e-4})
    for idx, g in enumerate(neutral_genes):
        lfc = 0.02 if idx % 2 == 0 else -0.02
        rows.append({"gene": g, "baseMean": 200.0, "log2FoldChange": lfc, "lfcSE": 0.5, "stat": lfc * 0.2, "pvalue": 0.85, "padj": 0.95})
    return pd.DataFrame(rows).set_index("gene")


def _make_out_rec(
    contrast_id: str,
    cgk: str,
    split_id: str,
    mode: str,
    control_arm: str,
    compound_id: str,
    leakage_tier: str,
    seed: int,
    up_genes: list[str],
    down_genes: list[str],
    diag_exp: str | None = None,
) -> dict[str, Any]:
    rec: dict[str, Any] = {
        "cohort": contrast_id.split("__")[0],
        "contrast_id": contrast_id,
        "control_group_key": cgk,
        "split_id": split_id,
        "mode": mode,
        "control_arm": control_arm,
        "compound_id": compound_id,
        "leakage_tier": leakage_tier,
        "seed": seed,
        "prompt_tokens": 300,
        "generated_tokens": 80,
        "latency_sec": 0.4,
        "up_genes": up_genes,
        "down_genes": down_genes,
        "n_up": len(up_genes),
        "n_down": len(down_genes),
        "n_total_tokens": len(up_genes) + len(down_genes),
        "n_invalid_tokens": 0,
        "n_out_of_vocab": 0,
        "duplicate_count": 0,
        "parse_success_rate": 1.0,
        "parse_failed": False,
    }
    if diag_exp is not None:
        rec["diagnostic_experiment"] = diag_exp
    return rec


def test_2x2_causal_decomposition_separates_name_vs_smiles_main_effects() -> None:
    # Pure SMILES-driven synthetic case: Vor SMILES gives 0.90 regardless of Name; But SMILES gives 0.40
    df_smiles = pd.DataFrame(
        [
            {"arm_label": "vor_name__vor_smiles__5uM", "sign_acc_top50": 0.90, "weighted_spearman": 0.70},
            {"arm_label": "vor_name__but_smiles__5uM", "sign_acc_top50": 0.42, "weighted_spearman": 0.02},
            {"arm_label": "but_name__vor_smiles__5uM", "sign_acc_top50": 0.88, "weighted_spearman": 0.68},
            {"arm_label": "but_name__but_smiles__gate1", "sign_acc_top50": 0.40, "weighted_spearman": 0.00},
        ]
    )
    eff = compute_2x2_causal_decomposition(df_smiles, metrics=("sign_acc_top50", "weighted_spearman"))
    by_m = {r["metric"]: r for r in eff.to_dict(orient="records")}

    assert by_m["sign_acc_top50"]["smiles_main_effect"] == pytest.approx(0.48, abs=1e-6)
    assert by_m["sign_acc_top50"]["name_main_effect"] == pytest.approx(0.02, abs=1e-6)
    assert by_m["weighted_spearman"]["smiles_main_effect"] == pytest.approx(0.68, abs=1e-6)
    assert by_m["weighted_spearman"]["name_main_effect"] == pytest.approx(0.02, abs=1e-6)


def test_end_to_end_evaluate_pivot_b_directory_on_synthetic_fixture(tmp_path: Path) -> None:
    proc_dir = tmp_path / "gate1_processed"
    deg_dir = proc_dir / "ground_truth_degs"
    base_dir = proc_dir / "baselines"
    inf_dir = proc_dir / "inference_outputs"
    for d in (deg_dir, base_dir, inf_dir):
        d.mkdir(parents=True, exist_ok=True)

    up_sig = [f"UP{i}" for i in range(25)] + ["CDKN1A", "GADD45A", "MUC2", "OCLN", "SLC26A3"]
    dn_sig = [f"DN{i}" for i in range(25)] + ["MYC", "CCND1", "MKI67", "TNF", "NFKBIA"]
    bg = [f"BG{i}" for i in range(60)]
    gt = _synthetic_deg_df(up_sig, dn_sig, bg)

    # Save GT DEGs and baselines for the 3 anchor contrasts
    slots = [
        ("GSE200309__butyrate_10mM", "GSE200309__control_water", ["split_0", "split_1"]),
        ("GSE298547__Caco2_16h_butyrate", "GSE298547__Caco2_16h_vehicle", ["split_0", "split_1"]),
        ("GSE298547__HCT116_HPLM_24h_entinostat", "GSE298547__HCT116_HPLM_24h_DMSO", ["split_0", "split_1", "split_2"]),
    ]
    for cid, _, splits in slots:
        for sp in splits:
            gt.to_parquet(deg_dir / f"{cid}__{sp}.parquet")
            base_payload = {
                "contrast_id": cid,
                "split_id": sp,
                "source_genes": up_sig + dn_sig + bg[:40],
                "mode_b_genes": {"tahoe": up_sig + dn_sig + bg[:40]},
            }
            (base_dir / f"{cid}__{sp}.json").write_text(json.dumps(base_payload), encoding="utf-8")

    # Build synthetic Gate 1 baseline outputs (target butyrate, vorinostat_positive_control, random_smiles_control, entinostat 5 uM)
    gate1_recs: list[dict[str, Any]] = []
    for seed in range(42, 47):
        for cid, cgk in [
            ("GSE200309__butyrate_10mM", "GSE200309__control_water"),
            ("GSE298547__Caco2_16h_butyrate", "GSE298547__Caco2_16h_vehicle"),
        ]:
            for sp, mode in [("split_0", "mode_b_tahoe"), ("split_1", "mode_b_tahoe"), ("split_0", "mode_a_zero_shift")]:
                # Gate 1 butyrate target: weak/inverted
                gate1_recs.append(_make_out_rec(cid, cgk, sp, mode, "target", "butyrate", "tier3_strict_zero_shot", seed, bg[:25], bg[25:50]))
                # Gate 1 Vorinostat positive control: strong match
                gate1_recs.append(_make_out_rec(cid, cgk, sp, mode, "vorinostat_positive_control", "vorinostat", "control_positive_in_dist", seed, up_sig, dn_sig))
                # Gate 1 Random SMILES control: noise
                gate1_recs.append(_make_out_rec(cid, cgk, sp, mode, "random_smiles_control", "random_smiles_control", "control_decoy", seed, bg[10:35], bg[35:60]))
        for sp in ("split_0", "split_1", "split_2"):
            for mode in ("mode_a_zero_shift", "mode_b_tahoe"):
                gate1_recs.append(
                    _make_out_rec(
                        "GSE298547__HCT116_HPLM_24h_entinostat",
                        "GSE298547__HCT116_HPLM_24h_DMSO",
                        sp,
                        mode,
                        "target",
                        "entinostat",
                        "tier1_exact_in_dist",
                        seed,
                        up_sig,
                        dn_sig,
                    )
                )

    gate1_path = inf_dir / "gate1_outputs.jsonl"
    gate1_path.write_text("\n".join(json.dumps(r) for r in gate1_recs) + "\n", encoding="utf-8")

    # Build synthetic PIVOT-B diagnostic outputs (4a, 4b, 4c)
    diag_recs: list[dict[str, Any]] = []
    for seed in range(42, 47):
        for cid, cgk in [
            ("GSE200309__butyrate_10mM", "GSE200309__control_water"),
            ("GSE298547__Caco2_16h_butyrate", "GSE298547__Caco2_16h_vehicle"),
        ]:
            for sp, mode in [("split_0", "mode_b_tahoe"), ("split_1", "mode_b_tahoe"), ("split_0", "mode_a_zero_shift")]:
                # 4a arms (simulate lexical-driven Vorinostat name trigger)
                diag_recs.append(_make_out_rec(cid, cgk, sp, mode, "diag_4a__swap_vor_name__but_smiles__5uM", "swap_vor_name_but_smiles", "diagnostic_lexical_vs_structural", seed, up_sig, dn_sig, "4a_name_smiles_swap"))
                diag_recs.append(_make_out_rec(cid, cgk, sp, mode, "diag_4a__swap_but_name__vor_smiles__5uM", "swap_but_name_vor_smiles", "diagnostic_lexical_vs_structural", seed, bg[:25], bg[25:50], "4a_name_smiles_swap"))
                diag_recs.append(_make_out_rec(cid, cgk, sp, mode, "diag_4a__swap_vor_name__rand_smiles__5uM", "swap_vor_name_rand_smiles", "diagnostic_lexical_only", seed, up_sig, dn_sig, "4a_name_smiles_swap"))
                diag_recs.append(_make_out_rec(cid, cgk, sp, mode, "diag_4a__swap_unknown_name__vor_smiles__5uM", "swap_unknown_name_vor_smiles", "diagnostic_structural_only", seed, bg[:25], bg[25:50], "4a_name_smiles_swap"))
                diag_recs.append(_make_out_rec(cid, cgk, sp, mode, "diag_4a__swap_vor_name__vor_smiles__5000uM", "vorinostat_5000uM_conc_ctrl", "diagnostic_conc_control", seed, up_sig, dn_sig, "4a_name_smiles_swap"))
                diag_recs.append(_make_out_rec(cid, cgk, sp, mode, "diag_4a__butyrate_form_sodium_salt__5000uM", "sodium_butyrate_salt", "tier3_strict_zero_shot", seed, bg[:25], bg[25:50], "4a_name_smiles_swap"))
                diag_recs.append(_make_out_rec(cid, cgk, sp, mode, "diag_4a__butyrate_form_noncanonical__5000uM", "butyrate_noncanonical_smiles", "tier3_strict_zero_shot", seed, bg[:25], bg[25:50], "4a_name_smiles_swap"))

                # 4b arms (In-Dist HDACi succeed, zero-shot valerate fails)
                for arm_id, comp_id, tier, good in [
                    ("diag_4b__valproic_acid__1000uM", "valproic_acid", "tier1_exact_in_dist", True),
                    ("diag_4b__sodium_phenylbutyrate__1000uM", "sodium_phenylbutyrate", "tier1_exact_in_dist", True),
                    ("diag_4b__trichostatin_a__1uM", "trichostatin_a", "tier1_exact_in_dist", True),
                    ("diag_4b__panobinostat__1uM", "panobinostat", "tier1_exact_in_dist", True),
                    ("diag_4b__belinostat__1uM", "belinostat", "tier1_exact_in_dist", True),
                    ("diag_4b__tacedinaline__5uM", "tacedinaline", "tier1_exact_in_dist", True),
                    ("diag_4b__valerate__5000uM", "valerate", "tier3_strict_zero_shot", False),
                ]:
                    u = up_sig if good else bg[:25]
                    d = dn_sig if good else bg[25:50]
                    diag_recs.append(_make_out_rec(cid, cgk, sp, mode, arm_id, comp_id, tier, seed, u, d, "4b_hdaci_boundary_ladder"))

        # 4c Entinostat 1 uM
        for sp in ("split_0", "split_1", "split_2"):
            for mode in ("mode_a_zero_shift", "mode_b_tahoe"):
                diag_recs.append(
                    _make_out_rec(
                        "GSE298547__HCT116_HPLM_24h_entinostat",
                        "GSE298547__HCT116_HPLM_24h_DMSO",
                        sp,
                        mode,
                        "diag_4c__entinostat_1uM_matched",
                        "entinostat",
                        "tier1_exact_in_dist",
                        seed,
                        up_sig,
                        dn_sig,
                        "4c_entinostat_1uM_conc_check",
                    )
                )

    diag_path = inf_dir / "pivot_b_diagnostic_outputs.jsonl"
    diag_path.write_text("\n".join(json.dumps(r) for r in diag_recs) + "\n", encoding="utf-8")

    md_out = tmp_path / "PIVOT_B_DIAGNOSTIC_REPORT.md"
    summary = evaluate_pivot_b_directory(
        processed_dir=proc_dir,
        diagnostic_jsonl=diag_path,
        gate1_jsonl=gate1_path,
        markdown_report_path=md_out,
    )

    out_dir = proc_dir / "eval_tables" / "pivot_b"
    assert summary["n_diagnostic_records"] == len(diag_recs)
    assert (out_dir / "pivot_b_per_split_metrics.csv").exists()
    assert (out_dir / "pivot_b_4a_name_smiles_2x2.csv").exists()
    assert (out_dir / "pivot_b_4a_causal_effects.csv").exists()
    assert (out_dir / "pivot_b_4b_hdaci_boundary_ladder.csv").exists()
    assert (out_dir / "pivot_b_4c_entinostat_conc_check.csv").exists()
    assert (out_dir / "pivot_b_eval_summary.json").exists()
    assert md_out.exists()

    eff_df = pd.read_csv(out_dir / "pivot_b_4a_causal_effects.csv")
    sa_eff = eff_df[eff_df["metric"] == "sign_acc_top50"].iloc[0]
    assert float(sa_eff["name_main_effect"]) > 0.35
    assert abs(float(sa_eff["smiles_main_effect"])) < 0.05

    ent_df = pd.read_csv(out_dir / "pivot_b_4c_entinostat_conc_check.csv")
    assert len(ent_df) == 2  # mode_a_zero_shift & mode_b_tahoe
    assert all(ent_df["consensus_jaccard_1uM_vs_5uM"] > 0.99)

    md_text = md_out.read_text(encoding="utf-8")
    assert "Name vs. SMILES" in md_text
    assert "Structural Boundary Ladder" in md_text
    assert "Entinostat" in md_text


def test_evaluate_negctrl_4d_side_by_side_on_shared_control_group(tmp_path: Path) -> None:
    proc_dir = tmp_path / "gate1_processed"
    deg_dir = proc_dir / "ground_truth_degs"
    base_dir = proc_dir / "baselines"
    inf_dir = proc_dir / "inference_outputs"
    for d in (deg_dir, base_dir, inf_dir):
        d.mkdir(parents=True, exist_ok=True)

    genes = [f"G{i}" for i in range(60)]
    up_true = genes[:20]
    dn_true = genes[20:40]

    # Two contrasts sharing the same control_group_key on split_0: 1 butyrate (hdaci_scfa) + 1 acetate (non_hdaci_tier3)
    gt_but = _synthetic_deg_df(up_true, dn_true, genes[40:])
    gt_ace = _synthetic_deg_df(dn_true, up_true, genes[40:])
    gt_but.to_parquet(deg_dir / "GSE200309__butyrate_10mM__split_0.parquet")
    gt_ace.to_parquet(deg_dir / "GSE200309__acetate_10mM__split_0.parquet")

    for cid in ("GSE200309__butyrate_10mM", "GSE200309__acetate_10mM"):
        (base_dir / f"{cid}__split_0.json").write_text(
            json.dumps({"source_genes": genes, "mode_b_genes": {"tahoe": genes}}),
            encoding="utf-8",
        )

    def _rec(cid: str, cgk: str, comp: str, arm: str, seed: int, up: list[str], dn: list[str]) -> dict:
        return {
            "cohort": "GSE200309",
            "contrast_id": cid,
            "control_group_key": cgk,
            "compound_id": comp,
            "leakage_tier": "tier3_strict_zero_shot",
            "split_id": "split_0",
            "mode": "mode_b_tahoe",
            "control_arm": arm,
            "seed": seed,
            "up_genes": up,
            "down_genes": dn,
            "parse_failed": False,
            "parse_success_rate": 1.0,
            "generated_tokens": 512,
        }

    cgk = "GSE200309__control_water"
    g1_rows: list[dict] = []
    neg_rows: list[dict] = []
    for seed in (42, 43, 44):
        # Vorinostat matches butyrate GT strongly
        g1_rows.append(_rec("GSE200309__butyrate_10mM", cgk, "vorinostat", "vorinostat_positive_control", seed, up_true, dn_true))
        # Random decoy mixed/null
        g1_rows.append(_rec("GSE200309__butyrate_10mM", cgk, "random", "random_smiles_control", seed, genes[40:50], genes[50:60]))
        # Target fails on butyrate
        g1_rows.append(_rec("GSE200309__butyrate_10mM", cgk, "butyrate", "target", seed, dn_true, up_true))
        # Target fails on acetate
        g1_rows.append(_rec("GSE200309__acetate_10mM", cgk, "acetate", "target", seed, up_true, dn_true))
        # Negative controls (Trametinib & 5-FU) do NOT match butyrate GT
        neg_rows.append(_rec("GSE200309__butyrate_10mM", cgk, "trametinib", "diag_4d__trametinib__1uM", seed, dn_true[:10] + genes[40:50], up_true[:10] + genes[50:60]))
        neg_rows.append(_rec("GSE200309__butyrate_10mM", cgk, "5_fluorouracil", "diag_4d__5fu__5uM", seed, genes[40:50], genes[50:60]))

    g1_path = inf_dir / "gate1_outputs.jsonl"
    neg_path = inf_dir / "pivot_b_negctrl_4d_outputs.jsonl"
    g1_path.write_text("\n".join(json.dumps(r) for r in g1_rows) + "\n", encoding="utf-8")
    neg_path.write_text("\n".join(json.dumps(r) for r in neg_rows) + "\n", encoding="utf-8")

    out_csv = proc_dir / "eval_tables" / "manuscript" / "table_negctrl_4d.csv"
    summary = evaluate_negctrl_4d(
        processed_dir=proc_dir,
        negctrl_jsonl=neg_path,
        gate1_jsonl=g1_path,
        output_csv=out_csv,
    )

    assert out_csv.exists()
    assert summary["n_negctrl_records"] == 6
    assert summary["n_covered_contrasts_total"] == 2
    df = pd.read_csv(out_csv)
    assert set(df["contrast_id"]) == {"GSE200309__butyrate_10mM", "GSE200309__acetate_10mM"}
    hdaci_sum = {r["control_arm"]: r for r in summary["group_summaries"]["hdaci_scfa"]}
    assert hdaci_sum["vorinostat_positive_control"]["mean_weighted_spearman"] > 0.8
    assert hdaci_sum["diag_4d__trametinib__1uM"]["mean_weighted_spearman"] < 0.0
    assert hdaci_sum["vorinostat_positive_control"]["n_positive_wspearman"] == 1
    assert "non_hdaci_tier3" in summary["group_summaries"]
