"""Unit tests for Gate 1 inference runner (idempotency/resume) and quantitative evaluation pipeline."""

from __future__ import annotations

import gzip
import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import pytest

from src.evaluation.eval_gate1 import (
    GUT_PATHWAY_MODULES,
    compute_active_token_gating_diagnostics,
    compute_de_recovery_metrics,
    compute_inflammation_context_shift,
    compute_pathway_nes_concordance,
    compute_repeat_stability,
    compute_sign_accuracy,
    compute_systema_specificity,
    compute_weighted_spearman,
    evaluate_gate1_directory,
    paired_permutation_test,
    stratify_by_leakage_tier,
)
from src.inference.run_gate1 import (
    JsonlCheckpointWriter,
    build_output_record,
    filter_pending_records,
    iter_manifest_records,
    load_completed_keys,
    make_resume_key,
    run_batched_inference_loop,
)


# ---------------------------------------------------------------------------
# Tests for src/inference/run_gate1.py (idempotency, gzip, flush, schema)
# ---------------------------------------------------------------------------


def _sample_manifest_records(n: int = 5) -> list[dict[str, Any]]:
    records = []
    for i in range(n):
        records.append(
            {
                "cohort": "GSE200309",
                "contrast_id": "GSE200309__butyrate_1mM",
                "control_group_key": "GSE200309__control_water",
                "split_id": "split_0",
                "mode": "mode_a_zero_shift",
                "control_arm": "target",
                "compound_id": "butyrate",
                "leakage_tier": "tier3_strict_zero_shot",
                "seed": 42 + i,
                "perturbation_description": "Drug name: Butyric acid\nDrug SMILES: CCCC(=O)O\nConcentration: 1000 uM",
                "source_genes": ["EPCAM", "KRT8", "MUC2"],
                "mean_global_genes": ["EPCAM", "KRT8", "MUC2"],
                "prompt": f"<bos><|turn>user\nDummy prompt {i}\nTarget: <turn|>\n<|turn>model\n",
            }
        )
    return records


def test_iter_manifest_records_supports_plain_and_gzip(tmp_path: Path) -> None:
    recs = _sample_manifest_records(3)
    plain = tmp_path / "manifest.jsonl"
    gz = tmp_path / "manifest.jsonl.gz"

    payload = "\n".join(json.dumps(r) for r in recs) + "\n"
    plain.write_text(payload, encoding="utf-8")
    with gzip.open(gz, "wt", encoding="utf-8") as fh:
        fh.write(payload)

    assert list(iter_manifest_records(plain)) == recs
    assert list(iter_manifest_records(gz)) == recs


def test_idempotent_resume_skips_completed_and_handles_corrupt_tail(tmp_path: Path) -> None:
    recs = _sample_manifest_records(5)
    out_path = tmp_path / "outputs.jsonl"
    # Write 2 valid completed records + 1 truncated JSON tail (simulating crash mid-write)
    r0 = build_output_record(recs[0], "+CDKN1A +MUC2 -MYC", prompt_tokens=100, generated_tokens=12, latency_sec=0.5)
    r1 = build_output_record(recs[1], "+CDKN1A -MYC", prompt_tokens=100, generated_tokens=8, latency_sec=0.4)
    out_path.write_text(
        json.dumps(r0) + "\n" + json.dumps(r1) + "\n" + '{"contrast_id": "TRUNCATED',
        encoding="utf-8",
    )

    completed = load_completed_keys(out_path)
    assert len(completed) == 2
    assert make_resume_key(recs[0]) in completed
    assert make_resume_key(recs[1]) in completed

    pending = filter_pending_records(recs, completed)
    assert [r["seed"] for r in pending] == [44, 45, 46]


def test_build_output_record_parse_flags() -> None:
    rec = _sample_manifest_records(1)[0]
    good = build_output_record(
        rec,
        "+CDKN1A +MUC2 -MYC -CCND1",
        prompt_tokens=200,
        generated_tokens=16,
        latency_sec=0.8,
    )
    assert good["parse_failed"] is False
    assert good["up_genes"] == ["CDKN1A", "MUC2"]
    assert good["down_genes"] == ["MYC", "CCND1"]
    assert good["parse_success_rate"] == pytest.approx(1.0)
    assert good["n_invalid_tokens"] == 0

    bad = build_output_record(
        rec,
        "I am sorry I cannot predict gene expression",
        prompt_tokens=200,
        generated_tokens=20,
        latency_sec=0.9,
    )
    assert bad["parse_failed"] is True
    assert bad["up_genes"] == []
    assert bad["down_genes"] == []
    assert bad["parse_success_rate"] == pytest.approx(0.0)


def test_checkpoint_writer_flushes_every_n_and_batched_loop_resumes(tmp_path: Path) -> None:
    recs = _sample_manifest_records(5)
    out_path = tmp_path / "run_out.jsonl"

    calls: list[list[int]] = []

    def fake_generate(batch: list[dict[str, Any]], seed: int) -> list[tuple[str, int, int, float]]:
        calls.append([r["seed"] for r in batch])
        return [("+CDKN1A -MYC", 120, 10, 0.25) for _ in batch]

    # First run: process first 3 records only
    stats1 = run_batched_inference_loop(
        records=recs[:3],
        output_path=out_path,
        generate_batch_fn=fake_generate,
        batch_size=2,
        flush_every=2,
    )
    assert stats1["processed_now"] == 3
    assert stats1["skipped_existing"] == 0
    assert stats1["flush_count"] >= 2

    # Second run on full 5 records: must skip the first 3 and process only remaining 2
    stats2 = run_batched_inference_loop(
        records=recs,
        output_path=out_path,
        generate_batch_fn=fake_generate,
        batch_size=2,
        flush_every=2,
    )
    assert stats2["skipped_existing"] == 3
    assert stats2["processed_now"] == 2
    assert len(load_completed_keys(out_path)) == 5

    # Verify writer standalone flush behavior
    chk = tmp_path / "chk.jsonl"
    with JsonlCheckpointWriter(chk, flush_every=2) as writer:
        for i in range(5):
            writer.write({"i": i})
        assert writer.flush_count == 2  # flushed at 2 and 4
    assert writer.flush_count == 3  # final flush on exit


# ---------------------------------------------------------------------------
# Tests for src/evaluation/eval_gate1.py (5 reinforcement pillars)
# ---------------------------------------------------------------------------


def _synthetic_deg_df(up_genes: list[str], down_genes: list[str], neutral_genes: list[str]) -> pd.DataFrame:
    rows = []
    for idx, g in enumerate(up_genes):
        lfc = 3.0 - 0.05 * idx
        rows.append({"gene": g, "baseMean": 500.0, "log2FoldChange": lfc, "lfcSE": 0.2, "stat": lfc * 5.0, "pvalue": 1e-6, "padj": 1e-4})
    for idx, g in enumerate(down_genes):
        lfc = -3.0 + 0.05 * idx
        rows.append({"gene": g, "baseMean": 500.0, "log2FoldChange": lfc, "lfcSE": 0.2, "stat": lfc * 5.0, "pvalue": 1e-6, "padj": 1e-4})
    for idx, g in enumerate(neutral_genes):
        lfc = 0.02 if idx % 2 == 0 else -0.02
        rows.append({"gene": g, "baseMean": 200.0, "log2FoldChange": lfc, "lfcSE": 0.5, "stat": lfc * 0.2, "pvalue": 0.85, "padj": 0.95})
    return pd.DataFrame(rows).set_index("gene")


def test_rank_residual_metrics_perfect_vs_inverted() -> None:
    up = [f"UP{i}" for i in range(30)]
    down = [f"DN{i}" for i in range(30)]
    neu = [f"NEU{i}" for i in range(60)]
    gt = _synthetic_deg_df(up, down, neu)

    perfect_acc = compute_sign_accuracy(up, down, gt, ks=(20, 50, 100))
    assert perfect_acc["sign_acc_top20"] == pytest.approx(1.0)
    assert perfect_acc["sign_acc_top50"] == pytest.approx(1.0)
    assert perfect_acc["sign_acc_all"] == pytest.approx(1.0)

    inv_acc = compute_sign_accuracy(down, up, gt, ks=(20, 50))
    assert inv_acc["sign_acc_top20"] == pytest.approx(0.0)
    assert inv_acc["sign_acc_top50"] == pytest.approx(0.0)

    w_perf = compute_weighted_spearman(up, down, gt)
    w_inv = compute_weighted_spearman(down, up, gt)
    assert w_perf["weighted_spearman"] > 0.95
    assert w_inv["weighted_spearman"] < -0.95

    rec_perf = compute_de_recovery_metrics(up, down, gt)
    assert rec_perf["de_auroc"] > 0.95
    assert rec_perf["de_auprc"] > 0.90
    assert rec_perf["de_precision_at_50"] == pytest.approx(1.0)
    assert rec_perf["de_recall_at_50"] == pytest.approx(50.0 / 60.0)
    assert rec_perf["de_enrichment_or_at_50"] > 10.0
    assert rec_perf["de_fisher_p_at_50"] < 1e-10


def test_de_auprc_zero_score_invariant_to_padj_sort_order() -> None:
    """Regression test for Critic Bug 2a: mergesort tie-breaking leakage on padj-sorted deg_df.

    With N=15,000 genes and P=5,800 DEGs sorted ascending by padj, an uninformative all-zero
    prediction MUST return AUPRC ~= base rate (5800/15000 = 0.3867), never ~0.933, and MUST be
    bit-for-bit invariant to row ordering of deg_df.
    """
    n_pos = 5800
    n_neg = 9200
    genes = [f"G{i}" for i in range(n_pos + n_neg)]
    # Sorted ascending by padj (all positives come first, reproducing gate1_pipeline.py output)
    padj = np.concatenate([np.linspace(1e-30, 0.01, n_pos), np.linspace(0.10, 0.99, n_neg)])
    lfc = np.concatenate([np.full(n_pos, 1.5), np.full(n_neg, 0.05)])
    stat = np.concatenate([np.full(n_pos, 5.0), np.full(n_neg, 0.1)])
    deg_sorted = pd.DataFrame(
        {"log2FoldChange": lfc, "stat": stat, "padj": padj},
        index=pd.Index(genes, name="gene"),
    )
    deg_reversed = deg_sorted.iloc[::-1].copy()
    rng = np.random.default_rng(123)
    deg_shuffled = deg_sorted.iloc[rng.permutation(len(deg_sorted))].copy()

    res_sorted = compute_de_recovery_metrics([], [], deg_sorted)
    res_reversed = compute_de_recovery_metrics([], [], deg_reversed)
    res_shuffled = compute_de_recovery_metrics([], [], deg_shuffled)

    expected_base = n_pos / (n_pos + n_neg)
    assert abs(res_sorted["de_auprc"] - expected_base) < 0.005
    assert res_sorted["de_auprc"] == pytest.approx(res_reversed["de_auprc"], abs=1e-12)
    assert res_sorted["de_auprc"] == pytest.approx(res_shuffled["de_auprc"], abs=1e-12)
    assert res_sorted["de_auroc_full_genome_deprecated"] == pytest.approx(0.5, abs=1e-12)


def test_de_auprc_analytical_matches_monte_carlo_tie_average() -> None:
    """Verify exact analytical tie-averaged AUPRC matches Monte Carlo random tie-breaking."""
    from src.evaluation.eval_gate1 import _binary_auroc_auprc

    rng = np.random.default_rng(7)
    # Mix of unique positive scores and several large tie groups (including 0.0)
    y_true = np.array([1] * 25 + [0] * 75, dtype=int)
    y_score = np.concatenate(
        [
            np.linspace(1.0, 0.5, 10),
            np.full(10, 0.4),
            np.full(5, 0.2),
            np.full(10, 0.4),
            np.full(65, 0.0),
        ]
    )
    _, analytical_ap = _binary_auroc_auprc(y_true, y_score)

    # Monte Carlo average over 1,500 random intra-tie permutations
    mc_aps = []
    for _ in range(1500):
        jitter = rng.uniform(0.0, 1e-9, size=len(y_score))
        order = np.argsort(-(y_score + jitter))
        y_ord = y_true[order]
        tp = np.cumsum(y_ord == 1)
        prec = tp / np.arange(1, len(y_ord) + 1)
        mc_aps.append(float(np.sum(prec[y_ord == 1]) / np.sum(y_true == 1)))

    assert analytical_ap == pytest.approx(float(np.mean(mc_aps)), abs=0.004)


def test_de_recovery_sparse_15k_enrichment_and_expressed_vocab_auroc() -> None:
    """Regression test for Critic Bug 2b: sparse K=160 prediction on N=15,000 genome.

    Full-genome zero-padded AUROC is algebraically compressed near ~0.51 even for an oracle
    sparse predictor, whereas Precision@50, Recall@50, Fisher OR@50, and expressed-vocabulary
    AUROC cleanly separate strong recovery from random guessing.
    """
    n_pos = 5800
    n_neg = 9200
    pos_genes = [f"POS{i}" for i in range(n_pos)]
    neg_genes = [f"NEG{i}" for i in range(n_neg)]
    deg_df = pd.DataFrame(
        {
            "log2FoldChange": [1.8] * n_pos + [0.05] * n_neg,
            "stat": [6.0] * n_pos + [0.1] * n_neg,
            "padj": [1e-5] * n_pos + [0.8] * n_neg,
        },
        index=pd.Index(pos_genes + neg_genes, name="gene"),
    )
    # Expressed prompt candidate vocabulary (~1,000 genes: 400 DEGs + 600 non-DEGs)
    candidate_vocab = pos_genes[:400] + neg_genes[:600]

    # Strong sparse predictor (160 active genes: top 80 UP + top 80 DN, 90% true DEGs ranked first)
    strong_up = pos_genes[:72] + neg_genes[:8]
    strong_dn = pos_genes[72:144] + neg_genes[8:16]
    # Weak sparse predictor (160 active genes: mostly non-DEGs)
    weak_up = neg_genes[100:170] + pos_genes[200:210]
    weak_dn = neg_genes[170:240] + pos_genes[210:220]

    strong = compute_de_recovery_metrics(strong_up, strong_dn, deg_df, candidate_genes=candidate_vocab)
    weak = compute_de_recovery_metrics(weak_up, weak_dn, deg_df, candidate_genes=candidate_vocab)

    # Full-genome diluted AUROC is capped near 0.51 even for strong sparse predictor
    assert strong["de_auroc_full_genome_deprecated"] < 0.52
    # New replacement metrics cleanly capture strong vs weak recovery
    assert strong["de_precision_at_50"] == pytest.approx(1.0)
    assert strong["de_recall_at_50"] == pytest.approx(50.0 / n_pos)
    assert strong["de_enrichment_or_at_50"] > 20.0
    assert strong["de_fisher_p_at_50"] < 1e-15
    assert strong["de_precision_active"] == pytest.approx(144.0 / 160.0)
    assert strong["de_auroc_active"] > 0.90
    assert strong["de_auroc_expressed_vocab"] > 0.65

    assert weak["de_precision_at_50"] < 0.10
    assert weak["de_enrichment_or_at_50"] < 0.5
    assert weak["de_auroc_expressed_vocab"] < 0.50


def test_pathway_nes_concordance_captures_biological_direction() -> None:
    # Put HDAC + Barrier genes UP, NFKB + Proliferation genes DOWN
    up_genes = list(GUT_PATHWAY_MODULES["HDAC_CELL_CYCLE_ARREST"]) + list(
        GUT_PATHWAY_MODULES["BUTYRATE_BARRIER_DIFFERENTIATION"]
    )
    down_genes = list(GUT_PATHWAY_MODULES["NFKB_INFLAMMATION"]) + list(
        GUT_PATHWAY_MODULES["PROLIFERATION_MYC_E2F"]
    )
    # Deduplicate preserving order
    up_clean = list(dict.fromkeys(up_genes))
    down_clean = [g for g in dict.fromkeys(down_genes) if g not in set(up_clean)]
    neutral = [f"BG{i}" for i in range(80)]
    gt = _synthetic_deg_df(up_clean, down_clean, neutral)

    res = compute_pathway_nes_concordance(up_clean, down_clean, gt, min_genes=4)
    assert res["n_modules_tested"] >= 4
    assert res["pathway_nes_spearman"] > 0.8
    assert res["pathway_sign_acc"] >= 0.9


def test_repeat_stability_jaccard_kendall_w_and_consensus() -> None:
    runs = [
        (["G1", "G2", "G3", "G4"], ["D1", "D2", "D3"]),
        (["G1", "G2", "G3", "G5"], ["D1", "D2", "D4"]),
        (["G1", "G2", "G3", "G6"], ["D1", "D2", "D5"]),
        (["G1", "G2", "G4", "G7"], ["D1", "D2", "D3"]),
        (["G1", "G2", "G3", "G8"], ["D1", "D2", "D6"]),
    ]
    stab = compute_repeat_stability(runs, min_recall=0.60)
    assert 0.3 < stab["mean_pairwise_jaccard"] < 1.0
    assert 0.5 < stab["kendall_w"] <= 1.0
    # G1, G2 (5/5), G3 (4/5) pass >=60% (3/5); G4 (2/5) does not
    assert stab["consensus_up"] == ["G1", "G2", "G3"]
    assert stab["consensus_down"] == ["D1", "D2"]


def test_paired_permutation_test_detects_clear_margin() -> None:
    target = np.array([0.65, 0.70, 0.62, 0.68, 0.72, 0.66, 0.69, 0.71])
    baseline = np.array([0.48, 0.51, 0.49, 0.50, 0.52, 0.47, 0.50, 0.49])
    res = paired_permutation_test(target, baseline, n_perm=5000, seed=42)
    assert res["n_pairs"] == 8
    assert res["mean_diff"] > 0.15
    assert res["p_value_greater"] < 0.01

    tie = paired_permutation_test(baseline, baseline, n_perm=1000, seed=42)
    assert tie["mean_diff"] == pytest.approx(0.0)
    assert tie["p_value_greater"] >= 0.5


def test_systema_off_diagonal_specificity_and_mrr() -> None:
    # 3 distinct compounds with orthogonal gene sets
    g_a = [f"A{i}" for i in range(15)]
    g_b = [f"B{i}" for i in range(15)]
    g_c = [f"C{i}" for i in range(15)]
    bg = [f"BG{i}" for i in range(30)]

    gt_map = {
        "comp_a": _synthetic_deg_df(g_a, g_b, g_c + bg),
        "comp_b": _synthetic_deg_df(g_b, g_c, g_a + bg),
        "comp_c": _synthetic_deg_df(g_c, g_a, g_b + bg),
    }
    pred_map = {
        "comp_a": (g_a, g_b),
        "comp_b": (g_b, g_c),
        "comp_c": (g_c, g_a),
    }
    sys_res = compute_systema_specificity(pred_map, gt_map, metric="weighted_spearman", n_perm=500, seed=42)
    assert sys_res["n_compounds"] == 3
    assert sys_res["mrr"] == pytest.approx(1.0)
    assert sys_res["top1_acc"] == pytest.approx(1.0)
    assert sys_res["diag_mean"] > sys_res["off_diag_mean"] + 0.5
    assert sys_res["specificity_margin"] > 0.5


def test_active_token_gating_exposes_mean_delta_inflation() -> None:
    # Construct GT strongly correlated with static mean_delta_global on 100 background genes,
    # while Stage-1 predicted active tokens are strictly inverted relative to GT.
    active_up = [f"ACTU{i}" for i in range(10)]
    active_dn = [f"ACTD{i}" for i in range(10)]
    bg_up = [f"BGU{i}" for i in range(40)]
    bg_dn = [f"BGD{i}" for i in range(40)]

    # GT has active_dn UP and active_up DOWN, plus bg_up UP and bg_dn DOWN
    gt = _synthetic_deg_df(bg_up + active_dn, bg_dn + active_up, [])
    mean_delta = {g: 1.5 for g in bg_up + active_dn}
    mean_delta.update({g: -1.5 for g in bg_dn + active_up})

    diag = compute_active_token_gating_diagnostics(active_up, active_dn, gt, mean_delta)
    # Unfiltered mean_delta looks falsely strong (>0.8), while Stage-1 active-token correlation is negative (< -0.5)
    assert diag["unfiltered_mean_delta_spearman"] > 0.8
    assert diag["stage1_active_spearman"] < -0.5
    assert diag["inflation_gap_mean_delta_minus_stage1"] > 1.0


def test_leakage_tier_stratification_and_inflammation_shift() -> None:
    df = pd.DataFrame(
        [
            {"contrast_id": "c1", "leakage_tier": "tier1_exact_in_dist", "sign_acc_top50": 0.80, "weighted_spearman": 0.60},
            {"contrast_id": "c2", "leakage_tier": "tier3_strict_zero_shot", "sign_acc_top50": 0.65, "weighted_spearman": 0.35},
            {"contrast_id": "c3", "leakage_tier": "tier3_strict_zero_shot", "sign_acc_top50": 0.70, "weighted_spearman": 0.40},
            {"contrast_id": "c4", "leakage_tier": "tier1_tier2_combinatorial", "sign_acc_top50": 0.55, "weighted_spearman": 0.20},
        ]
    )
    strat = stratify_by_leakage_tier(df)
    tiers = set(strat["tier_group"])
    assert {"tier1_exact_in_dist", "tier2_stereoisomer_neighbor", "tier3_strict_zero_shot", "combinatorial"}.issubset(tiers)
    t3 = strat.loc[strat["tier_group"] == "tier3_strict_zero_shot"].iloc[0]
    assert t3["n_contrasts"] == 2
    assert t3["sign_acc_top50_mean"] == pytest.approx(0.675)

    # Inflammation shift test
    gt_wt = _synthetic_deg_df(["AHR", "CYP1A1", "OCLN", "TJP1", "MUC2"], ["TNF", "IL1B", "NFKBIA", "CXCL8", "CCL2"], [])
    gt_inf = _synthetic_deg_df(["AHR", "OCLN"], ["TNF", "IL1B", "CYP1A1", "TJP1", "MUC2", "NFKBIA", "CXCL8", "CCL2"], [])
    shift = compute_inflammation_context_shift(
        uninflamed_pred=(["AHR", "CYP1A1", "OCLN", "TJP1", "MUC2"], ["TNF", "IL1B", "NFKBIA", "CXCL8", "CCL2"]),
        inflamed_pred=(["AHR", "OCLN"], ["TNF", "IL1B", "CYP1A1", "TJP1", "MUC2", "NFKBIA", "CXCL8", "CCL2"]),
        uninflamed_gt=gt_wt,
        inflamed_gt=gt_inf,
    )
    assert shift["delta_delta_spearman"] > 0.7
    assert shift["n_shared_genes"] >= 8


def test_end_to_end_evaluate_gate1_directory_on_synthetic_fixture(tmp_path: Path) -> None:
    proc_dir = tmp_path / "gate1_processed"
    ref_dir = tmp_path / "reference"
    deg_dir = proc_dir / "ground_truth_degs"
    base_dir = proc_dir / "baselines"
    inf_dir = proc_dir / "inference_outputs"
    for d in (deg_dir, base_dir, inf_dir, ref_dir):
        d.mkdir(parents=True, exist_ok=True)

    up_b = [f"BUTU{i}" for i in range(15)] + ["CDKN1A", "MUC2", "OCLN", "SLC26A3"]
    dn_b = [f"BUTD{i}" for i in range(15)] + ["MYC", "CCND1", "TNF", "NFKBIA"]
    up_p = [f"PRPU{i}" for i in range(15)] + ["KRT20", "FABP1", "CA1", "TJP1"]
    dn_p = [f"PRPD{i}" for i in range(15)] + ["MKI67", "CDK4", "IL1B", "CXCL8"]
    bg = [f"BG{i}" for i in range(40)]

    gt_b = _synthetic_deg_df(up_b, dn_b, up_p + dn_p + bg)
    gt_p = _synthetic_deg_df(up_p, dn_p, up_b + dn_b + bg)
    gt_b.to_parquet(deg_dir / "GSE200309__butyrate_1mM__split_0.parquet")
    gt_p.to_parquet(deg_dir / "GSE200309__propionate_1mM__split_0.parquet")

    base_payload = {
        "contrast_id": "GSE200309__butyrate_1mM",
        "split_id": "split_0",
        "c_in": ["19"],
        "c_eval": ["20", "21"],
        "n_genes_mapped": len(gt_b),
        "source_genes": bg + up_b[:5],
        "mode_b_genes": {"tahoe": bg + up_b[:5]},
        "baselines": {
            "baseline_mean_rank": bg + up_b[:5],
            "baseline_var_rank": bg + dn_b[:5],
        },
    }
    (base_dir / "GSE200309__butyrate_1mM__split_0.json").write_text(json.dumps(base_payload), encoding="utf-8")
    base_p = dict(base_payload, contrast_id="GSE200309__propionate_1mM")
    (base_dir / "GSE200309__propionate_1mM__split_0.json").write_text(json.dumps(base_p), encoding="utf-8")

    # Reference mean_delta_global files
    md = {g: 0.01 for g in bg}
    for ref_name in ("tahoe", "l1000", "sciplex"):
        (ref_dir / f"{ref_name}_mean_delta_global.json").write_text(json.dumps(md), encoding="utf-8")

    manifest_summary = {
        "n_contrasts": 2,
        "n_contrast_splits": 2,
        "total_prompts": 25,
        "contrasts": [
            {
                "cohort": "GSE200309",
                "contrast_id": "GSE200309__butyrate_1mM",
                "compound_id": "butyrate",
                "leakage_tier": "tier3_strict_zero_shot",
                "benchmark_role": "primary_human_ipsc_epithelium",
                "deg_method": "pydeseq2",
                "n_splits": 1,
                "splits": [{"split_id": "split_0", "n_c_in": 1, "n_c_eval": 2, "n_treated": 3, "n_deg_genes": len(gt_b), "n_sig_fdr05": 38}],
            },
            {
                "cohort": "GSE200309",
                "contrast_id": "GSE200309__propionate_1mM",
                "compound_id": "propionate",
                "leakage_tier": "tier3_strict_zero_shot",
                "benchmark_role": "primary_human_ipsc_epithelium",
                "deg_method": "pydeseq2",
                "n_splits": 1,
                "splits": [{"split_id": "split_0", "n_c_in": 1, "n_c_eval": 2, "n_treated": 3, "n_deg_genes": len(gt_p), "n_sig_fdr05": 38}],
            },
        ],
    }
    (proc_dir / "manifest_summary.json").write_text(json.dumps(manifest_summary), encoding="utf-8")

    # Create inference output JSONL with R=5 seeds for targets + shared controls
    out_records = []
    for seed in range(42, 47):
        for mode in ("mode_a_zero_shift", "mode_b_tahoe"):
            out_records.append(
                {
                    "cohort": "GSE200309",
                    "contrast_id": "GSE200309__butyrate_1mM",
                    "control_group_key": "GSE200309__control_water",
                    "split_id": "split_0",
                    "mode": mode,
                    "control_arm": "target",
                    "compound_id": "butyrate",
                    "leakage_tier": "tier3_strict_zero_shot",
                    "seed": seed,
                    "prompt_tokens": 300,
                    "generated_tokens": 50,
                    "latency_sec": 0.5,
                    "up_genes": up_b,
                    "down_genes": dn_b,
                    "n_up": len(up_b),
                    "n_down": len(dn_b),
                    "n_total_tokens": len(up_b) + len(dn_b),
                    "n_invalid_tokens": 0,
                    "n_out_of_vocab": 0,
                    "duplicate_count": 0,
                    "parse_success_rate": 1.0,
                    "parse_failed": False,
                }
            )
            out_records.append(
                {
                    "cohort": "GSE200309",
                    "contrast_id": "GSE200309__propionate_1mM",
                    "control_group_key": "GSE200309__control_water",
                    "split_id": "split_0",
                    "mode": mode,
                    "control_arm": "target",
                    "compound_id": "propionate",
                    "leakage_tier": "tier3_strict_zero_shot",
                    "seed": seed,
                    "prompt_tokens": 300,
                    "generated_tokens": 50,
                    "latency_sec": 0.5,
                    "up_genes": up_p,
                    "down_genes": dn_p,
                    "n_up": len(up_p),
                    "n_down": len(dn_p),
                    "n_total_tokens": len(up_p) + len(dn_p),
                    "n_invalid_tokens": 0,
                    "n_out_of_vocab": 0,
                    "duplicate_count": 0,
                    "parse_success_rate": 1.0,
                    "parse_failed": False,
                }
            )
            # Shared controls attached to first contrast in control_group_key
            out_records.append(
                {
                    "cohort": "GSE200309",
                    "contrast_id": "GSE200309__butyrate_1mM",
                    "control_group_key": "GSE200309__control_water",
                    "split_id": "split_0",
                    "mode": mode,
                    "control_arm": "random_smiles_control",
                    "compound_id": "random_smiles_control",
                    "leakage_tier": "control_decoy",
                    "seed": seed,
                    "prompt_tokens": 300,
                    "generated_tokens": 40,
                    "latency_sec": 0.5,
                    "up_genes": bg[:10],
                    "down_genes": bg[10:20],
                    "n_up": 10,
                    "n_down": 10,
                    "n_total_tokens": 20,
                    "n_invalid_tokens": 0,
                    "n_out_of_vocab": 0,
                    "duplicate_count": 0,
                    "parse_success_rate": 1.0,
                    "parse_failed": False,
                }
            )
            out_records.append(
                {
                    "cohort": "GSE200309",
                    "contrast_id": "GSE200309__butyrate_1mM",
                    "control_group_key": "GSE200309__control_water",
                    "split_id": "split_0",
                    "mode": mode,
                    "control_arm": "cell_context_null",
                    "compound_id": "butyrate__cell_context_null",
                    "leakage_tier": "control_context_null",
                    "seed": seed,
                    "prompt_tokens": 300,
                    "generated_tokens": 40,
                    "latency_sec": 0.5,
                    "up_genes": bg[20:30],
                    "down_genes": bg[30:40],
                    "n_up": 10,
                    "n_down": 10,
                    "n_total_tokens": 20,
                    "n_invalid_tokens": 0,
                    "n_out_of_vocab": 0,
                    "duplicate_count": 0,
                    "parse_success_rate": 1.0,
                    "parse_failed": False,
                }
            )
            out_records.append(
                {
                    "cohort": "GSE200309",
                    "contrast_id": "GSE200309__butyrate_1mM",
                    "control_group_key": "GSE200309__control_water",
                    "split_id": "split_0",
                    "mode": mode,
                    "control_arm": "vorinostat_positive_control",
                    "compound_id": "vorinostat",
                    "leakage_tier": "control_positive_in_dist",
                    "seed": seed,
                    "prompt_tokens": 300,
                    "generated_tokens": 40,
                    "latency_sec": 0.5,
                    "up_genes": up_b[:10],
                    "down_genes": dn_b[:10],
                    "n_up": 10,
                    "n_down": 10,
                    "n_total_tokens": 20,
                    "n_invalid_tokens": 0,
                    "n_out_of_vocab": 0,
                    "duplicate_count": 0,
                    "parse_success_rate": 1.0,
                    "parse_failed": False,
                }
            )

    inf_jsonl = inf_dir / "gate1_outputs.jsonl"
    inf_jsonl.write_text("\n".join(json.dumps(r) for r in out_records) + "\n", encoding="utf-8")

    md_out = tmp_path / "GATE1_METRICS_SUMMARY.md"
    result = evaluate_gate1_directory(
        processed_dir=proc_dir,
        ref_dir=ref_dir,
        inference_jsonl=inf_jsonl,
        markdown_report_path=md_out,
        n_perm=200,
    )

    assert result["n_records_loaded"] == len(out_records)
    assert (proc_dir / "eval_tables" / "per_split_metrics.csv").exists()
    assert (proc_dir / "eval_tables" / "per_contrast_metrics.csv").exists()
    assert (proc_dir / "eval_tables" / "tier_stratified_metrics.csv").exists()
    assert (proc_dir / "eval_tables" / "baseline_comparisons.csv").exists()
    assert (proc_dir / "eval_tables" / "systema_specificity.csv").exists()
    assert (proc_dir / "eval_tables" / "active_token_gating.csv").exists()
    assert (proc_dir / "eval_tables" / "gate1_eval_summary.json").exists()
    assert md_out.exists()
    md_text = md_out.read_text(encoding="utf-8")
    assert "Systema" in md_text
    assert "tier3_strict_zero_shot" in md_text
    # Ensure report stays strictly factual without premature Go/Pivot/Switch judgment
    assert "VERDICT: GO" not in md_text
    assert "VERDICT: PIVOT" not in md_text
    assert "VERDICT: SWITCH" not in md_text
