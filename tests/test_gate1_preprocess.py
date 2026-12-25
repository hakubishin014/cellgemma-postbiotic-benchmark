"""Unit tests for Phase 1 Task 1.1 Gate 1 preprocessing, Split-Control, DEGs, and manifest."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from src.preprocess.gate1_pipeline import (
    HgncReference,
    build_manifest_records,
    build_mode_b_top_genes,
    compute_source_and_baselines,
    generate_control_splits,
    map_and_filter_protein_coding,
    run_moderated_ttest_deg,
    run_pydeseq2_deg,
)


def _dummy_hgnc() -> HgncReference:
    return HgncReference(
        protein_coding_symbols={"TSPAN6", "DPM1", "SCYL3", "ACTB", "EPCAM"},
        ensembl_to_symbol={
            "ENSG00000000003": "TSPAN6",
            "ENSG00000000419": "DPM1",
            "ENSG00000160791": "SCYL3",
        },
        prev_symbol_to_symbol={"OLDACTB": "ACTB"},
        entrez_to_symbol={"60": "ACTB", "4072": "EPCAM"},
    )


def test_split_control_n6_balanced_disjoint() -> None:
    ctrls = [f"Control_{i}" for i in range(1, 7)]
    splits = generate_control_splits(ctrls, n_balanced_splits=2, seed=42)
    assert len(splits) == 2
    for sp in splits:
        assert len(sp.c_in) == 3
        assert len(sp.c_eval) == 3
        assert set(sp.c_in).isdisjoint(set(sp.c_eval))
        assert set(sp.c_in) | set(sp.c_eval) == set(ctrls)


def test_split_control_batch_stratified_n7_disjoint() -> None:
    ctrls = [
        "B1_c1", "B1_c2", "B1_c3", "B1_c4",
        "B2_c1", "B2_c2", "B2_c3",
    ]
    batches = {c: ("Batch1" if c.startswith("B1") else "Batch2") for c in ctrls}
    splits = generate_control_splits(ctrls, batches=batches, n_balanced_splits=2, seed=42)
    assert len(splits) == 2
    for sp in splits:
        assert set(sp.c_in).isdisjoint(set(sp.c_eval))
        assert set(sp.c_in) | set(sp.c_eval) == set(ctrls)
        in_batches = {batches[c] for c in sp.c_in}
        eval_batches = {batches[c] for c in sp.c_eval}
        assert in_batches == {"Batch1", "Batch2"}
        assert eval_batches == {"Batch1", "Batch2"}


def test_split_control_n3_circular_leave_one_out() -> None:
    ctrls = ["ctrl_1", "ctrl_2", "ctrl_3"]
    splits = generate_control_splits(ctrls)
    assert len(splits) == 3
    seen_in = set()
    for sp in splits:
        assert len(sp.c_in) == 1
        assert len(sp.c_eval) == 2
        assert set(sp.c_in).isdisjoint(set(sp.c_eval))
        assert set(sp.c_in) | set(sp.c_eval) == set(ctrls)
        seen_in.update(sp.c_in)
    assert seen_in == set(ctrls)


def test_split_control_n2_ineligible() -> None:
    assert generate_control_splits(["c1", "c2"]) == []
    assert generate_control_splits(["c1"]) == []


def test_map_and_filter_protein_coding_ensembl_and_symbol_aggregation() -> None:
    hgnc = _dummy_hgnc()
    df_ens = pd.DataFrame(
        {"s1": [10.0, 5.0, 20.0, 100.0], "s2": [12.0, 7.0, 25.0, 200.0]},
        index=[
            "ENSG00000000003.15",  # TSPAN6
            "ENSG00000000003.12",  # duplicate TSPAN6 -> should sum
            "ENSG00000000419",     # DPM1
            "ENSG99999999999",     # non-coding / unmapped -> drop
        ],
    )
    mapped = map_and_filter_protein_coding(df_ens, id_type="ensembl", hgnc=hgnc, agg="sum")
    assert set(mapped.index) == {"TSPAN6", "DPM1"}
    assert mapped.loc["TSPAN6", "s1"] == 15.0
    assert mapped.loc["TSPAN6", "s2"] == 19.0
    assert mapped.loc["DPM1", "s1"] == 20.0

    df_sym = pd.DataFrame(
        {"s1": [30.0, 40.0, 50.0, 60.0]},
        index=["OLDACTB", "ACTB", "TRNP", "MALAT1"],
    )
    mapped_sym = map_and_filter_protein_coding(df_sym, id_type="symbol", hgnc=hgnc, agg="sum")
    assert list(mapped_sym.index) == ["ACTB"]
    assert mapped_sym.loc["ACTB", "s1"] == 70.0


def test_run_pydeseq2_deg_recovers_spiked_genes() -> None:
    rng = np.random.default_rng(7)
    n_genes = 60
    genes = [f"G{i:03d}" for i in range(n_genes)]
    cols = ["c1", "c2", "c3", "t1", "t2", "t3"]

    base = rng.integers(80, 300, size=(n_genes, 6)).astype(float)
    # Spike G000 strongly up and G001 strongly down in treated
    base[0, 3:] = base[0, :3] * 8.0 + 0.4  # fractional TxImport-like float
    base[1, 3:] = np.maximum(5.0, base[1, :3] / 8.0)

    counts_df = pd.DataFrame(base, index=genes, columns=cols)
    deg = run_pydeseq2_deg(counts_df, control_cols=["c1", "c2", "c3"], treated_cols=["t1", "t2", "t3"])

    assert {"baseMean", "log2FoldChange", "pvalue", "padj"}.issubset(deg.columns)
    assert deg.loc["G000", "log2FoldChange"] > 2.0
    assert deg.loc["G000", "padj"] < 0.05
    assert deg.loc["G001", "log2FoldChange"] < -2.0
    assert deg.loc["G001", "padj"] < 0.05


def test_run_moderated_ttest_deg_recovers_spiked_rpkm() -> None:
    rng = np.random.default_rng(11)
    n_genes = 80
    genes = [f"G{i:03d}" for i in range(n_genes)]
    cols = ["c1", "c2", "c3", "t1", "t2", "t3"]

    rpkm = rng.uniform(8.0, 12.0, size=(n_genes, 6))
    rpkm[0, :3] = [4.0, 4.5, 4.2]
    rpkm[0, 3:] = [64.0, 68.0, 62.0]
    rpkm[1, :3] = [64.0, 66.0, 62.0]
    rpkm[1, 3:] = [4.0, 4.3, 4.1]

    expr_df = pd.DataFrame(rpkm, index=genes, columns=cols)
    deg = run_moderated_ttest_deg(expr_df, control_cols=["c1", "c2", "c3"], treated_cols=["t1", "t2", "t3"])

    assert deg.loc["G000", "log2FoldChange"] > 3.0
    assert deg.loc["G000", "padj"] < 0.01
    assert deg.loc["G001", "log2FoldChange"] < -3.0
    assert deg.loc["G001", "padj"] < 0.01


def test_source_baselines_mode_b_and_manifest_records() -> None:
    c_in_df = pd.DataFrame(
        {
            "c1": [1000.0, 500.0, 100.0, 0.0],
            "c2": [1100.0, 400.0, 200.0, 0.0],
        },
        index=["EPCAM", "ACTB", "KRT8", "ZERO"],
    )
    ctrl_log1p, source_genes, baselines = compute_source_and_baselines(c_in_df, is_log_or_rpkm=False, top_k=1000)
    assert source_genes == ["EPCAM", "ACTB", "KRT8"]
    assert "ZERO" not in source_genes
    assert baselines["baseline_mean_rank"] == ["EPCAM", "ACTB", "KRT8"]
    assert len(baselines["baseline_var_rank"]) == 3

    mode_b = build_mode_b_top_genes(ctrl_log1p, {"KRT8": 5.0, "EPCAM": -1.0}, top_k=1000)
    assert mode_b[0] == "KRT8"

    records = build_manifest_records(
        cohort="GSE200309",
        contrast_id="GSE200309__butyrate_10mM",
        control_group_key="GSE200309__control_water",
        split_id="split_0",
        compound_id="butyrate",
        compound_name="Butyric acid",
        smiles="CCCC(=O)O",
        concentration="10000 uM",
        leakage_tier="tier3_strict_zero_shot",
        perturbation_description="Drug name: Butyric acid\nDrug SMILES: CCCC(=O)O\nConcentration: 10000 uM",
        source_genes=source_genes,
        mode_b_genes={"tahoe": mode_b},
        seeds=[42, 43, 44, 45, 46],
        include_shared_controls=True,
        random_smiles_entry={"name": "Decoy", "smiles": "CC(C)CC(C)C(=O)N(C)C"},
        vorinostat_entry={"name": "Vorinostat (SAHA)", "smiles": "O=C(CCCCCCC(=O)Nc1ccccc1)NO", "concentration": "5 uM"},
    )
    # Target (2 modes: mode_a, mode_b_tahoe) * 5 + Random SMILES (2*5) + CellContextNull (2*5) + Vorinostat (2*5) = 40
    assert len(records) == 40
    null_recs = [r for r in records if r["control_arm"] == "cell_context_null"]
    assert len(null_recs) == 10
    assert set(null_recs[0]["source_genes"]) == set(source_genes)
    assert all(r["leakage_tier"] == "tier3_strict_zero_shot" for r in records if r["control_arm"] == "target")
