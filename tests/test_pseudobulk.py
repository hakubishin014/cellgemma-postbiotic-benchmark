"""Unit tests for CellGemma pseudobulk preprocessing pipeline."""

import numpy as np
import pandas as pd
import pytest

from src.preprocess.pseudobulk import (
    aggregate_pseudobulk,
    build_pseudobulk_top_genes,
    filter_protein_coding_hgnc,
    normalize_and_rank_top_genes,
)


def test_filter_protein_coding_hgnc() -> None:
    counts = pd.DataFrame(
        {
            "TP53": [10, 5],
            "gapdh": [20, 30],      # lowercase -> drop
            "MALAT1": [50, 60],     # lncRNA not in protein-coding set -> drop
            "ACTB": [15, 25],
            "MT-CO1": [100, 200],   # not in supplied set -> drop
            "123BAD": [1, 2],       # not valid uppercase HGNC symbol -> drop
        },
        index=["cell_1", "cell_2"],
    )
    coding_set = {"TP53", "ACTB", "GAPDH"}
    filtered = filter_protein_coding_hgnc(counts, coding_set)

    assert list(filtered.columns) == ["TP53", "ACTB"]
    assert filtered.loc["cell_1", "TP53"] == 10
    assert filtered.loc["cell_2", "ACTB"] == 25


def test_aggregate_pseudobulk_min_cells_boundary() -> None:
    # Group A: 30 cells (must be retained)
    # Group B: 29 cells (must be dropped)
    n_a = 30
    n_b = 29
    total_cells = n_a + n_b
    cell_ids = [f"c_{i}" for i in range(total_cells)]

    counts = pd.DataFrame(
        {
            "GENE1": [2] * n_a + [10] * n_b,
            "GENE2": [3] * n_a + [20] * n_b,
        },
        index=cell_ids,
    )
    metadata = pd.DataFrame(
        {
            "donor_id": ["D1"] * n_a + ["D2"] * n_b,
            "state": ["UC_inflamed"] * total_cells,
            "cell_type": ["Absorptive"] * total_cells,
        },
        index=cell_ids,
    )

    pb_counts, pb_meta = aggregate_pseudobulk(counts, metadata, min_cells=30)

    assert len(pb_counts) == 1
    assert len(pb_meta) == 1
    assert pb_meta.iloc[0]["donor_id"] == "D1"
    assert pb_meta.iloc[0]["n_cells"] == 30
    assert pb_counts.iloc[0]["GENE1"] == 60
    assert pb_counts.iloc[0]["GENE2"] == 90


def test_normalize_and_rank_top_genes_exact_math_and_top_1000() -> None:
    # Create 1,200 genes with strictly decreasing counts so rank order is unique
    n_genes = 1200
    genes = [f"GENE{i:04d}" for i in range(n_genes)]
    # Reverse counts: GENE0000 has 1200, GENE0001 has 1199, ..., GENE1199 has 1
    row_counts = np.arange(n_genes, 0, -1, dtype=float)
    pb_counts = pd.DataFrame([row_counts], index=["pb_0"], columns=genes)

    norm_df, top_genes = normalize_and_rank_top_genes(
        pb_counts, target_sum=10000.0, top_k=1000
    )

    # Check log1p(count / total * 1e4)
    total = float(row_counts.sum())
    expected_g0 = np.log1p(row_counts[0] / total * 10000.0)
    assert np.isclose(norm_df.loc["pb_0", "GENE0000"], expected_g0, rtol=1e-6)

    ranked = top_genes["pb_0"]
    assert len(ranked) == 1000
    assert ranked[0] == "GENE0000"
    assert ranked[999] == "GENE0999"
    assert "GENE1000" not in ranked


def test_normalize_excludes_zero_expression_genes_from_top_list() -> None:
    pb_counts = pd.DataFrame(
        [[100.0, 50.0, 0.0]],
        index=["pb_0"],
        columns=["GENE_HIGH", "GENE_LOW", "GENE_ZERO"],
    )
    _, top_genes = normalize_and_rank_top_genes(pb_counts, target_sum=10000.0, top_k=1000)
    assert top_genes["pb_0"] == ["GENE_HIGH", "GENE_LOW"]


def test_end_to_end_build_pseudobulk_top_genes() -> None:
    # 35 cells for D1 (kept), 10 cells for D2 (dropped)
    genes = [f"G{i:04d}" for i in range(1050)] + ["malat1_lower", "NONCODING"]
    coding_set = {f"G{i:04d}" for i in range(1050)}

    rng = np.random.default_rng(42)
    counts_arr = rng.integers(1, 20, size=(45, len(genes)))
    # Force G0000 highest and G0001 second highest in D1
    counts_arr[:35, 0] = 500
    counts_arr[:35, 1] = 300

    cell_ids = [f"cell_{i}" for i in range(45)]
    counts = pd.DataFrame(counts_arr, index=cell_ids, columns=genes)
    metadata = pd.DataFrame(
        {
            "donor_id": ["D1"] * 35 + ["D2"] * 10,
            "state": ["HC"] * 45,
            "cell_type": ["Goblet"] * 45,
        },
        index=cell_ids,
    )

    pb_norm, pb_meta, top_genes = build_pseudobulk_top_genes(
        counts=counts,
        metadata=metadata,
        protein_coding_genes=coding_set,
        min_cells=30,
        target_sum=10000.0,
        top_k=1000,
    )

    assert len(pb_norm) == 1
    assert len(pb_meta) == 1
    assert "malat1_lower" not in pb_norm.columns
    assert "NONCODING" not in pb_norm.columns
    assert pb_norm.shape[1] == 1050

    key = list(top_genes.keys())[0]
    assert len(top_genes[key]) == 1000
    assert top_genes[key][0] == "G0000"
    assert top_genes[key][1] == "G0001"
