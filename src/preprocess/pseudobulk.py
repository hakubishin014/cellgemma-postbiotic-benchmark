"""CellGemma-compliant pseudobulk aggregation and gene ranking utilities."""

from __future__ import annotations

import re
from typing import Iterable

import numpy as np
import pandas as pd


_HGNC_UPPER_RE = re.compile(r"^[A-Z][A-Z0-9-]*$")


def filter_protein_coding_hgnc(
    counts: pd.DataFrame,
    protein_coding_genes: set[str] | Iterable[str],
) -> pd.DataFrame:
    """Keep only uppercase HGNC symbols present in protein_coding_genes."""
    allowed = {g for g in protein_coding_genes if isinstance(g, str) and _HGNC_UPPER_RE.match(g)}
    keep_cols = [
        col for col in counts.columns if isinstance(col, str) and _HGNC_UPPER_RE.match(col) and col in allowed
    ]
    return counts.loc[:, keep_cols].copy()


def aggregate_pseudobulk(
    counts: pd.DataFrame,
    metadata: pd.DataFrame,
    group_cols: tuple[str, ...] = ("donor_id", "state", "cell_type"),
    min_cells: int = 30,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Sum raw UMI counts per donor/state/cell_type group and drop groups with < min_cells."""
    if min_cells < 1:
        raise ValueError("min_cells must be >= 1.")
    if not counts.index.equals(metadata.index):
        metadata = metadata.loc[counts.index]

    missing_cols = [col for col in group_cols if col not in metadata.columns]
    if missing_cols:
        raise ValueError(f"Missing required metadata columns: {missing_cols}")

    grouped = metadata.groupby(list(group_cols), sort=True, observed=True)
    counts_rows: list[pd.Series] = []
    meta_rows: list[dict[str, object]] = []
    row_keys: list[str] = []

    for key_vals, idx in grouped.groups.items():
        n_cells = len(idx)
        if n_cells < min_cells:
            continue
        key_tuple = key_vals if isinstance(key_vals, tuple) else (key_vals,)
        sample_id = "__".join(str(v) for v in key_tuple)
        row_keys.append(sample_id)
        counts_rows.append(counts.loc[idx].sum(axis=0))
        row_meta = {col: val for col, val in zip(group_cols, key_tuple)}
        row_meta["n_cells"] = int(n_cells)
        row_meta["sample_id"] = sample_id
        meta_rows.append(row_meta)

    if not counts_rows:
        empty_counts = pd.DataFrame(columns=counts.columns, dtype=float)
        empty_meta = pd.DataFrame(columns=[*group_cols, "n_cells", "sample_id"])
        return empty_counts, empty_meta

    pb_counts = pd.DataFrame(counts_rows, index=row_keys)
    pb_meta = pd.DataFrame(meta_rows, index=row_keys)
    return pb_counts, pb_meta


def normalize_and_rank_top_genes(
    pb_counts: pd.DataFrame,
    target_sum: float = 10000.0,
    top_k: int = 1000,
) -> tuple[pd.DataFrame, dict[object, list[str]]]:
    """Library-size normalize each pseudobulk row, apply log1p, and extract top-K descending genes."""
    if target_sum <= 0:
        raise ValueError("target_sum must be positive.")
    if top_k < 1:
        raise ValueError("top_k must be >= 1.")

    counts_float = pb_counts.astype(float)
    row_totals = counts_float.sum(axis=1)
    safe_totals = row_totals.replace(0.0, 1.0)
    scaled = counts_float.div(safe_totals, axis=0) * float(target_sum)
    norm_df = np.log1p(scaled)

    top_genes: dict[object, list[str]] = {}
    gene_names = np.asarray(norm_df.columns, dtype=object)

    for sample_id, row in norm_df.iterrows():
        values = row.to_numpy(dtype=float)
        nonzero_mask = values > 0.0
        if not np.any(nonzero_mask):
            top_genes[sample_id] = []
            continue
        nz_vals = values[nonzero_mask]
        nz_genes = gene_names[nonzero_mask]
        # Sort descending by normalized expression, then ascending alphabetically for determinism
        order = sorted(
            range(len(nz_genes)),
            key=lambda i: (-nz_vals[i], str(nz_genes[i])),
        )
        top_genes[sample_id] = [str(nz_genes[i]) for i in order[:top_k]]

    return norm_df, top_genes


def build_pseudobulk_top_genes(
    counts: pd.DataFrame,
    metadata: pd.DataFrame,
    protein_coding_genes: set[str] | Iterable[str],
    group_cols: tuple[str, ...] = ("donor_id", "state", "cell_type"),
    min_cells: int = 30,
    target_sum: float = 10000.0,
    top_k: int = 1000,
) -> tuple[pd.DataFrame, pd.DataFrame, dict[object, list[str]]]:
    """Full CellGemma pseudobulk pipeline: HGNC coding filter -> >=30 cell sum -> log1p -> top-K."""
    filtered = filter_protein_coding_hgnc(counts, protein_coding_genes)
    pb_counts, pb_meta = aggregate_pseudobulk(
        filtered, metadata, group_cols=group_cols, min_cells=min_cells
    )
    pb_norm, top_genes = normalize_and_rank_top_genes(
        pb_counts, target_sum=target_sum, top_k=top_k
    )
    return pb_norm, pb_meta, top_genes
