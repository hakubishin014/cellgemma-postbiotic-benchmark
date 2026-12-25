"""Unit tests for GSE123553 primary human colon organoid butyrate time-course audit."""

from __future__ import annotations

import gzip
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from src.evaluation.gse123553_organoid_audit import (
    ORGANOID_SENTINEL_GENES,
    compute_cross_benchmark_concordance,
    compute_donor_paired_ebayes_deg,
    map_gpl20650_to_hgnc,
    parse_gse123553_metadata,
    parse_series_matrix_expression,
    run_gse123553_audit,
)


def _write_synthetic_gse123553_fixture(tmp_path: Path) -> tuple[Path, Path, Path, Path, Path]:
    """Create a miniature 4-donor GSE123553 fixture + GPL + HGNC + RNA-seq GT DEG."""
    genes = [
        ("1", "SLC16A1", True),
        ("2", "ABCG2", True),
        ("3", "ACADS", True),
        ("4", "FFAR2", True),
        ("5", "H1-0", True),
        ("6", "CDKN1A", True),
        ("7", "MYC", True),
        ("8", "CCND1", True),
        ("9", "MKI67", True),
        ("10", "MUC2", True),
        ("11", "SLC26A3", True),
        ("12", "DHRS2", True),
        ("13", "LINC001", False),  # non-coding, must be excluded
    ] + [(str(100 + i), f"BG{i}", True) for i in range(40)]

    # HGNC table
    hgnc_rows = [
        {
            "symbol": sym,
            "entrez_id": eid,
            "locus_group": "protein-coding gene" if is_pc else "non-coding RNA",
            "status": "Approved",
        }
        for eid, sym, is_pc in genes
    ]
    hgnc_path = tmp_path / "hgnc_complete_set.txt"
    pd.DataFrame(hgnc_rows).to_csv(hgnc_path, sep="\t", index=False)

    # GPL20650 soft.gz table (includes duplicate probe for CDKN1A to test max-mean collapse)
    gpl_lines = [
        "^PLATFORM = GPL20650",
        "!platform_table_begin",
        "ID\tENTREZ_GENE_ID\tDescription",
    ]
    for eid, sym, _ in genes:
        gpl_lines.append(f"{eid}_at\t{eid}\t{sym} description")
    gpl_lines.append("6_dup_at\t6\tCDKN1A low-expression duplicate")
    gpl_lines.append("!platform_table_end")
    gpl_path = tmp_path / "GPL20650_family.soft.gz"
    with gzip.open(gpl_path, "wt", encoding="utf-8") as fh:
        fh.write("\n".join(gpl_lines) + "\n")

    # Metadata & expression for 4 donors x 2 states x 2 timepoints (6h, 24h) x 2 doses (c-, 5mM)
    donors = ["237", "241", "243", "245"]
    states = [
        ("EpOCs", "Epithelial organoid cultures (EpOCs)"),
        ("d-EpOCs", "d-EpOCs"),
    ]
    times = ["6h", "24h"]
    concs = ["c-", "5mM"]

    rng = np.random.default_rng(42)
    meta_rows = []
    probe_ids = [f"{eid}_at" for eid, _, _ in genes] + ["6_dup_at"]
    expr_cols: dict[str, np.ndarray] = {}

    up_set = {"2_at", "3_at", "5_at", "6_at", "10_at", "11_at", "12_at"}
    dn_set = {"1_at", "7_at", "8_at", "9_at"}

    gsm_counter = 1
    for donor_idx, donor in enumerate(donors):
        # Strong donor-specific baseline offset to verify pairing removes donor batch effects
        donor_shift = donor_idx * 2.5
        for short_st, raw_st in states:
            for tp in times:
                for conc in concs:
                    gsm = f"GSM{gsm_counter:06d}"
                    gsm_counter += 1
                    meta_rows.append(
                        {
                            "series_accession": "GSE123553",
                            "gsm_id": gsm,
                            "title": f"{donor}_{short_st}_{tp}_{conc}",
                            "source_name": f"{short_st} {tp} {conc}",
                            "characteristics": (
                                f"patient id: {donor} | differentiated_organoid: {raw_st} | "
                                f"stimulus_time: {tp} | stimulus_conc: {conc}"
                            ),
                        }
                    )
                    vals = []
                    for pid in probe_ids:
                        base = 6.0 + donor_shift + float(rng.normal(0.0, 0.12))
                        if pid == "6_dup_at":
                            base -= 4.0  # lower expression duplicate probe
                        if conc == "5mM":
                            effect = 2.0 if tp == "24h" else 1.2
                            if pid in up_set:
                                base += effect
                            elif pid in dn_set:
                                base -= effect
                        vals.append(base)
                    expr_cols[gsm] = np.array(vals, dtype=float)

    meta_path = tmp_path / "GSE123553_sample_metadata.tsv"
    pd.DataFrame(meta_rows).to_csv(meta_path, sep="\t", index=False)

    # Series Matrix file
    sm_lines = [
        '!Series_title\t"Synthetic GSE123553"',
        '!Series_platform_id\t"GPL20650"',
        "!series_matrix_table_begin",
        '"ID_REF"\t' + "\t".join(f'"{g}"' for g in expr_cols),
    ]
    for idx, pid in enumerate(probe_ids):
        row_vals = "\t".join(f"{expr_cols[g][idx]:.6f}" for g in expr_cols)
        sm_lines.append(f'"{pid}"\t{row_vals}')
    sm_lines.append("!series_matrix_table_end")
    sm_path = tmp_path / "GSE123553_series_matrix.txt.gz"
    with gzip.open(sm_path, "wt", encoding="utf-8") as fh:
        fh.write("\n".join(sm_lines) + "\n")

    # Matching RNA-seq benchmark GT DEG parquet directory
    deg_dir = tmp_path / "ground_truth_degs"
    deg_dir.mkdir(parents=True, exist_ok=True)
    gt_rows = []
    for eid, sym, is_pc in genes:
        if not is_pc:
            continue
        pid = f"{eid}_at"
        if pid in up_set:
            lfc, stat, padj = 2.2, 10.0, 1e-8
        elif pid in dn_set:
            lfc, stat, padj = -2.0, -9.0, 1e-7
        else:
            lfc, stat, padj = float(rng.normal(0, 0.1)), float(rng.normal(0, 0.3)), 0.8
        gt_rows.append({"gene": sym, "log2FoldChange": lfc, "stat": stat, "pvalue": padj, "padj": padj})
    gt_df = pd.DataFrame(gt_rows).set_index("gene")
    gt_df.to_parquet(deg_dir / "GSE200309__butyrate_10mM__split_0.parquet")
    gt_df.to_parquet(deg_dir / "GSE298547__HCT116_24h_butyrate__split_0.parquet")

    return sm_path, meta_path, gpl_path, hgnc_path, deg_dir


def test_parse_metadata_and_series_matrix_and_hgnc_mapping(tmp_path: Path) -> None:
    sm_path, meta_path, gpl_path, hgnc_path, _ = _write_synthetic_gse123553_fixture(tmp_path)

    meta = parse_gse123553_metadata(meta_path)
    assert len(meta) == 32
    assert set(meta["state"]) == {"EpOCs", "d-EpOCs"}
    assert set(meta["donor"]) == {"237", "241", "243", "245"}

    probe_expr = parse_series_matrix_expression(sm_path)
    assert probe_expr.shape == (54, 32)

    gene_expr = map_gpl20650_to_hgnc(probe_expr, gpl_path, hgnc_path)
    assert "LINC001" not in gene_expr.index
    assert "CDKN1A" in gene_expr.index
    assert "SLC16A1" in gene_expr.index
    # Higher-mean probe (6_at, mean ~10) must win over low-expression duplicate (6_dup_at, mean ~6)
    assert float(gene_expr.loc["CDKN1A"].mean()) > 8.0


def test_donor_paired_ebayes_removes_donor_batch_and_recovers_direction(tmp_path: Path) -> None:
    sm_path, meta_path, gpl_path, hgnc_path, _ = _write_synthetic_gse123553_fixture(tmp_path)
    meta = parse_gse123553_metadata(meta_path)
    gene_expr = map_gpl20650_to_hgnc(parse_series_matrix_expression(sm_path), gpl_path, hgnc_path)

    sub = meta[(meta["state"] == "d-EpOCs") & (meta["timepoint"] == "24h")]
    ctrl_by_donor = dict(zip(sub[sub["conc"] == "c-"]["donor"], sub[sub["conc"] == "c-"]["gsm_id"]))
    trt_by_donor = dict(zip(sub[sub["conc"] == "5mM"]["donor"], sub[sub["conc"] == "5mM"]["gsm_id"]))

    deg = compute_donor_paired_ebayes_deg(gene_expr, ctrl_by_donor, trt_by_donor)
    assert int(deg.attrs["n_donors"]) == 4
    assert deg.loc["CDKN1A", "log2FoldChange"] > 1.5
    assert deg.loc["H1-0", "log2FoldChange"] > 1.5
    assert deg.loc["MYC", "log2FoldChange"] < -1.5
    assert deg.loc["SLC16A1", "log2FoldChange"] < -1.5
    assert deg.loc["CDKN1A", "padj"] < 0.01
    assert deg.loc["MYC", "padj"] < 0.01


def test_cross_benchmark_concordance_and_end_to_end_audit(tmp_path: Path) -> None:
    sm_path, meta_path, gpl_path, hgnc_path, deg_dir = _write_synthetic_gse123553_fixture(tmp_path)
    out_dir = tmp_path / "gse123553_audit"
    report_md = tmp_path / "GSE123553_ORGANOID_AUDIT.md"

    summary = run_gse123553_audit(
        series_matrix_path=sm_path,
        metadata_path=meta_path,
        gpl_path=gpl_path,
        hgnc_path=hgnc_path,
        gt_deg_dir=deg_dir,
        output_dir=out_dir,
        markdown_report_path=report_md,
    )

    assert summary["n_contrasts"] == 4
    assert summary["n_genes_mapped"] == 52
    assert (out_dir / "gse123553_contrast_summary.csv").exists()
    assert (out_dir / "gse123553_sentinel_trajectories.csv").exists()
    assert (out_dir / "gse123553_rnaseq_concordance.csv").exists()
    assert report_md.exists()

    conc_df = pd.read_csv(out_dir / "gse123553_rnaseq_concordance.csv")
    assert len(conc_df) > 0
    # Synthetic organoid DEGs match synthetic RNA-seq GT DEGs with 100% directional agreement
    assert float(conc_df["sig_deg_sign_acc"].max()) == pytest.approx(1.0)
    assert float(conc_df["spearman_r_all"].max()) > 0.50

    md_text = report_md.read_text(encoding="utf-8")
    assert "EpOCs" in md_text and "d-EpOCs" in md_text
    for g in ("SLC16A1", "ABCG2", "ACADS", "FFAR2", "H1-0", "CDKN1A"):
        assert g in ORGANOID_SENTINEL_GENES
        assert g in md_text
