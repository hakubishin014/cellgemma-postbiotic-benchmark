"""Unit tests for Gate 1 external benchmark downloader, SHA256 recorder, and GEO GSM parser."""

from __future__ import annotations

from pathlib import Path

from src.audit.download_gate1_data import (
    compute_sha256,
    load_gate1_benchmarks,
    parse_geo_gsm_brief_soft,
    write_checksum_table,
)


def test_load_gate1_benchmarks_returns_only_seven_gate1_studies() -> None:
    benchmarks = load_gate1_benchmarks(Path("configs/cohorts.yaml"))
    accs = [b.accession for b in benchmarks]
    assert accs == [
        "GSE200309",
        "GSE298547",
        "GSE198478",
        "GSE312490",
        "GSE228409",
        "GSE135428",
        "GSE123553",
    ]
    # Ensure large scRNA-seq cohorts are never included in Gate 1 download list
    for excluded in ("SCP1884", "SCP259", "SCP2959", "GSE214695", "GSE266616", "GSE255722"):
        assert excluded not in accs
    assert all(len(b.supplementary_urls) >= 1 for b in benchmarks)


def test_compute_sha256_and_write_checksum_table(tmp_path: Path) -> None:
    sample_file = tmp_path / "sample.txt"
    sample_file.write_text("cellgemma-test-payload\n", encoding="utf-8")
    digest = compute_sha256(sample_file)
    assert len(digest) == 64

    out_tsv = tmp_path / "checksums_sha256.tsv"
    write_checksum_table(
        [
            {
                "accession": "GSE200309",
                "filename": "sample.txt",
                "relative_path": "GSE200309/sample.txt",
                "size_bytes": sample_file.stat().st_size,
                "sha256": digest,
                "url": "https://example.org/sample.txt",
            }
        ],
        out_tsv,
    )
    lines = out_tsv.read_text(encoding="utf-8").strip().splitlines()
    assert len(lines) == 2
    assert "GSE200309" in lines[1]
    assert digest in lines[1]


def test_parse_geo_gsm_brief_soft() -> None:
    soft_sample = """^SAMPLE = GSM6030901
!Sample_title = Control_rep1
!Sample_geo_accession = GSM6030901
!Sample_source_name_ch1 = iPSC-derived intestinal epithelial layer
!Sample_characteristics_ch1 = treatment: water control
!Sample_characteristics_ch1 = dose: 0 mM
^SAMPLE = GSM6030902
!Sample_title = Butyrate_10mM_rep1
!Sample_geo_accession = GSM6030902
!Sample_source_name_ch1 = iPSC-derived intestinal epithelial layer
!Sample_characteristics_ch1 = treatment: butyrate
!Sample_characteristics_ch1 = dose: 10 mM
"""
    rows = parse_geo_gsm_brief_soft(soft_sample, series_accession="GSE200309")
    assert len(rows) == 2
    assert rows[0]["series_accession"] == "GSE200309"
    assert rows[0]["gsm_id"] == "GSM6030901"
    assert rows[0]["title"] == "Control_rep1"
    assert "treatment: water control" in rows[0]["characteristics"]
    assert rows[1]["gsm_id"] == "GSM6030902"
    assert "dose: 10 mM" in rows[1]["characteristics"]
