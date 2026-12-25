"""Automated schema and experimental design inspector for Gate 1 external benchmark files."""

from __future__ import annotations

import argparse
from dataclasses import dataclass
import gzip
import json
from pathlib import Path
import tarfile
from typing import Any

import numpy as np
import pandas as pd
import xlrd


@dataclass(frozen=True)
class FileSchemaReport:
    accession: str
    filename: str
    delimiter: str
    gene_id_format: str
    value_type: str
    n_rows: int
    n_sample_cols: int
    n_missing_values: int
    sample_groups: dict[str, int]
    split_control_mode: str
    deg_method: str
    notes: str


def classify_numeric_values(arr: np.ndarray) -> str:
    """Classify expression matrix numeric type from sample values."""
    finite = arr[np.isfinite(arr)]
    if finite.size == 0:
        return "empty"
    if np.all(np.isclose(finite, np.rint(finite), atol=1e-6)):
        return "integer_raw_counts"
    col_sums = np.nansum(arr, axis=0)
    median_sum = float(np.nanmedian(col_sums))
    if 9e5 <= median_sum <= 1.1e6:
        return "tpm_float"
    return "fractional_or_normalized_float"


def _split_mode_summary(groups: dict[str, int]) -> str:
    if not groups:
        return "unknown"
    ctrl_candidates = [
        (k, v)
        for k, v in groups.items()
        if any(tok in k.lower() for tok in ("ctrl", "control", "vehicle", "dmso", "lps", "1l", "3l"))
    ]
    if not ctrl_candidates:
        ctrl_candidates = list(groups.items())
    modes = []
    for k, n in ctrl_candidates:
        if n >= 4:
            modes.append(f"{k}(n={n}): balanced_n>=4")
        elif n == 3:
            modes.append(f"{k}(n=3): circular_3way")
        else:
            modes.append(f"{k}(n={n}): ineligible_n<=2")
    return "; ".join(modes)


def inspect_gse200309(base: Path) -> FileSchemaReport:
    fp = base / "GSE200309" / "GSE200309_TxImport.GeneLevel.counts.GEO.txt.gz"
    df = pd.read_csv(fp, sep="\t")
    sample_cols = [c for c in df.columns if c != "Unnamed: 0"]
    vals = df[sample_cols].to_numpy(dtype=float)
    groups = {
        "butyrate_1mM": 3,
        "butyrate_10mM": 3,
        "acetate_1mM": 3,
        "acetate_10mM": 3,
        "propionate_1mM": 3,
        "propionate_10mM": 3,
        "control_water": 3,
    }
    return FileSchemaReport(
        accession="GSE200309",
        filename=fp.name,
        delimiter="TAB",
        gene_id_format="Ensembl (ENSG...)",
        value_type="float_tximport_counts" if classify_numeric_values(vals) != "integer_raw_counts" else "integer_raw_counts",
        n_rows=len(df),
        n_sample_cols=len(sample_cols),
        n_missing_values=int(df[sample_cols].isna().sum().sum()),
        sample_groups=groups,
        split_control_mode="circular_n=3 (1 C_in / 2 C_eval × 3)",
        deg_method="PyDESeq2 (rounded TxImport counts)",
        notes="Integer columns 1..21 correspond 1:1 to GSM6030852..GSM6030872; iPSC human intestinal epithelium.",
    )


def inspect_gse298547(base: Path) -> list[FileSchemaReport]:
    reports: list[FileSchemaReport] = []
    specs = [
        (
            "GSE298547_RNAseq_HCT116_Caco2_butyrate_figS4_counts.csv.gz",
            {"HCT116_Vehicle": 3, "HCT116_Butyrate": 3, "Caco2_Vehicle": 3, "Caco2_Butyrate": 3},
            "Caco-2 (16h) & HCT-116 (24h) butyrate vs vehicle",
        ),
        (
            "GSE298547_RNAseq_HCT116_DMEM_6hr_SCFAs_fig3_counts.csv.gz",
            {"vehicle": 3, "Propionate": 3, "Butyrate": 3, "Acetate": 3, "SCFAs_mix_5mM": 3, "SCFAs_mix_15mM": 3},
            "HCT-116 6h single SCFAs (Propionate/Butyrate/Acetate) & 1:1:1 mixes",
        ),
        (
            "GSE298547_RNAseq_HCT116_inhibitors_fig4_counts.csv.gz",
            {"DMSO": 3, "DMSO_Butyrate": 3, "Entinostat_HDACi": 3, "A485_p300i": 3, "A485_Butyrate": 3},
            "HCT-116 HPLM 24h Butyrate & Entinostat (HDACi positive control)",
        ),
    ]
    for fname, groups, note in specs:
        fp = base / "GSE298547" / fname
        df = pd.read_csv(fp)
        sample_cols = [c for c in df.columns if c not in ("ENTREZID", "SYMBOL")]
        vals = df[sample_cols].to_numpy(dtype=float)
        reports.append(
            FileSchemaReport(
                accession="GSE298547",
                filename=fname,
                delimiter="COMMA",
                gene_id_format="ENTREZID + HGNC SYMBOL",
                value_type=classify_numeric_values(vals),
                n_rows=len(df),
                n_sample_cols=len(sample_cols),
                n_missing_values=int(df[sample_cols].isna().sum().sum()),
                sample_groups=groups,
                split_control_mode="circular_n=3 (1 C_in / 2 C_eval × 3)",
                deg_method="PyDESeq2",
                notes=note,
            )
        )
    return reports


def inspect_gse198478(base: Path) -> FileSchemaReport:
    fp = base / "GSE198478" / "GSE198478_gene_id_featureCounts_copy.tsv.gz"
    df = pd.read_csv(fp, sep="\t")
    sample_cols = [c for c in df.columns if c not in ("gene", "length")]
    vals = df[sample_cols].to_numpy(dtype=float)
    groups = {"Control": 6, "Butyrate_5mM": 6, "BileAcid_LCA_DCA_UDCA_50uM": 6, "Combo": 6}
    return FileSchemaReport(
        accession="GSE198478",
        filename=fp.name,
        delimiter="TAB",
        gene_id_format="HGNC SYMBOL / Ensembl-like non-coding (AL.../AC...)",
        value_type=classify_numeric_values(vals),
        n_rows=len(df),
        n_sample_cols=len(sample_cols),
        n_missing_values=int(df[sample_cols].isna().sum().sum()),
        sample_groups=groups,
        split_control_mode="balanced_n=6 (3 C_in / 3 C_eval × 2 splits)",
        deg_method="PyDESeq2",
        notes="T84 colonic cells; BileAcid is 3-compound mix (LCA+DCA+UDCA), Combo is 4-compound mix.",
    )


def inspect_gse312490(base: Path) -> FileSchemaReport:
    fp = base / "GSE312490" / "GSE312490_raw_counts_all_samples.txt.gz"
    df = pd.read_csv(fp, sep="\t")
    sample_cols = [c for c in df.columns if c != "Column1"]
    vals = df[sample_cols].to_numpy(dtype=float)
    groups = {
        "WT_No_Treatment": 8,
        "WT_DMSO": 7,
        "WT_UroA": 8,
        "NEC_No_Treatment": 7,
        "NEC_DMSO": 7,
        "NEC_UroA": 7,
    }
    return FileSchemaReport(
        accession="GSE312490",
        filename=fp.name,
        delimiter="TAB",
        gene_id_format="HGNC SYMBOL (contains tRNAs e.g. TRNP/TRNT)",
        value_type=classify_numeric_values(vals),
        n_rows=len(df),
        n_sample_cols=len(sample_cols),
        n_missing_values=int(df[sample_cols].isna().sum().sum()),
        sample_groups=groups,
        split_control_mode="batch_stratified_balanced_n=7 (Batch1+Batch2)",
        deg_method="PyDESeq2 (~ batch + condition)",
        notes="Primary human neonatal enteroids across 2 batches (Batch1 & Batch2); requires batch covariate.",
    )


def inspect_gse228409(base: Path) -> FileSchemaReport:
    fp = base / "GSE228409" / "GSE228409_IHL.xls.gz"
    with gzip.open(fp, "rb") as fh:
        wb = xlrd.open_workbook(file_contents=fh.read())
    df = pd.read_excel(wb, sheet_name=wb.sheet_names()[0], engine="xlrd")
    sample_cols = ["ILA3", "ILA2", "ILA1", "pos3", "pos2", "pos1", "neg4", "neg2", "neg1"]
    vals = df[sample_cols].to_numpy(dtype=float)
    col_sums = np.nansum(vals, axis=0)
    val_kind = classify_numeric_values(vals)
    notes = (
        f"OLE2 binary .xls (sheet {wb.sheet_names()[0]}); "
        f"col_sums median={np.median(col_sums):,.1f}; "
        "neg=DMSO (n=3), pos=LPS (n=3), ILA=ILA+LPS (n=3) in SW480 cells. "
        "Values are continuous FPKM/normalized floats -> use moderated-t on log2(x+1)."
    )
    return FileSchemaReport(
        accession="GSE228409",
        filename=fp.name,
        delimiter="XLS_BINARY",
        gene_id_format="Ensembl (Gene id) + HGNC (Gene name)",
        value_type=f"fpkm_or_normalized_float ({val_kind})",
        n_rows=len(df),
        n_sample_cols=len(sample_cols),
        n_missing_values=int(df[sample_cols].isna().sum().sum()),
        sample_groups={"DMSO_neg": 3, "LPS_pos": 3, "ILA_plus_LPS": 3},
        split_control_mode="circular_n=3 (LPS_pos vs ILA_plus_LPS)",
        deg_method="Empirical-Bayes moderated t-test (log2(x+1))",
        notes=notes,
    )


def inspect_gse135428(base: Path) -> FileSchemaReport:
    fp = base / "GSE135428" / "GSE135428_MPS_samples_RPKMs.txt.gz"
    df = pd.read_csv(fp, sep="\t")
    sample_cols = [
        c for c in df.columns if c not in ("GeneSymbol", "biotype", "Gene", "Transcript", "Length", "Effective_Length")
    ]
    groups = {
        "LiverMPS_Ctrl (1L*)": 3,
        "LiverMPS_SCFA (2L*S)": 3,
        "LiverMPS_TregTh17 (3L*l)": 3,
        "LiverMPS_TregTh17_SCFA (4L*Sl)": 3,
        "LiverMPS_IsoCtrl_LCA_LCB": 9,
        "Colon_Epithelium_Unperturbed": 3,
        "TregTh17_IFN_IL12_only": 1,
        "TregTh17_IFN_IL12_SCFA": 1,
    }
    return FileSchemaReport(
        accession="GSE135428",
        filename=fp.name,
        delimiter="TAB",
        gene_id_format="HGNC GeneSymbol + biotype + Ensembl Gene",
        value_type="rpkm_float",
        n_rows=len(df),
        n_sample_cols=len(sample_cols),
        n_missing_values=int(df[sample_cols].isna().sum().sum()),
        sample_groups=groups,
        split_control_mode="circular_n=3 (LiverMPS); Tr/Th17 n=1 INELIGIBLE",
        deg_method="Empirical-Bayes moderated t-test (limma-trend eq on log2(RPKM+1))",
        notes=(
            "CRITICAL: n=3 SCFA-perturbed arms are Liver MPS (Hepatocytes+Kupffer), NOT colon epithelium "
            "(Epithelium has n=3 unperturbed controls only; Tr/Th17 +/- SCFA has n=1 and is excluded). "
            "Retained as secondary_cross_tissue_paradox benchmark."
        ),
    )


def inspect_gse123553(base: Path) -> FileSchemaReport:
    fp = base / "GSE123553" / "GSE123553_RAW.tar"
    with tarfile.open(fp, "r") as tf:
        cel_members = [m.name for m in tf.getmembers() if m.name.lower().endswith(".cel.gz") or m.name.lower().endswith(".cel")]
    mdf = pd.read_csv(base / "GSE123553" / "GSE123553_sample_metadata.tsv", sep="\t")
    return FileSchemaReport(
        accession="GSE123553",
        filename=fp.name,
        delimiter="TAR_CEL",
        gene_id_format="Affymetrix Probe IDs (GPL20650)",
        value_type="affy_cel_archive",
        n_rows=len(cel_members),
        n_sample_cols=len(mdf),
        n_missing_values=0,
        sample_groups={"EpOCs_dEpOCs_4donors_4timepoints_3doses": len(mdf)},
        split_control_mode="auxiliary_microarray_track (excluded from primary RNA-seq JSONL)",
        deg_method="Auxiliary Series Matrix / module reference only",
        notes=f"{len(cel_members)} CEL files in tar; kept separate from Primary RNA-seq Gate 1 track.",
    )


def render_audit_markdown(reports: list[FileSchemaReport]) -> str:
    lines = [
        "# Gate 1 External Benchmark Schema & Experimental Design Audit (Phase 1 / Task 1.1)",
        "",
        "- **Audit Date:** 2026-12-04",
        "- **Source Directory:** `data/gate1_benchmarks/`",
        "",
        "## 1. File Schema Summary (All 7 Datasets)",
        "",
        "| Accession | File | Delimiter | Gene IDs | Value Type | Shape (Rows × Samples) | Missing | Split-Control Mode | DEG Method |",
        "|---|---|---|---|---|---:|---:|---|---|",
    ]
    for r in reports:
        lines.append(
            f"| `{r.accession}` | `{r.filename}` | {r.delimiter} | {r.gene_id_format} | `{r.value_type}` | "
            f"{r.n_rows:,} × {r.n_sample_cols} | {r.n_missing_values} | {r.split_control_mode} | {r.deg_method} |"
        )

    lines.extend(["", "## 2. Per-Dataset Replicate Structure & Critical Caveats", ""])
    for r in reports:
        lines.append(f"### `{r.accession}` — `{r.filename}`")
        lines.append(f"- **Groups (`n`):** `{json.dumps(r.sample_groups, ensure_ascii=False)}`")
        lines.append(f"- **Split-Control:** {r.split_control_mode}")
        lines.append(f"- **DEG Method:** {r.deg_method}")
        lines.append(f"- **Notes:** {r.notes}")
        lines.append("")

    return "\n".join(lines)


def run_inspection(in_dir: Path, report_path: Path) -> list[FileSchemaReport]:
    reports: list[FileSchemaReport] = [
        inspect_gse200309(in_dir),
        *inspect_gse298547(in_dir),
        inspect_gse198478(in_dir),
        inspect_gse312490(in_dir),
        inspect_gse228409(in_dir),
        inspect_gse135428(in_dir),
        inspect_gse123553(in_dir),
    ]
    md = render_audit_markdown(reports)
    report_path.parent.mkdir(parents=True, exist_ok=True)
    report_path.write_text(md, encoding="utf-8")
    return reports


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Inspect Gate 1 external benchmark schemas.")
    parser.add_argument(
        "--in-dir",
        type=Path,
        default=Path("data/gate1_benchmarks"),
    )
    parser.add_argument("--report", type=Path, default=Path("docs/GATE1_SCHEMA_AUDIT.md"))
    args = parser.parse_args(argv)
    reports = run_inspection(args.in_dir, args.report)
    print(f"SCHEMA AUDIT COMPLETE: {len(reports)} file entries inspected -> {args.report}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
