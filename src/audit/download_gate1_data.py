"""Idempotent downloader for Gate 1 external benchmarks -> external SSD + SHA256 + GSM metadata.

Downloads ONLY the small Gate 1 external_benchmarks entries listed in configs/cohorts.yaml
into data/gate1_benchmarks/ (strictly outside Git).
Large IBD scRNA-seq cohorts (SCP1884, SCP259, SCP2959, etc.) are intentionally deferred
until after Gate 1 GO approval.
"""

from __future__ import annotations

import argparse
import csv
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import time
from typing import Any
import urllib.parse
import urllib.request

import yaml


DEFAULT_COHORTS_CONFIG = Path("configs/cohorts.yaml")
DEFAULT_OUT_SUBDIR = "gate1_benchmarks"
USER_AGENT = "cellgemma-gut-atlas-downloader/0.1"


@dataclass(frozen=True)
class Gate1BenchmarkSpec:
    accession: str
    study: str
    assay: str
    supplementary_urls: list[str]


def load_gate1_benchmarks(config_path: str | Path = DEFAULT_COHORTS_CONFIG) -> list[Gate1BenchmarkSpec]:
    """Load ONLY external_benchmarks from configs/cohorts.yaml."""
    with Path(config_path).open("r", encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)
    specs: list[Gate1BenchmarkSpec] = []
    for item in cfg.get("external_benchmarks", []):
        urls = [str(u) for u in item.get("supplementary_urls", []) if str(u).strip()]
        specs.append(
            Gate1BenchmarkSpec(
                accession=str(item["accession"]),
                study=str(item.get("study", "")),
                assay=str(item.get("assay", "")),
                supplementary_urls=urls,
            )
        )
    return specs


def compute_sha256(path: Path, chunk_size: int = 1024 * 1024) -> str:
    """Compute SHA256 hex digest of a file."""
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(chunk_size)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def parse_geo_gsm_brief_soft(soft_text: str, series_accession: str) -> list[dict[str, str]]:
    """Parse GEO GSM brief SOFT text into structured per-sample metadata rows."""
    rows: list[dict[str, str]] = []
    current: dict[str, Any] | None = None

    def flush() -> None:
        if current is None:
            return
        rows.append(
            {
                "series_accession": series_accession,
                "gsm_id": str(current.get("gsm_id", "")),
                "title": str(current.get("title", "")),
                "source_name": str(current.get("source_name", "")),
                "characteristics": " | ".join(current.get("characteristics", [])),
            }
        )

    for raw_line in soft_text.splitlines():
        line = raw_line.strip()
        if line.startswith("^SAMPLE ="):
            flush()
            gsm = line.split("=", 1)[1].strip()
            current = {"gsm_id": gsm, "title": "", "source_name": "", "characteristics": []}
        elif current is not None:
            if line.startswith("!Sample_geo_accession ="):
                current["gsm_id"] = line.split("=", 1)[1].strip()
            elif line.startswith("!Sample_title ="):
                current["title"] = line.split("=", 1)[1].strip()
            elif line.startswith("!Sample_source_name_ch1 ="):
                current["source_name"] = line.split("=", 1)[1].strip()
            elif line.startswith("!Sample_characteristics_ch1 ="):
                current["characteristics"].append(line.split("=", 1)[1].strip())
    flush()
    return rows


def download_file_idempotent(url: str, dest: Path, timeout: float = 120.0) -> bool:
    """Download URL to dest if missing or empty. Returns True if newly downloaded, False if skipped."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.is_file() and dest.stat().st_size > 0:
        return False

    tmp_dest = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as resp, tmp_dest.open("wb") as out_fh:
        while True:
            chunk = resp.read(1024 * 1024)
            if not chunk:
                break
            out_fh.write(chunk)
    tmp_dest.replace(dest)
    return True


def fetch_geo_gsm_metadata(series_accession: str, timeout: float = 60.0) -> list[dict[str, str]]:
    """Fetch brief SOFT metadata for all GSM samples in a GEO series."""
    url = (
        f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?"
        f"acc={urllib.parse.quote(series_accession)}&targ=gsm&form=text&view=brief"
    )
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        text = resp.read().decode("utf-8", errors="replace")
    return parse_geo_gsm_brief_soft(text, series_accession=series_accession)


def write_checksum_table(records: list[dict[str, Any]], out_path: Path) -> None:
    """Write SHA256 checksum manifest TSV."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = ["accession", "filename", "relative_path", "size_bytes", "sha256", "url"]
    with out_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for rec in records:
            writer.writerow({k: rec.get(k, "") for k in fieldnames})


def write_sample_metadata_table(rows: list[dict[str, str]], out_path: Path) -> None:
    """Write combined GSM sample & treatment metadata TSV."""
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = ["series_accession", "gsm_id", "title", "source_name", "characteristics"]
    with out_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in fieldnames})


def run_download(
    config_path: Path = DEFAULT_COHORTS_CONFIG,
    out_root: Path | None = None,
) -> dict[str, Any]:
    """Download all Gate 1 external benchmarks, compute SHA256, and save sample metadata."""
    with config_path.open("r", encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)
    if out_root is None:
        raw_dir = Path(cfg["storage"]["raw_data_dir"])
        out_root = raw_dir / DEFAULT_OUT_SUBDIR

    out_root.mkdir(parents=True, exist_ok=True)
    specs = load_gate1_benchmarks(config_path)

    checksum_records: list[dict[str, Any]] = []
    all_sample_rows: list[dict[str, str]] = []
    errors: list[str] = []

    for spec in specs:
        acc_dir = out_root / spec.accession
        acc_dir.mkdir(parents=True, exist_ok=True)
        print(f"[{spec.accession}] Downloading {len(spec.supplementary_urls)} supplementary file(s)...", flush=True)

        for url in spec.supplementary_urls:
            filename = Path(urllib.parse.urlparse(url).path).name
            dest = acc_dir / filename
            try:
                downloaded = download_file_idempotent(url, dest)
                size_bytes = dest.stat().st_size
                digest = compute_sha256(dest)
                status = "DOWNLOADED" if downloaded else "SKIPPED_EXISTING"
                print(f"  {status}: {dest.name} ({size_bytes:,} bytes, sha256={digest[:12]}...)", flush=True)
                checksum_records.append(
                    {
                        "accession": spec.accession,
                        "filename": filename,
                        "relative_path": f"{spec.accession}/{filename}",
                        "size_bytes": size_bytes,
                        "sha256": digest,
                        "url": url,
                    }
                )
            except Exception as exc:
                msg = f"[{spec.accession}] Failed downloading {url}: {exc}"
                print(f"  ERROR: {msg}", flush=True)
                errors.append(msg)

        try:
            gsm_rows = fetch_geo_gsm_metadata(spec.accession)
            write_sample_metadata_table(gsm_rows, acc_dir / f"{spec.accession}_sample_metadata.tsv")
            all_sample_rows.extend(gsm_rows)
            print(f"  METADATA: {len(gsm_rows)} GSM samples saved to {spec.accession}_sample_metadata.tsv", flush=True)
        except Exception as exc:
            msg = f"[{spec.accession}] Failed fetching GSM metadata: {exc}"
            print(f"  ERROR: {msg}", flush=True)
            errors.append(msg)
        time.sleep(0.25)

    write_checksum_table(checksum_records, out_root / "checksums_sha256.tsv")
    write_sample_metadata_table(all_sample_rows, out_root / "gate1_sample_metadata.tsv")

    summary = {
        "out_root": str(out_root),
        "n_datasets": len(specs),
        "n_files": len(checksum_records),
        "total_bytes": sum(int(r["size_bytes"]) for r in checksum_records),
        "n_samples": len(all_sample_rows),
        "errors": errors,
        "files": checksum_records,
    }
    (out_root / "download_manifest.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False),
        encoding="utf-8",
    )
    print(
        f"GATE1 DOWNLOAD COMPLETE: {summary['n_files']} files "
        f"({summary['total_bytes'] / (1024**2):.2f} MB), "
        f"{summary['n_samples']} GSM samples, {len(errors)} errors.",
        flush=True,
    )
    return summary


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Download Gate 1 external benchmarks to external SSD.")
    parser.add_argument("--config", type=Path, default=DEFAULT_COHORTS_CONFIG)
    parser.add_argument("--out-dir", type=Path, default=None)
    args = parser.parse_args(argv)
    summary = run_download(config_path=args.config, out_root=args.out_dir)
    return 1 if summary["errors"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
