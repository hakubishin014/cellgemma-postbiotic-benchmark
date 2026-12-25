"""Audit overlap between configs/metabolites.yaml and CellGemma small-molecule training sets.

Checks Tahoe-100M, EmeraldBay, LINCS L1000 (GSE92742 + GSE70138), and SciPlex 3 (GSE139944)
using RDKit Canonical Isomeric SMILES, full InChIKey, 14-char InChIKey connectivity block
(with salt/counterion stripping to catch sodium salts / HCl salts), and normalized names.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
import re
from typing import Any

import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem.MolStandardize import rdMolStandardize
import yaml


RDLogger.DisableLog("rdApp.*")
_LARGEST_FRAG = rdMolStandardize.LargestFragmentChooser()
_UNCHARGER = rdMolStandardize.Uncharger()


@dataclass(frozen=True)
class MolDescriptors:
    canonical_smiles: str
    inchikey: str
    inchikey_connectivity: str
    parent_canonical_smiles: str
    parent_inchikey: str
    parent_inchikey_connectivity: str


@dataclass(frozen=True)
class ReferenceCompoundIndex:
    by_smiles: dict[str, list[tuple[str, str]]]
    by_inchikey: dict[str, list[tuple[str, str]]]
    by_connectivity: dict[str, list[tuple[str, str]]]
    by_parent_connectivity: dict[str, list[tuple[str, str]]]
    by_name: dict[str, list[tuple[str, str]]]
    dataset_counts: dict[str, int]


@dataclass(frozen=True)
class OverlapResult:
    entry_id: str
    name: str
    role: str
    category: str
    smiles: str | None
    inchikey: str | None
    status: str  # "in_distribution" | "zero_shot" | "not_applicable"
    matched_datasets: list[str]
    match_types: dict[str, list[str]]
    matched_reference_names: dict[str, list[str]]


def standardize_name(name: str) -> str:
    """Normalize compound name to lowercase alphanumeric tokens."""
    cleaned = re.sub(r"[^a-z0-9]+", " ", str(name).lower()).strip()
    return re.sub(r"\s+", " ", cleaned)


def mol_descriptors_from_smiles(smiles: str | None) -> MolDescriptors | None:
    """Compute canonical isomeric SMILES, InChIKey, and salt-stripped parent descriptors."""
    if not isinstance(smiles, str):
        return None
    s = smiles.strip()
    if not s or s in ("-666", "NA", "nan", "None", "restricted"):
        return None
    mol = Chem.MolFromSmiles(s)
    if mol is None:
        return None
    can = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
    ik = Chem.MolToInchiKey(mol) or ""
    ik_conn = ik.split("-")[0] if ik else ""

    try:
        parent = _UNCHARGER.uncharge(_LARGEST_FRAG.choose(mol))
        p_can = Chem.MolToSmiles(parent, canonical=True, isomericSmiles=True)
        p_ik = Chem.MolToInchiKey(parent) or ""
        p_conn = p_ik.split("-")[0] if p_ik else ""
    except Exception:
        p_can, p_ik, p_conn = can, ik, ik_conn

    return MolDescriptors(
        canonical_smiles=can,
        inchikey=ik,
        inchikey_connectivity=ik_conn,
        parent_canonical_smiles=p_can,
        parent_inchikey=p_ik,
        parent_inchikey_connectivity=p_conn,
    )


def load_reference_tables(
    tahoe_path: Path | None = None,
    emeraldbay_path: Path | None = None,
    l1000_paths: list[Path] | None = None,
    sciplex_path: Path | None = None,
) -> pd.DataFrame:
    """Load all available CellGemma small-molecule training reference metadata tables."""
    records: list[dict[str, str]] = []

    if tahoe_path and tahoe_path.is_file():
        df = pd.read_parquet(tahoe_path)
        for _, row in df.iterrows():
            records.append(
                {
                    "dataset": "tahoe",
                    "name": str(row.get("drug", "")),
                    "smiles": str(row.get("canonical_smiles", "")),
                    "inchikey": "",
                }
            )

    if emeraldbay_path and emeraldbay_path.is_file():
        df = pd.read_parquet(emeraldbay_path)
        for _, row in df.iterrows():
            records.append(
                {
                    "dataset": "emeraldbay",
                    "name": str(row.get("drug", "")),
                    "smiles": str(row.get("canonical-smiles", row.get("canonical_smiles", ""))),
                    "inchikey": "",
                }
            )

    for lp in l1000_paths or []:
        if not lp.is_file():
            continue
        df = pd.read_csv(lp, sep="\t", low_memory=False)
        if "pert_type" in df.columns:
            df = df[df["pert_type"] == "trt_cp"]
        for _, row in df.iterrows():
            records.append(
                {
                    "dataset": "l1000",
                    "name": str(row.get("pert_iname", "")),
                    "smiles": str(row.get("canonical_smiles", "")),
                    "inchikey": str(row.get("inchi_key", "")),
                }
            )

    if sciplex_path and sciplex_path.is_file():
        df = pd.read_csv(sciplex_path, sep="\t", low_memory=False)
        sub = df[["name", "SMILES"]].drop_duplicates()
        for _, row in sub.iterrows():
            name = str(row.get("name", ""))
            smiles = str(row.get("SMILES", ""))
            if name in ("NA", "nan", "") and smiles in ("NA", "nan", ""):
                continue
            records.append(
                {
                    "dataset": "sciplex",
                    "name": name,
                    "smiles": smiles,
                    "inchikey": "",
                }
            )

    return pd.DataFrame(records, columns=["dataset", "name", "smiles", "inchikey"])


def build_reference_index(ref_df: pd.DataFrame) -> ReferenceCompoundIndex:
    """Build multi-key chemical lookup index across all reference datasets."""
    by_smiles: dict[str, list[tuple[str, str]]] = defaultdict(list)
    by_inchikey: dict[str, list[tuple[str, str]]] = defaultdict(list)
    by_connectivity: dict[str, list[tuple[str, str]]] = defaultdict(list)
    by_parent_connectivity: dict[str, list[tuple[str, str]]] = defaultdict(list)
    by_name: dict[str, list[tuple[str, str]]] = defaultdict(list)
    dataset_unique: dict[str, set[str]] = defaultdict(set)

    # Deduplicate (dataset, name, smiles) before RDKit parsing for speed
    dedup = ref_df.drop_duplicates(subset=["dataset", "name", "smiles"]).copy()
    for _, row in dedup.iterrows():
        ds = str(row["dataset"])
        raw_name = str(row.get("name", "")).strip()
        raw_smiles = str(row.get("smiles", "")).strip()
        raw_ik = str(row.get("inchikey", "")).strip()
        dataset_unique[ds].add(f"{raw_name}|{raw_smiles}")

        norm_name = standardize_name(raw_name)
        if norm_name and norm_name not in ("na", "nan", "none", "666"):
            by_name[norm_name].append((ds, raw_name))

        if raw_ik and raw_ik not in ("-666", "NA", "nan", "None", "restricted") and len(raw_ik) >= 14:
            by_inchikey[raw_ik].append((ds, raw_name))
            by_connectivity[raw_ik.split("-")[0]].append((ds, raw_name))

        desc = mol_descriptors_from_smiles(raw_smiles)
        if desc is not None:
            by_smiles[desc.canonical_smiles].append((ds, raw_name))
            if desc.inchikey:
                by_inchikey[desc.inchikey].append((ds, raw_name))
                by_connectivity[desc.inchikey_connectivity].append((ds, raw_name))
            if desc.parent_inchikey_connectivity:
                by_parent_connectivity[desc.parent_inchikey_connectivity].append((ds, raw_name))

    return ReferenceCompoundIndex(
        by_smiles=dict(by_smiles),
        by_inchikey=dict(by_inchikey),
        by_connectivity=dict(by_connectivity),
        by_parent_connectivity=dict(by_parent_connectivity),
        by_name=dict(by_name),
        dataset_counts={k: len(v) for k, v in dataset_unique.items()},
    )


def evaluate_panel_overlap(
    panel_config: dict[str, Any],
    index: ReferenceCompoundIndex,
) -> list[OverlapResult]:
    """Check every metabolite and control in panel_config against the reference index."""
    results: list[OverlapResult] = []
    entries = [*panel_config.get("metabolites", []), *panel_config.get("controls", [])]

    for entry in entries:
        entry_id = str(entry["id"])
        name = str(entry["name"])
        role = str(entry.get("role", "metabolite"))
        category = str(entry.get("category", ""))
        smiles = entry.get("smiles")

        if smiles is None:
            results.append(
                OverlapResult(
                    entry_id=entry_id,
                    name=name,
                    role=role,
                    category=category,
                    smiles=None,
                    inchikey=None,
                    status="not_applicable",
                    matched_datasets=[],
                    match_types={},
                    matched_reference_names={},
                )
            )
            continue

        desc = mol_descriptors_from_smiles(smiles)
        if desc is None:
            raise ValueError(f"Invalid SMILES in panel for {entry_id}: {smiles!r}")

        ds_match_types: dict[str, set[str]] = defaultdict(set)
        ds_ref_names: dict[str, set[str]] = defaultdict(set)

        for ds, rname in index.by_smiles.get(desc.canonical_smiles, []):
            ds_match_types[ds].add("exact_smiles")
            ds_ref_names[ds].add(rname)

        for ds, rname in index.by_inchikey.get(desc.inchikey, []):
            ds_match_types[ds].add("exact_inchikey")
            ds_ref_names[ds].add(rname)

        for ds, rname in index.by_connectivity.get(desc.inchikey_connectivity, []):
            ds_match_types[ds].add("inchikey_connectivity")
            ds_ref_names[ds].add(rname)

        for ds, rname in index.by_parent_connectivity.get(desc.parent_inchikey_connectivity, []):
            ds_match_types[ds].add("parent_connectivity")
            ds_ref_names[ds].add(rname)

        # Check normalized name and short aliases (e.g. "Vorinostat" from "Vorinostat (SAHA)")
        candidate_names = {standardize_name(name), standardize_name(entry_id)}
        base_name = re.sub(r"\([^)]*\)", "", name).strip()
        if base_name:
            candidate_names.add(standardize_name(base_name))
        for cname in candidate_names:
            if len(cname) < 4:
                continue
            for ds, rname in index.by_name.get(cname, []):
                ds_match_types[ds].add("name_match")
                ds_ref_names[ds].add(rname)

        matched_datasets = sorted(ds_match_types.keys())
        status = "in_distribution" if matched_datasets else "zero_shot"
        results.append(
            OverlapResult(
                entry_id=entry_id,
                name=name,
                role=role,
                category=category,
                smiles=desc.canonical_smiles,
                inchikey=desc.inchikey,
                status=status,
                matched_datasets=matched_datasets,
                match_types={ds: sorted(types) for ds, types in ds_match_types.items()},
                matched_reference_names={ds: sorted(names)[:3] for ds, names in ds_ref_names.items()},
            )
        )

    return results


def render_markdown_report(
    results: list[OverlapResult],
    dataset_counts: dict[str, int],
) -> str:
    """Generate docs/METABOLITE_OVERLAP_AUDIT.md content."""
    met_results = [r for r in results if r.role == "metabolite"]
    ctrl_results = [r for r in results if r.role == "control"]
    n_met_id = sum(1 for r in met_results if r.status == "in_distribution")
    n_met_zs = sum(1 for r in met_results if r.status == "zero_shot")

    lines = [
        "# Metabolite Training-Distribution Overlap Audit (In-Distribution vs Zero-Shot)",
        "",
        "- **Audit Date:** 2026-12-04",
        "- **Model Audited:** `google/cellgemma-e4b` (small-molecule fine-tuning datasets: Tahoe-100M, EmeraldBay, LINCS L1000, SciPlex 3)",
        "- **Matching Criteria:** RDKit Canonical Isomeric SMILES, full 27-char InChIKey, 14-char InChIKey connectivity block (including salt/counterion-stripped parent fragment to catch sodium/HCl salts), and normalized compound name.",
        "",
        "## 1. Reference Training Datasets Checked",
        "",
        "| Dataset | Source | Unique Compound Records Parsed |",
        "|---|---|---:|",
        f"| **Tahoe-100M** | `tahoebio/Tahoe-100M` (`metadata/drug_metadata.parquet`) | {dataset_counts.get('tahoe', 0)} |",
        f"| **EmeraldBay** | `tahoebio/EmeraldBay` (`metadata/drug_metadata.parquet`) | {dataset_counts.get('emeraldbay', 0)} |",
        f"| **LINCS L1000** | NCBI GEO `GSE92742` + `GSE70138` (`pert_info.txt.gz`, `trt_cp`) | {dataset_counts.get('l1000', 0)} |",
        f"| **SciPlex 3** | NCBI GEO `GSE139944` (`GSM4150378_sciPlex3_A549_MCF7_K562_hashTable_metadata.txt.gz`) | {dataset_counts.get('sciplex', 0)} |",
        "",
        "## 2. Summary (20 Gut Microbial Metabolites)",
        "",
        f"- **In-Distribution (present in ≥1 CellGemma small-molecule training dataset):** {n_met_id} / {len(met_results)}",
        f"- **True Zero-Shot (absent from all 4 CellGemma small-molecule training datasets):** {n_met_zs} / {len(met_results)}",
        "- **Critic Audit Implication:** Per `RESEARCH_PLAN.md` Section 5 (Audit Item #2), Gate 1 and Phase 3–5 analyses MUST report performance separately for **In-Distribution** vs **Zero-Shot** metabolites so accuracy is never confounded by training-set memorization.",
        "",
        "## 3. Complete Overlap Matrix (20 Metabolites + 4 Controls)",
        "",
        "| ID | Name | Role / Category | InChIKey | Status | Matched Datasets | Match Evidence (Reference Names) |",
        "|---|---|---|---|---|---|---|",
    ]

    for r in [*met_results, *ctrl_results]:
        ik = f"`{r.inchikey}`" if r.inchikey else "—"
        ds_str = ", ".join(r.matched_datasets) if r.matched_datasets else "None"
        evidence_parts = []
        for ds in r.matched_datasets:
            mtypes = "/".join(r.match_types.get(ds, []))
            rnames = ", ".join(r.matched_reference_names.get(ds, []))
            evidence_parts.append(f"**{ds}** ({mtypes}: {rnames})")
        ev_str = "; ".join(evidence_parts) if evidence_parts else "—"
        lines.append(
            f"| `{r.entry_id}` | {r.name} | {r.role} / {r.category} | {ik} | **{r.status}** | {ds_str} | {ev_str} |"
        )

    lines.append("")
    return "\n".join(lines)


def update_metabolites_yaml_status(yaml_path: Path, results: list[OverlapResult]) -> None:
    """Update in_distribution_status field in configs/metabolites.yaml in-place."""
    by_id = {r.entry_id: r for r in results}
    text = yaml_path.read_text(encoding="utf-8")
    current_id: str | None = None
    out_lines: list[str] = []
    for line in text.splitlines():
        id_match = re.match(r'^\s*-\s+id:\s+"([^"]+)"', line)
        if id_match:
            current_id = id_match.group(1)
        if current_id and re.match(r"^\s+in_distribution_status:", line):
            r = by_id[current_id]
            if r.matched_datasets:
                val = f"{r.status} ({','.join(r.matched_datasets)})"
            else:
                val = r.status
            indent = line[: len(line) - len(line.lstrip())]
            out_lines.append(f'{indent}in_distribution_status: "{val}"')
        else:
            out_lines.append(line)
    yaml_path.write_text("\n".join(out_lines) + "\n", encoding="utf-8")


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Audit metabolite overlap with CellGemma training datasets.")
    parser.add_argument("--metabolites", type=Path, default=Path("configs/metabolites.yaml"))
    parser.add_argument("--tahoe", type=Path, default=None)
    parser.add_argument("--emeraldbay", type=Path, default=None)
    parser.add_argument("--l1000", type=Path, nargs="*", default=[])
    parser.add_argument("--sciplex", type=Path, default=None)
    parser.add_argument("--report", type=Path, default=Path("docs/METABOLITE_OVERLAP_AUDIT.md"))
    parser.add_argument("--update-yaml", action="store_true")
    args = parser.parse_args(argv)

    with args.metabolites.open("r", encoding="utf-8") as fh:
        panel_config = yaml.safe_load(fh)

    ref_df = load_reference_tables(
        tahoe_path=args.tahoe,
        emeraldbay_path=args.emeraldbay,
        l1000_paths=args.l1000,
        sciplex_path=args.sciplex,
    )
    index = build_reference_index(ref_df)
    results = evaluate_panel_overlap(panel_config, index)
    report_md = render_markdown_report(results, index.dataset_counts)
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(report_md, encoding="utf-8")

    if args.update_yaml:
        update_metabolites_yaml_status(args.metabolites, results)

    met_id = sum(1 for r in results if r.role == "metabolite" and r.status == "in_distribution")
    met_zs = sum(1 for r in results if r.role == "metabolite" and r.status == "zero_shot")
    print(f"OVERLAP AUDIT COMPLETE: metabolites in_distribution={met_id}, zero_shot={met_zs}; report={args.report}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
