"""RDKit canonical SMILES and schema validator for configs/metabolites.yaml."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import sys
from typing import Any

from rdkit import Chem
import yaml


class MetaboliteValidationError(ValueError):
    """Raised when metabolites.yaml fails schema or RDKit canonicalization checks."""


@dataclass(frozen=True)
class ValidationReport:
    """Summary of metabolite configuration validation."""

    n_metabolites: int
    n_controls: int
    n_smiles_validated: int
    passed: bool


def canonicalize_smiles(smiles: str) -> str:
    """Return RDKit canonical isomeric SMILES or raise MetaboliteValidationError."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise MetaboliteValidationError(f"Invalid SMILES string: {smiles!r}")
    return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)


def validate_metabolites_config(config: dict[str, Any]) -> ValidationReport:
    """Validate metabolite/control panel counts, RDKit canonical SMILES, and uniqueness."""
    if not isinstance(config, dict):
        raise MetaboliteValidationError("Config root must be a mapping.")

    metabolites = config.get("metabolites")
    controls = config.get("controls")
    if not isinstance(metabolites, list) or not isinstance(controls, list):
        raise MetaboliteValidationError("'metabolites' and 'controls' must be lists.")

    expected = config.get("expected_counts", {})
    exp_met = int(expected.get("metabolites", 20))
    exp_ctrl = int(expected.get("controls", 4))

    if len(metabolites) != exp_met:
        raise MetaboliteValidationError(
            f"Expected {exp_met} metabolites, found {len(metabolites)}."
        )
    if len(controls) != exp_ctrl:
        raise MetaboliteValidationError(
            f"Expected {exp_ctrl} controls, found {len(controls)}."
        )

    seen_ids: set[str] = set()
    seen_smiles: dict[str, str] = {}
    n_smiles_validated = 0

    for entry in [*metabolites, *controls]:
        if not isinstance(entry, dict):
            raise MetaboliteValidationError("Every panel entry must be a mapping.")
        entry_id = entry.get("id")
        if not entry_id or not isinstance(entry_id, str):
            raise MetaboliteValidationError(f"Missing or invalid entry id: {entry_id!r}")
        if entry_id in seen_ids:
            raise MetaboliteValidationError(f"Duplicate entry id: {entry_id!r}")
        seen_ids.add(entry_id)

        smiles = entry.get("smiles")
        if smiles is None:
            if entry.get("control_type") != "cell_context_null":
                raise MetaboliteValidationError(
                    f"Entry {entry_id!r} has null SMILES but is not 'cell_context_null'."
                )
            continue

        if not isinstance(smiles, str) or not smiles.strip():
            raise MetaboliteValidationError(f"Entry {entry_id!r} has invalid SMILES: {smiles!r}")

        canonical = canonicalize_smiles(smiles)
        if smiles != canonical:
            raise MetaboliteValidationError(
                f"Non-canonical SMILES for {entry_id!r}: got {smiles!r}, expected {canonical!r}"
            )
        if canonical in seen_smiles:
            raise MetaboliteValidationError(
                f"Duplicate canonical SMILES for {entry_id!r} and {seen_smiles[canonical]!r}: {canonical!r}"
            )
        seen_smiles[canonical] = entry_id
        n_smiles_validated += 1

    return ValidationReport(
        n_metabolites=len(metabolites),
        n_controls=len(controls),
        n_smiles_validated=n_smiles_validated,
        passed=True,
    )


def validate_metabolites_file(path: str | Path) -> ValidationReport:
    """Load YAML from disk and run validate_metabolites_config."""
    config_path = Path(path)
    if not config_path.is_file():
        raise MetaboliteValidationError(f"Metabolites file not found: {config_path}")
    with config_path.open("r", encoding="utf-8") as fh:
        config = yaml.safe_load(fh)
    return validate_metabolites_config(config)


def main(argv: list[str] | None = None) -> int:
    """CLI entrypoint for validating metabolites YAML."""
    args = sys.argv[1:] if argv is None else argv
    target = Path(args[0]) if args else Path("configs/metabolites.yaml")
    try:
        report = validate_metabolites_file(target)
    except MetaboliteValidationError as exc:
        print(f"VALIDATION FAILED ({target}): {exc}", file=sys.stderr)
        return 1

    print(
        f"VALIDATION PASSED ({target}): "
        f"{report.n_metabolites} metabolites + {report.n_controls} controls "
        f"({report.n_smiles_validated} RDKit canonical SMILES verified)."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
