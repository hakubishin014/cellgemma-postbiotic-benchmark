"""Unit tests for metabolite YAML schema and RDKit Canonical SMILES validation."""

from pathlib import Path
import copy

import pytest
import yaml

from src.audit.validate_metabolites import (
    MetaboliteValidationError,
    validate_metabolites_config,
    validate_metabolites_file,
)


CONFIG_PATH = Path("configs/metabolites.yaml")


def test_frozen_metabolites_yaml_validates() -> None:
    report = validate_metabolites_file(CONFIG_PATH)
    assert report.n_metabolites == 20
    assert report.n_controls == 4
    assert report.n_smiles_validated == 23
    assert report.passed is True


def test_invalid_smiles_raises() -> None:
    with CONFIG_PATH.open("r", encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)
    bad = copy.deepcopy(cfg)
    bad["metabolites"][0]["smiles"] = "NOT_A_VALID_SMILES((("
    with pytest.raises(MetaboliteValidationError, match="Invalid SMILES"):
        validate_metabolites_config(bad)


def test_non_canonical_smiles_raises() -> None:
    with CONFIG_PATH.open("r", encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)
    bad = copy.deepcopy(cfg)
    # Non-canonical SMILES for butyrate ("O=C(O)CCC" vs canonical "CCCC(=O)O")
    bad["metabolites"][0]["smiles"] = "O=C(O)CCC"
    with pytest.raises(MetaboliteValidationError, match="Non-canonical SMILES"):
        validate_metabolites_config(bad)


def test_duplicate_canonical_smiles_raises() -> None:
    with CONFIG_PATH.open("r", encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)
    bad = copy.deepcopy(cfg)
    bad["metabolites"][1]["smiles"] = bad["metabolites"][0]["smiles"]
    with pytest.raises(MetaboliteValidationError, match="Duplicate canonical SMILES"):
        validate_metabolites_config(bad)


def test_wrong_panel_counts_raises() -> None:
    with CONFIG_PATH.open("r", encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)
    bad = copy.deepcopy(cfg)
    bad["metabolites"].pop()
    with pytest.raises(MetaboliteValidationError, match="Expected 20 metabolites"):
        validate_metabolites_config(bad)
