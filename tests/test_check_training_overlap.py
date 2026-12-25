"""Unit tests for training-distribution overlap auditing (Tahoe/EmeraldBay/L1000/SciPlex)."""

from pathlib import Path
import pandas as pd

from src.audit.check_training_overlap import (
    ReferenceCompoundIndex,
    build_reference_index,
    evaluate_panel_overlap,
    mol_descriptors_from_smiles,
    standardize_name,
)


def test_mol_descriptors_salt_stripping_matches_free_acid() -> None:
    free = mol_descriptors_from_smiles("CCCC(=O)O")
    salt = mol_descriptors_from_smiles("[Na+].CCCC(=O)[O-]")
    assert free is not None and salt is not None
    # Unstripped InChIKey differs because of the sodium counterion
    assert free.inchikey_connectivity != salt.inchikey_connectivity
    # Salt-stripped parent connectivity block matches identically
    assert free.parent_inchikey_connectivity == salt.parent_inchikey_connectivity


def test_build_reference_index_and_match_modes() -> None:
    ref_df = pd.DataFrame(
        [
            {"dataset": "tahoe", "name": "Vorinostat", "smiles": "O=C(CCCCCCC(=O)Nc1ccccc1)NO"},
            {"dataset": "l1000", "name": "sodium-butyrate", "smiles": "[Na+].CCCC(=O)[O-]"},
            {"dataset": "sciplex", "name": "SomeOtherDrug", "smiles": "CCO"},
        ]
    )
    index: ReferenceCompoundIndex = build_reference_index(ref_df)

    panel = {
        "metabolites": [
            {"id": "butyrate", "name": "Butyric acid", "role": "metabolite", "smiles": "CCCC(=O)O"},
            {"id": "urolithin_a", "name": "Urolithin A", "role": "metabolite", "smiles": "O=c1oc2cc(O)ccc2c2ccc(O)cc12"},
        ],
        "controls": [
            {"id": "vorinostat", "name": "Vorinostat (SAHA)", "role": "control", "smiles": "O=C(CCCCCCC(=O)Nc1ccccc1)NO"},
            {"id": "cell_context_null", "name": "Cell-Context-Null", "role": "control", "control_type": "cell_context_null", "smiles": None},
        ],
    }

    results = evaluate_panel_overlap(panel, index)
    by_id = {r.entry_id: r for r in results}

    assert by_id["vorinostat"].status == "in_distribution"
    assert "tahoe" in by_id["vorinostat"].matched_datasets
    assert "exact_smiles" in by_id["vorinostat"].match_types["tahoe"]

    assert by_id["butyrate"].status == "in_distribution"
    assert "l1000" in by_id["butyrate"].matched_datasets
    assert "parent_connectivity" in by_id["butyrate"].match_types["l1000"]

    assert by_id["urolithin_a"].status == "zero_shot"
    assert by_id["urolithin_a"].matched_datasets == []

    assert by_id["cell_context_null"].status == "not_applicable"


def test_standardize_name() -> None:
    assert standardize_name("Vorinostat (SAHA)") == "vorinostat saha"
    assert standardize_name("3-Oxolithocholic acid") == "3 oxolithocholic acid"
