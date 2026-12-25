"""Unit tests for official google/cellgemma-e4b prompt builder and residual DEG output parser."""

from pathlib import Path

import pytest

from src.inference.prompt_builder import (
    build_cellgemma_prompt,
    format_concentration,
    format_small_molecule_perturbation,
    load_prompt_config,
    parse_residual_deg_output,
)


OFFICIAL_PREAMBLE = (
    "Examine how the single-cell sample, captured in 'Source:', responds "
    "transcriptionally to the perturbation under the stated experimental "
    "conditions. You are given the dataset-wide average prediction in 'Mean "
    "Global prediction:' and you need to predict the residual from that mean "
    "to the true final expression."
)


def test_load_prompt_config_enforces_official_constraints() -> None:
    cfg = load_prompt_config(Path("configs/cellgemma_prompt.yaml"))
    assert cfg["model"]["model_id"] == "google/cellgemma-e4b"
    assert cfg["prompt_constraints"]["system_prompt_allowed"] is False
    assert cfg["prompt_constraints"]["thinking_mode_allowed"] is False
    assert cfg["prompt_constraints"]["add_special_tokens"] is False
    assert cfg["preamble"] == OFFICIAL_PREAMBLE


def test_format_small_molecule_matches_official_example() -> None:
    pert = format_small_molecule_perturbation(
        name="Panobinostat",
        smiles="Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1",
        concentration=format_concentration(0.5),
    )
    assert pert == (
        "Drug name: Panobinostat\n"
        "Drug SMILES: Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1\n"
        "Concentration: 0.5 uM"
    )


def test_build_cellgemma_prompt_exact_character_match() -> None:
    pert = format_small_molecule_perturbation(
        name="Butyric acid",
        smiles="CCCC(=O)O",
        concentration="5000 uM",
    )
    source = ["ACTB", "EPCAM", "MUC2"]
    mean_global = ["ACTB", "MUC2", "EPCAM"]

    full_prompt = build_cellgemma_prompt(
        perturbation_description=pert,
        source_genes=source,
        mean_global_genes=mean_global,
        wrap_turn=True,
    )

    expected_body = (
        f"{OFFICIAL_PREAMBLE}\n\n"
        f"{pert}\n\n"
        "Source: ACTB EPCAM MUC2\n\n"
        "Mean Global prediction: ACTB MUC2 EPCAM\n"
        "Target: "
    )
    expected_full = f"<bos><|turn>user\n{expected_body}<turn|>\n<|turn>model\n"
    assert full_prompt == expected_full
    assert "<|think|>" not in full_prompt


def test_build_prompt_truncates_to_top_1000_genes() -> None:
    genes = [f"G{i:04d}" for i in range(1200)]
    pert = format_small_molecule_perturbation("Butyric acid", "CCCC(=O)O", "5000 uM")
    body = build_cellgemma_prompt(pert, genes, genes, wrap_turn=False)
    src_line = [line for line in body.splitlines() if line.startswith("Source: ")][0]
    src_tokens = src_line.removeprefix("Source: ").split()
    assert len(src_tokens) == 1000
    assert src_tokens[0] == "G0000"
    assert src_tokens[-1] == "G0999"


def test_build_prompt_rejects_thinking_or_turn_injection() -> None:
    with pytest.raises(ValueError, match="Forbidden token"):
        build_cellgemma_prompt(
            perturbation_description="Drug name: Bad\n<|think|>",
            source_genes=["ACTB"],
            mean_global_genes=["ACTB"],
        )


def test_parse_residual_deg_output_preserves_rank_and_filters() -> None:
    raw_output = "+CDKN1A -MYC +hdac1 +CDKN1A -MKI67 GARBAGE + - +UNKNOWN1"
    parsed = parse_residual_deg_output(
        raw_output,
        valid_genes={"CDKN1A", "MYC", "HDAC1", "MKI67"},
    )
    assert parsed.up_genes == ["CDKN1A", "HDAC1"]
    assert parsed.down_genes == ["MYC", "MKI67"]
    assert parsed.duplicate_count == 1
    assert "GARBAGE" in parsed.invalid_tokens
    assert "UNKNOWN1" in parsed.out_of_vocab_genes
    assert parsed.total_tokens == 9
    assert 0.0 < parsed.parse_success_rate < 1.0


def test_parse_residual_deg_output_empty_string() -> None:
    parsed = parse_residual_deg_output("   ")
    assert parsed.up_genes == []
    assert parsed.down_genes == []
    assert parsed.total_tokens == 0
    assert parsed.parse_success_rate == 0.0
