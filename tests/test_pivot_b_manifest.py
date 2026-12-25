"""Unit tests for PIVOT-B diagnostic manifest generator (<= 500 prompts, R=5)."""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import pytest

from src.inference.run_gate1 import iter_manifest_records, make_resume_key
from src.preprocess.build_pivot_b_manifest import (
    MAX_DIAGNOSTIC_PROMPTS,
    MAX_NEGCTRL_4D_PROMPTS,
    build_negctrl_4d_manifest,
    build_pivot_b_diagnostic_manifest,
    verify_boundary_candidates_against_training_tables,
)


def _create_synthetic_processed_dir(tmp_path: Path) -> tuple[Path, Path]:
    proc_dir = tmp_path / "gate1_processed"
    base_dir = proc_dir / "baselines"
    base_dir.mkdir(parents=True, exist_ok=True)

    src_genes = [f"GENE{i}" for i in range(50)]
    mg_genes = [f"GENE{i}" for i in range(49, -1, -1)]

    specs = [
        ("GSE200309__butyrate_10mM", "GSE200309", "GSE200309__control_water", ["split_0", "split_1", "split_2"]),
        ("GSE298547__Caco2_16h_butyrate", "GSE298547", "GSE298547__Caco2_16h_vehicle", ["split_0", "split_1", "split_2"]),
        ("GSE298547__HCT116_HPLM_24h_entinostat", "GSE298547", "GSE298547__HCT116_HPLM_24h_DMSO", ["split_0", "split_1", "split_2"]),
    ]
    for cid, cohort, cgk, splits in specs:
        for sp in splits:
            payload = {
                "contrast_id": cid,
                "cohort": cohort,
                "control_group_key": cgk,
                "split_id": sp,
                "source_genes": src_genes,
                "mode_b_genes": {"tahoe": mg_genes},
            }
            (base_dir / f"{cid}__{sp}.json").write_text(json.dumps(payload), encoding="utf-8")

    # Miniature synthetic training metadata directory matching real loader schema
    meta_dir = tmp_path / "training_metadata"
    meta_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(
        [
            {"drug": "Panobinostat", "canonical_smiles": "Cc1[nH]c2ccccc2c1CCNCc1ccc(C=CC(=O)NO)cc1"},
            {"drug": "Belinostat", "canonical_smiles": "O=C(C=Cc1cccc(S(=O)(=O)Nc2ccccc2)c1)NO"},
        ]
    ).to_parquet(meta_dir / "tahoe_drug_metadata.parquet", index=False)
    pd.DataFrame(
        [{"drug": "DummyEB", "canonical_smiles": "CCO"}]
    ).to_parquet(meta_dir / "emeraldbay_drug_metadata.parquet", index=False)
    pd.DataFrame(
        [
            {"pert_type": "trt_cp", "pert_iname": "valproic-acid", "canonical_smiles": "CCCC(CCC)C(=O)O", "inchi_key": ""},
            {"pert_type": "trt_cp", "pert_iname": "phenylbutyrate", "canonical_smiles": "O=C(O)CCCc1ccccc1", "inchi_key": ""},
            {"pert_type": "trt_cp", "pert_iname": "trichostatin-a", "canonical_smiles": "C[C@H](/C=C(\\C)/C=C/C(=O)NO)C(=O)c1ccc(N(C)C)cc1", "inchi_key": ""},
            {"pert_type": "trt_cp", "pert_iname": "panobinostat", "canonical_smiles": "Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1", "inchi_key": ""},
            {"pert_type": "trt_cp", "pert_iname": "belinostat", "canonical_smiles": "O=C(/C=C/c1cccc(S(=O)(=O)Nc2ccccc2)c1)NO", "inchi_key": ""},
            {"pert_type": "trt_cp", "pert_iname": "tacedinaline", "canonical_smiles": "CC(=O)Nc1ccc(C(=O)Nc2ccccc2N)cc1", "inchi_key": ""},
        ]
    ).to_csv(meta_dir / "GSE92742_Broad_LINCS_pert_info.txt.gz", sep="\t", index=False, compression="gzip")
    pd.DataFrame(
        [
            {"name": "Valproic acid sodium salt (Sodium valproate)", "SMILES": "[Na+].CCCC(CCC)C([O-])=O"},
            {"name": "Sodium Phenylbutyrate", "SMILES": "[Na]OC(=O)CCCC1=CC=CC=C1"},
        ]
    ).to_csv(meta_dir / "GSM4150378_sciPlex3_A549_MCF7_K562_hashTable_metadata.txt.gz", sep="\t", index=False, compression="gzip")

    return proc_dir, meta_dir


def test_verify_boundary_candidates_distinguishes_in_dist_vs_zero_shot(tmp_path: Path) -> None:
    _, meta_dir = _create_synthetic_processed_dir(tmp_path)
    audit = verify_boundary_candidates_against_training_tables(meta_dir)
    by_id = {row["compound_id"]: row for row in audit["candidates"]}

    assert by_id["valproic_acid"]["status"] == "in_distribution"
    assert "l1000" in by_id["valproic_acid"]["matched_datasets"]
    assert by_id["sodium_phenylbutyrate"]["status"] == "in_distribution"
    assert by_id["panobinostat"]["status"] == "in_distribution"
    assert by_id["valerate"]["status"] == "zero_shot"
    assert by_id["butyrate_salt_check"]["status"] == "zero_shot"


def test_build_pivot_b_manifest_budget_keys_swaps_and_prompt_format(tmp_path: Path) -> None:
    proc_dir, meta_dir = _create_synthetic_processed_dir(tmp_path)
    out_gz = proc_dir / "pivot_b_diagnostic_manifest.jsonl.gz"

    summary = build_pivot_b_diagnostic_manifest(
        processed_dir=proc_dir,
        training_meta_dir=meta_dir,
        output_path=out_gz,
        prompt_config_path=Path("configs/cellgemma_prompt.yaml"),
    )

    assert out_gz.exists()
    assert summary["total_prompts"] <= MAX_DIAGNOSTIC_PROMPTS
    assert summary["total_prompts"] == 450
    assert summary["by_experiment"]["4a_name_smiles_swap"] == 210
    assert summary["by_experiment"]["4b_hdaci_boundary_ladder"] == 210
    assert summary["by_experiment"]["4c_entinostat_1uM_conc_check"] == 30

    records = list(iter_manifest_records(out_gz))
    assert len(records) == 450

    # Unique run_gate1.py resume keys
    keys = [make_resume_key(r) for r in records]
    assert len(set(keys)) == len(records)

    # Every prompt follows exact official CellGemma format
    for rec in records:
        p = rec["prompt"]
        assert p.startswith("<bos><|turn>user\nExamine how the single-cell sample")
        assert p.endswith("\nTarget: <turn|>\n<|turn>model\n")
        assert "<|think|>" not in p
        assert "<|turn>system" not in p
        assert rec["seed"] in (42, 43, 44, 45, 46)

    # Verify exact 2x2 Name vs SMILES causal swap records
    swap_vor_but = [r for r in records if r["control_arm"] == "diag_4a__swap_vor_name__but_smiles__5uM"]
    assert len(swap_vor_but) == 30
    assert "Drug name: Vorinostat (SAHA)\nDrug SMILES: CCCC(=O)O\nConcentration: 5 uM" in swap_vor_but[0]["perturbation_description"]

    swap_but_vor = [r for r in records if r["control_arm"] == "diag_4a__swap_but_name__vor_smiles__5uM"]
    assert len(swap_but_vor) == 30
    assert "Drug name: Butyric acid\nDrug SMILES: O=C(CCCCCCC(=O)Nc1ccccc1)NO\nConcentration: 5 uM" in swap_but_vor[0]["perturbation_description"]

    # Verify 4c Entinostat 1 uM concentration-matched check across all 3 splits x 2 modes
    ent_1uM = [r for r in records if r["diagnostic_experiment"] == "4c_entinostat_1uM_conc_check"]
    assert len(ent_1uM) == 30
    assert {r["split_id"] for r in ent_1uM} == {"split_0", "split_1", "split_2"}
    assert {r["mode"] for r in ent_1uM} == {"mode_a_zero_shift", "mode_b_tahoe"}
    assert all("Concentration: 1 uM" in r["perturbation_description"] for r in ent_1uM)


def test_build_pivot_b_manifest_enforces_hard_prompt_ceiling(tmp_path: Path) -> None:
    proc_dir, meta_dir = _create_synthetic_processed_dir(tmp_path)
    with pytest.raises(ValueError, match="exceeds hard budget"):
        build_pivot_b_diagnostic_manifest(
            processed_dir=proc_dir,
            training_meta_dir=meta_dir,
            output_path=proc_dir / "too_big.jsonl.gz",
            prompt_config_path=Path("configs/cellgemma_prompt.yaml"),
            max_prompts=100,
        )


def test_build_negctrl_4d_manifest_deduplication_budget_and_arms(tmp_path: Path) -> None:
    proc_dir, meta_dir = _create_synthetic_processed_dir(tmp_path)
    base_dir = proc_dir / "baselines"
    src_genes = [f"GENE{i}" for i in range(50)]
    mg_genes = [f"GENE{i}" for i in range(49, -1, -1)]
    extra_specs = [
        ("GSE298547__HCT116_6h_butyrate", "GSE298547", "GSE298547__HCT116_6h_vehicle"),
        ("GSE198478__T84_butyrate_5mM", "GSE198478", "GSE198478__Control"),
        ("GSE298547__HCT116_HPLM_24h_butyrate", "GSE298547", "GSE298547__HCT116_HPLM_24h_DMSO"),
    ]
    for cid, cohort, cgk in extra_specs:
        payload = {
            "contrast_id": cid,
            "cohort": cohort,
            "control_group_key": cgk,
            "split_id": "split_0",
            "source_genes": src_genes,
            "mode_b_genes": {"tahoe": mg_genes},
        }
        (base_dir / f"{cid}__split_0.json").write_text(json.dumps(payload), encoding="utf-8")

    # Add Trametinib & 5-FU to synthetic tahoe table to verify training audit
    tahoe_p = meta_dir / "tahoe_drug_metadata.parquet"
    tahoe_df = pd.read_parquet(tahoe_p)
    tahoe_df = pd.concat(
        [
            tahoe_df,
            pd.DataFrame(
                [
                    {
                        "drug": "Trametinib",
                        "canonical_smiles": "CC(=O)Nc1cccc(-n2c(=O)n(C3CC3)c(=O)c3c(Nc4ccc(I)cc4F)n(C)c(=O)c(C)c32)c1",
                    },
                    {"drug": "5-Fluorouracil", "canonical_smiles": "O=c1[nH]cc(F)c(=O)[nH]1"},
                ]
            ),
        ],
        ignore_index=True,
    )
    tahoe_df.to_parquet(tahoe_p, index=False)

    out_gz = proc_dir / "pivot_b_negctrl_4d_manifest.jsonl.gz"
    summary = build_negctrl_4d_manifest(
        processed_dir=proc_dir,
        training_meta_dir=meta_dir,
        output_path=out_gz,
        prompt_config_path=Path("configs/cellgemma_prompt.yaml"),
    )

    assert out_gz.exists()
    assert summary["total_prompts"] == 50
    assert summary["total_prompts"] <= MAX_NEGCTRL_4D_PROMPTS
    assert summary["unique_control_group_slots"] == 5
    assert summary["by_arm"]["diag_4d__trametinib__1uM"] == 25
    assert summary["by_arm"]["diag_4d__5fu__5uM"] == 25

    records = list(iter_manifest_records(out_gz))
    assert len(records) == 50
    assert len({make_resume_key(r) for r in records}) == 50
    assert all(r["split_id"] == "split_0" and r["mode"] == "mode_b_tahoe" for r in records)
    assert all(r["leakage_tier"] == "tier1_exact_in_dist" for r in records)

    # Duplicate control_group_key slots must raise ValueError
    with pytest.raises(ValueError, match="Duplicate control_group_key"):
        build_negctrl_4d_manifest(
            processed_dir=proc_dir,
            training_meta_dir=meta_dir,
            output_path=proc_dir / "dup.jsonl.gz",
            prompt_config_path=Path("configs/cellgemma_prompt.yaml"),
            slots=(
                ("GSE200309__butyrate_10mM", "split_0", "mode_b_tahoe"),
                ("GSE200309__butyrate_10mM", "split_0", "mode_b_tahoe"),
            ),
        )
