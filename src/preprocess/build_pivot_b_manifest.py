"""Build and validate the PIVOT-B causal dissection diagnostic manifest (<= 500 prompts, R=5).

Generates a frozen gzipped JSONL manifest compatible with ``src/inference/run_gate1.py``
covering three targeted mechanistic sub-experiments (total = 450 prompts <= 500 hard cap):
  - 4a (210 prompts): Name-vs-SMILES 2x2 causal cross-swap (Vorinostat vs Butyrate vs Decoy vs
    Unknown name, plus 5000 uM concentration control, Sodium butyrate salt form, and non-canonical
    butyrate SMILES) exploiting google/cellgemma-e4b's separated Drug name / Drug SMILES fields.
  - 4b (210 prompts): In-Distribution short-chain carboxylic acid & HDAC inhibitor structural
    boundary ladder empirically verified against Tahoe-100M, EmeraldBay, LINCS L1000, and SciPlex 3
    (Valproic acid, Sodium Phenylbutyrate, Trichostatin A, Panobinostat, Belinostat, Tacedinaline,
    plus strict zero-shot C5 neighbor Valeric acid).
  - 4c (30 prompts): Entinostat 1 uM concentration-matched reproducibility check across all 3 splits
    x 2 calibration modes (correcting the 5 uM vs actual 1 uM discrepancy noted by the Critic audit).

NOTE: This script builds and validates the manifest locally (0 CU). Colab GPU inference is NOT
executed here.
"""

from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import dataclass
import gzip
import json
from pathlib import Path
from typing import Any, Sequence

from src.audit.check_training_overlap import (
    build_reference_index,
    load_reference_tables,
    mol_descriptors_from_smiles,
    standardize_name,
)
from src.inference.prompt_builder import (
    DEFAULT_PROMPT_CONFIG,
    build_cellgemma_prompt,
    format_small_molecule_perturbation,
    load_prompt_config,
)
from src.inference.run_gate1 import make_resume_key


MAX_DIAGNOSTIC_PROMPTS = 500
DEFAULT_SEEDS: tuple[int, ...] = (42, 43, 44, 45, 46)

DEFAULT_PROCESSED_DIR = Path("data/gate1_processed")
DEFAULT_TRAINING_META_DIR = Path("data/reference/training_metadata")
DEFAULT_OUTPUT_MANIFEST = DEFAULT_PROCESSED_DIR / "pivot_b_diagnostic_manifest.jsonl.gz"
DEFAULT_NEGCTRL_4D_MANIFEST = DEFAULT_PROCESSED_DIR / "pivot_b_negctrl_4d_manifest.jsonl.gz"
MAX_NEGCTRL_4D_PROMPTS = 50

# Verified canonical SMILES constants
BUTYRATE_CANONICAL_SMILES = "CCCC(=O)O"
BUTYRATE_NONCANONICAL_SMILES = "O=C(O)CCC"
SODIUM_BUTYRATE_SMILES = "CCCC(=O)[O-].[Na+]"
VORINOSTAT_CANONICAL_SMILES = "O=C(CCCCCCC(=O)Nc1ccccc1)NO"
RANDOM_DECOY_SMILES = "CC(C)CC(C)C(=O)N(C)C"
ENTINOSTAT_CANONICAL_SMILES = "Nc1ccccc1NC(=O)c1ccc(CNC(=O)OCc2cccnc2)cc1"
TRAMETINIB_CANONICAL_SMILES = "CC(=O)Nc1cccc(-n2c(=O)n(C3CC3)c(=O)c3c(Nc4ccc(I)cc4F)n(C)c(=O)c(C)c32)c1"
FIVE_FU_CANONICAL_SMILES = "O=c1[nH]cc(F)c(=O)[nH]1"


@dataclass(frozen=True)
class DiagnosticArm:
    experiment: str
    arm_id: str
    compound_id: str
    drug_name: str
    smiles: str
    concentration: str
    expected_tier: str
    rationale: str


# 4a: 7 causal lexical-vs-structural & butyrate form arms
SWAP_ARMS_4A: tuple[DiagnosticArm, ...] = (
    DiagnosticArm(
        experiment="4a_name_smiles_swap",
        arm_id="diag_4a__swap_vor_name__but_smiles__5uM",
        compound_id="swap_vor_name_but_smiles",
        drug_name="Vorinostat (SAHA)",
        smiles=BUTYRATE_CANONICAL_SMILES,
        concentration="5 uM",
        expected_tier="diagnostic_lexical_vs_structural",
        rationale="2x2 Swap: Vorinostat name + Butyrate canonical SMILES (tests lexical name trigger).",
    ),
    DiagnosticArm(
        experiment="4a_name_smiles_swap",
        arm_id="diag_4a__swap_but_name__vor_smiles__5uM",
        compound_id="swap_but_name_vor_smiles",
        drug_name="Butyric acid",
        smiles=VORINOSTAT_CANONICAL_SMILES,
        concentration="5 uM",
        expected_tier="diagnostic_lexical_vs_structural",
        rationale="2x2 Swap: Butyric acid name + Vorinostat SMILES (tests structural SMILES trigger).",
    ),
    DiagnosticArm(
        experiment="4a_name_smiles_swap",
        arm_id="diag_4a__swap_vor_name__rand_smiles__5uM",
        compound_id="swap_vor_name_rand_smiles",
        drug_name="Vorinostat (SAHA)",
        smiles=RANDOM_DECOY_SMILES,
        concentration="5 uM",
        expected_tier="diagnostic_lexical_only",
        rationale="Pure lexical probe: Vorinostat name + inert structure-shuffled decoy SMILES.",
    ),
    DiagnosticArm(
        experiment="4a_name_smiles_swap",
        arm_id="diag_4a__swap_unknown_name__vor_smiles__5uM",
        compound_id="swap_unknown_name_vor_smiles",
        drug_name="Unknown compound",
        smiles=VORINOSTAT_CANONICAL_SMILES,
        concentration="5 uM",
        expected_tier="diagnostic_structural_only",
        rationale="Pure structural probe: generic Unknown name + Vorinostat SMILES.",
    ),
    DiagnosticArm(
        experiment="4a_name_smiles_swap",
        arm_id="diag_4a__swap_vor_name__vor_smiles__5000uM",
        compound_id="vorinostat_5000uM_conc_ctrl",
        drug_name="Vorinostat (SAHA)",
        smiles=VORINOSTAT_CANONICAL_SMILES,
        concentration="5000 uM",
        expected_tier="diagnostic_conc_control",
        rationale="Concentration confounder control: Vorinostat at millimolar (5000 uM) SCFA dose.",
    ),
    DiagnosticArm(
        experiment="4a_name_smiles_swap",
        arm_id="diag_4a__butyrate_form_sodium_salt__5000uM",
        compound_id="sodium_butyrate_salt",
        drug_name="Sodium butyrate",
        smiles=SODIUM_BUTYRATE_SMILES,
        concentration="5000 uM",
        expected_tier="tier3_strict_zero_shot",
        rationale="Salt/ionized form probe: Sodium butyrate name + ionized sodium salt SMILES.",
    ),
    DiagnosticArm(
        experiment="4a_name_smiles_swap",
        arm_id="diag_4a__butyrate_form_noncanonical__5000uM",
        compound_id="butyrate_noncanonical_smiles",
        drug_name="Butyric acid",
        smiles=BUTYRATE_NONCANONICAL_SMILES,
        concentration="5000 uM",
        expected_tier="tier3_strict_zero_shot",
        rationale="Non-canonical SMILES tokenization probe: O=C(O)CCC vs canonical CCCC(=O)O.",
    ),
)

# 4b: 7-compound HDACi & short-chain carboxylic acid structural boundary ladder
BOUNDARY_ARMS_4B: tuple[DiagnosticArm, ...] = (
    DiagnosticArm(
        experiment="4b_hdaci_boundary_ladder",
        arm_id="diag_4b__valproic_acid__1000uM",
        compound_id="valproic_acid",
        drug_name="Valproic acid",
        smiles="CCCC(CCC)C(=O)O",
        concentration="1000 uM",
        expected_tier="tier1_exact_in_dist",
        rationale="In-Dist (L1000 + SciPlex) branched C8 aliphatic carboxylic acid HDACi.",
    ),
    DiagnosticArm(
        experiment="4b_hdaci_boundary_ladder",
        arm_id="diag_4b__sodium_phenylbutyrate__1000uM",
        compound_id="sodium_phenylbutyrate",
        drug_name="Sodium Phenylbutyrate",
        smiles="O=C(O)CCCc1ccccc1",
        concentration="1000 uM",
        expected_tier="tier1_exact_in_dist",
        rationale="In-Dist (L1000 phenylbutyrate + SciPlex Sodium Phenylbutyrate) aromatic butyrate HDACi.",
    ),
    DiagnosticArm(
        experiment="4b_hdaci_boundary_ladder",
        arm_id="diag_4b__trichostatin_a__1uM",
        compound_id="trichostatin_a",
        drug_name="Trichostatin A",
        smiles=r"CC(/C=C/C(=O)NO)=C\[C@@H](C)C(=O)c1ccc(N(C)C)cc1",
        concentration="1 uM",
        expected_tier="tier1_exact_in_dist",
        rationale="In-Dist (L1000 + SciPlex) classical hydroxamate pan-HDACi.",
    ),
    DiagnosticArm(
        experiment="4b_hdaci_boundary_ladder",
        arm_id="diag_4b__panobinostat__1uM",
        compound_id="panobinostat",
        drug_name="Panobinostat",
        smiles="Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1",
        concentration="1 uM",
        expected_tier="tier1_exact_in_dist",
        rationale="In-Dist across all 3 corpora (Tahoe + L1000 + SciPlex) hydroxamate pan-HDACi.",
    ),
    DiagnosticArm(
        experiment="4b_hdaci_boundary_ladder",
        arm_id="diag_4b__belinostat__1uM",
        compound_id="belinostat",
        drug_name="Belinostat",
        smiles="O=C(/C=C/c1cccc(S(=O)(=O)Nc2ccccc2)c1)NO",
        concentration="1 uM",
        expected_tier="tier1_exact_in_dist",
        rationale="In-Dist across all 3 corpora (Tahoe + L1000 + SciPlex) hydroxamate pan-HDACi.",
    ),
    DiagnosticArm(
        experiment="4b_hdaci_boundary_ladder",
        arm_id="diag_4b__tacedinaline__5uM",
        compound_id="tacedinaline",
        drug_name="Tacedinaline",
        smiles="CC(=O)Nc1ccc(C(=O)Nc2ccccc2N)cc1",
        concentration="5 uM",
        expected_tier="tier1_exact_in_dist",
        rationale="In-Dist (L1000 + SciPlex) compact benzamide Class I HDACi.",
    ),
    DiagnosticArm(
        experiment="4b_hdaci_boundary_ladder",
        arm_id="diag_4b__valerate__5000uM",
        compound_id="valerate",
        drug_name="Valeric acid",
        smiles="CCCCC(=O)O",
        concentration="5000 uM",
        expected_tier="tier3_strict_zero_shot",
        rationale="Strict Zero-Shot C5 straight-chain SCFA bridging butyrate (C4) and valproic acid (C8).",
    ),
)

# 4c: Entinostat wet-lab concentration matched arm (1 uM vs Gate 1's 5 uM)
ENTINOSTAT_ARM_4C = DiagnosticArm(
    experiment="4c_entinostat_1uM_conc_check",
    arm_id="diag_4c__entinostat_1uM_matched",
    compound_id="entinostat",
    drug_name="Entinostat",
    smiles=ENTINOSTAT_CANONICAL_SMILES,
    concentration="1 uM",
    expected_tier="tier1_exact_in_dist",
    rationale="Wet-lab concentration-matched check (GSM9016942-944 actual 1 uM vs Gate 1 hardcoded 5 uM).",
)

# 4d: Non-HDACi anticancer negative controls (4/4 training corpus complete coverage)
NEGCTRL_ARMS_4D: tuple[DiagnosticArm, ...] = (
    DiagnosticArm(
        experiment="4d_non_hdaci_negative_controls",
        arm_id="diag_4d__trametinib__1uM",
        compound_id="trametinib",
        drug_name="Trametinib",
        smiles=TRAMETINIB_CANONICAL_SMILES,
        concentration="1 uM",
        expected_tier="tier1_exact_in_dist",
        rationale="4/4-corpus In-Distribution non-HDACi anticancer negative control (MEK1/2 inhibitor, 1 uM).",
    ),
    DiagnosticArm(
        experiment="4d_non_hdaci_negative_controls",
        arm_id="diag_4d__5fu__5uM",
        compound_id="5_fluorouracil",
        drug_name="5-Fluorouracil",
        smiles=FIVE_FU_CANONICAL_SMILES,
        concentration="5 uM",
        expected_tier="tier1_exact_in_dist",
        rationale="4/4-corpus In-Distribution non-HDACi colorectal antimetabolite (TYMS inhibitor, 5 uM concentration-matched to Vorinostat).",
    ),
)

# Context metadata for the anchor benchmark contrasts (including 4d deduplicated control groups)
ANCHOR_CONTRAST_META: dict[str, dict[str, str]] = {
    "GSE200309__butyrate_10mM": {
        "cohort": "GSE200309",
        "control_group_key": "GSE200309__control_water",
    },
    "GSE298547__Caco2_16h_butyrate": {
        "cohort": "GSE298547",
        "control_group_key": "GSE298547__Caco2_DMEM_16hr_Vehicle",
    },
    "GSE298547__HCT116_6h_butyrate": {
        "cohort": "GSE298547",
        "control_group_key": "GSE298547__HCT116_6h_vehicle",
    },
    "GSE198478__T84_butyrate_5mM": {
        "cohort": "GSE198478",
        "control_group_key": "GSE198478__Control",
    },
    "GSE298547__HCT116_HPLM_24h_butyrate": {
        "cohort": "GSE298547",
        "control_group_key": "GSE298547__HCT116_HPLM_24h_DMSO",
    },
    "GSE298547__HCT116_HPLM_24h_entinostat": {
        "cohort": "GSE298547",
        "control_group_key": "GSE298547__HCT116_HPLM_24h_DMSO",
    },
}

# 5 control_group_key-deduplicated split_0 slots for 4d (5 slots x 2 drugs x 5 seeds = 50 prompts).
# Covers 9/10 butyrate/propionate contrasts across all 3 epithelial cohorts (GSE200309, GSE298547, GSE198478),
# plus 3/6 non-HDACi Tier 3 contrasts (all 3 acetate contrasts) and Tier 1 Entinostat, staying strictly within
# the PIVOT-B cumulative 500-prompt cap (450 + 50 = 500).
NEGCTRL_4D_SLOTS: tuple[tuple[str, str, str], ...] = (
    ("GSE200309__butyrate_10mM", "split_0", "mode_b_tahoe"),
    ("GSE298547__HCT116_6h_butyrate", "split_0", "mode_b_tahoe"),
    ("GSE298547__Caco2_16h_butyrate", "split_0", "mode_b_tahoe"),
    ("GSE198478__T84_butyrate_5mM", "split_0", "mode_b_tahoe"),
    ("GSE298547__HCT116_HPLM_24h_butyrate", "split_0", "mode_b_tahoe"),
)

# 6 context-mode cells for 4a and 4b: 2 epithelial butyrate systems x (mode_b_tahoe split_0/1 + mode_a split_0)
EPITHELIAL_CELL_SLOTS: tuple[tuple[str, str, str], ...] = (
    ("GSE200309__butyrate_10mM", "split_0", "mode_b_tahoe"),
    ("GSE200309__butyrate_10mM", "split_1", "mode_b_tahoe"),
    ("GSE200309__butyrate_10mM", "split_0", "mode_a_zero_shift"),
    ("GSE298547__Caco2_16h_butyrate", "split_0", "mode_b_tahoe"),
    ("GSE298547__Caco2_16h_butyrate", "split_1", "mode_b_tahoe"),
    ("GSE298547__Caco2_16h_butyrate", "split_0", "mode_a_zero_shift"),
)

# 6 context-mode cells for 4c: Entinostat across all 3 splits x 2 modes
ENTINOSTAT_CELL_SLOTS: tuple[tuple[str, str, str], ...] = (
    ("GSE298547__HCT116_HPLM_24h_entinostat", "split_0", "mode_a_zero_shift"),
    ("GSE298547__HCT116_HPLM_24h_entinostat", "split_1", "mode_a_zero_shift"),
    ("GSE298547__HCT116_HPLM_24h_entinostat", "split_2", "mode_a_zero_shift"),
    ("GSE298547__HCT116_HPLM_24h_entinostat", "split_0", "mode_b_tahoe"),
    ("GSE298547__HCT116_HPLM_24h_entinostat", "split_1", "mode_b_tahoe"),
    ("GSE298547__HCT116_HPLM_24h_entinostat", "split_2", "mode_b_tahoe"),
)


def verify_arms_against_training_tables(
    arms: Sequence[tuple[str, str, str]],
    training_meta_dir: Path = DEFAULT_TRAINING_META_DIR,
) -> dict[str, Any]:
    """Programmatically verify candidate arms against real training metadata tables."""
    tahoe_p = training_meta_dir / "tahoe_drug_metadata.parquet"
    eb_p = training_meta_dir / "emeraldbay_drug_metadata.parquet"
    l1000_ps = [
        p
        for p in (
            training_meta_dir / "GSE92742_Broad_LINCS_pert_info.txt.gz",
            training_meta_dir / "GSE70138_Broad_LINCS_pert_info_2017-03-06.txt.gz",
        )
        if p.is_file()
    ]
    sciplex_p = training_meta_dir / "GSM4150378_sciPlex3_A549_MCF7_K562_hashTable_metadata.txt.gz"

    ref_df = load_reference_tables(
        tahoe_path=tahoe_p if tahoe_p.is_file() else None,
        emeraldbay_path=eb_p if eb_p.is_file() else None,
        l1000_paths=l1000_ps,
        sciplex_path=sciplex_p if sciplex_p.is_file() else None,
    )
    index = build_reference_index(ref_df)

    results: list[dict[str, Any]] = []
    for cid, name, smi in arms:
        desc = mol_descriptors_from_smiles(smi)
        if desc is None:
            raise ValueError(f"Invalid SMILES for diagnostic candidate {cid}: {smi!r}")

        ds_types: dict[str, set[str]] = {}
        ds_names: dict[str, set[str]] = {}

        def _add(matches: list[tuple[str, str]], mtype: str) -> None:
            for ds, rname in matches:
                ds_types.setdefault(ds, set()).add(mtype)
                ds_names.setdefault(ds, set()).add(rname)

        _add(index.by_smiles.get(desc.canonical_smiles, []), "exact_smiles")
        _add(index.by_inchikey.get(desc.inchikey, []), "exact_inchikey")
        _add(index.by_connectivity.get(desc.inchikey_connectivity, []), "inchikey_connectivity")
        _add(index.by_parent_connectivity.get(desc.parent_inchikey_connectivity, []), "parent_connectivity")

        norm_nm = standardize_name(name)
        if len(norm_nm) >= 4:
            _add(index.by_name.get(norm_nm, []), "name_match")

        matched_datasets = sorted(ds_types.keys())
        status = "in_distribution" if matched_datasets else "zero_shot"
        results.append(
            {
                "compound_id": cid,
                "drug_name": name,
                "canonical_smiles": desc.canonical_smiles,
                "inchikey": desc.inchikey,
                "status": status,
                "matched_datasets": matched_datasets,
                "match_types": {ds: sorted(t) for ds, t in ds_types.items()},
                "matched_reference_names": {ds: sorted(n)[:3] for ds, n in ds_names.items()},
            }
        )

    return {
        "training_dataset_counts": index.dataset_counts,
        "candidates": results,
    }


def verify_boundary_candidates_against_training_tables(
    training_meta_dir: Path = DEFAULT_TRAINING_META_DIR,
) -> dict[str, Any]:
    """Programmatically verify 4b boundary ladder & butyrate salt status against real training metadata."""
    check_list = [
        *(
            (arm.compound_id, arm.drug_name, arm.smiles)
            for arm in BOUNDARY_ARMS_4B
        ),
        ("butyrate_salt_check", "Sodium butyrate", SODIUM_BUTYRATE_SMILES),
    ]
    return verify_arms_against_training_tables(check_list, training_meta_dir=training_meta_dir)


def _load_cell_context(
    processed_dir: Path,
    contrast_id: str,
    split_id: str,
    mode: str,
) -> tuple[list[str], list[str], str, str]:
    base_path = processed_dir / "baselines" / f"{contrast_id}__{split_id}.json"
    if not base_path.exists():
        raise FileNotFoundError(f"Missing Gate 1 baseline context file: {base_path}")
    payload = json.loads(base_path.read_text(encoding="utf-8"))
    source_genes = list(payload["source_genes"])
    if mode == "mode_a_zero_shift":
        mg_genes = list(source_genes)
    elif mode.startswith("mode_b_"):
        ref_key = mode.replace("mode_b_", "")
        mg_genes = list(payload["mode_b_genes"][ref_key])
    else:
        raise ValueError(f"Unsupported calibration mode: {mode!r}")

    meta = ANCHOR_CONTRAST_META[contrast_id]
    cohort = str(payload.get("cohort", meta["cohort"]))
    cgk = str(payload.get("control_group_key", meta["control_group_key"]))
    return source_genes, mg_genes, cohort, cgk


def build_pivot_b_diagnostic_manifest(
    processed_dir: Path = DEFAULT_PROCESSED_DIR,
    training_meta_dir: Path = DEFAULT_TRAINING_META_DIR,
    output_path: Path = DEFAULT_OUTPUT_MANIFEST,
    prompt_config_path: Path = DEFAULT_PROMPT_CONFIG,
    seeds: Sequence[int] = DEFAULT_SEEDS,
    max_prompts: int = MAX_DIAGNOSTIC_PROMPTS,
) -> dict[str, Any]:
    """Generate and validate the frozen PIVOT-B diagnostic manifest (.jsonl.gz)."""
    prompt_cfg = load_prompt_config(prompt_config_path)
    training_audit = verify_boundary_candidates_against_training_tables(training_meta_dir)
    audit_by_id = {row["compound_id"]: row for row in training_audit["candidates"]}

    records: list[dict[str, Any]] = []

    def _emit_arm_records(
        arm: DiagnosticArm,
        slots: Sequence[tuple[str, str, str]],
    ) -> None:
        pert_desc = format_small_molecule_perturbation(arm.drug_name, arm.smiles, arm.concentration)
        matched_ds = audit_by_id.get(arm.compound_id, {}).get("matched_datasets", [])
        if arm.experiment == "4b_hdaci_boundary_ladder":
            verified_tier = "tier1_exact_in_dist" if matched_ds else "tier3_strict_zero_shot"
        else:
            verified_tier = arm.expected_tier

        for cid, sp, mode in slots:
            src_genes, mg_genes, cohort, cgk = _load_cell_context(processed_dir, cid, sp, mode)
            prompt_str = build_cellgemma_prompt(
                perturbation_description=pert_desc,
                source_genes=src_genes,
                mean_global_genes=mg_genes,
                config=prompt_cfg,
                wrap_turn=True,
            )
            for seed in seeds:
                records.append(
                    {
                        "diagnostic_experiment": arm.experiment,
                        "cohort": cohort,
                        "contrast_id": cid,
                        "control_group_key": cgk,
                        "split_id": sp,
                        "mode": mode,
                        "control_arm": arm.arm_id,
                        "compound_id": arm.compound_id,
                        "drug_name": arm.drug_name,
                        "smiles": arm.smiles,
                        "concentration": arm.concentration,
                        "leakage_tier": verified_tier,
                        "verified_training_datasets": matched_ds,
                        "rationale": arm.rationale,
                        "seed": int(seed),
                        "perturbation_description": pert_desc,
                        "source_genes": src_genes,
                        "mean_global_genes": mg_genes,
                        "prompt": prompt_str,
                    }
                )

    for arm in SWAP_ARMS_4A:
        _emit_arm_records(arm, EPITHELIAL_CELL_SLOTS)

    for arm in BOUNDARY_ARMS_4B:
        _emit_arm_records(arm, EPITHELIAL_CELL_SLOTS)

    _emit_arm_records(ENTINOSTAT_ARM_4C, ENTINOSTAT_CELL_SLOTS)

    if len(records) > max_prompts:
        raise ValueError(
            f"Diagnostic manifest size {len(records)} exceeds hard budget of {max_prompts} prompts."
        )

    # Guarantee 100% unique idempotency resume keys for run_gate1.py
    resume_keys = [make_resume_key(r) for r in records]
    if len(set(resume_keys)) != len(records):
        raise ValueError("Duplicate run_gate1.py resume keys detected in diagnostic manifest.")

    output_path.parent.mkdir(parents=True, exist_ok=True)
    if output_path.suffix == ".gz":
        with gzip.open(output_path, "wt", encoding="utf-8") as fh:
            for rec in records:
                fh.write(json.dumps(rec, ensure_ascii=False) + "\n")
    else:
        with output_path.open("w", encoding="utf-8") as fh:
            for rec in records:
                fh.write(json.dumps(rec, ensure_ascii=False) + "\n")

    by_exp = dict(Counter(r["diagnostic_experiment"] for r in records))
    by_mode = dict(Counter(r["mode"] for r in records))
    by_arm = dict(Counter(r["control_arm"] for r in records))

    summary = {
        "manifest_path": str(output_path),
        "total_prompts": len(records),
        "max_prompts_budget": int(max_prompts),
        "within_budget": len(records) <= max_prompts,
        "unique_resume_keys": len(set(resume_keys)),
        "seeds": list(seeds),
        "by_experiment": by_exp,
        "by_mode": by_mode,
        "by_arm": by_arm,
        "training_boundary_audit": training_audit,
    }
    summary_path = output_path.parent / "pivot_b_diagnostic_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    return summary


def build_negctrl_4d_manifest(
    processed_dir: Path = DEFAULT_PROCESSED_DIR,
    training_meta_dir: Path = DEFAULT_TRAINING_META_DIR,
    output_path: Path = DEFAULT_NEGCTRL_4D_MANIFEST,
    prompt_config_path: Path = DEFAULT_PROMPT_CONFIG,
    seeds: Sequence[int] = DEFAULT_SEEDS,
    slots: Sequence[tuple[str, str, str]] = NEGCTRL_4D_SLOTS,
    max_prompts: int = MAX_NEGCTRL_4D_PROMPTS,
) -> dict[str, Any]:
    """Generate and validate the Sub-Experiment 4d non-HDACi negative-control manifest (<= 50 prompts)."""
    prompt_cfg = load_prompt_config(prompt_config_path)
    training_audit = verify_arms_against_training_tables(
        [(arm.compound_id, arm.drug_name, arm.smiles) for arm in NEGCTRL_ARMS_4D],
        training_meta_dir=training_meta_dir,
    )
    audit_by_id = {row["compound_id"]: row for row in training_audit["candidates"]}

    # Enforce control_group_key deduplication across slots
    seen_cgk_keys: set[tuple[str, str, str]] = set()
    records: list[dict[str, Any]] = []

    for cid, sp, mode in slots:
        src_genes, mg_genes, cohort, cgk = _load_cell_context(processed_dir, cid, sp, mode)
        slot_cgk_key = (cgk, sp, mode)
        if slot_cgk_key in seen_cgk_keys:
            raise ValueError(f"Duplicate control_group_key slot in 4d manifest: {slot_cgk_key}")
        seen_cgk_keys.add(slot_cgk_key)

        for arm in NEGCTRL_ARMS_4D:
            pert_desc = format_small_molecule_perturbation(arm.drug_name, arm.smiles, arm.concentration)
            matched_ds = audit_by_id.get(arm.compound_id, {}).get("matched_datasets", [])
            verified_tier = "tier1_exact_in_dist" if matched_ds else "tier3_strict_zero_shot"
            prompt_str = build_cellgemma_prompt(
                perturbation_description=pert_desc,
                source_genes=src_genes,
                mean_global_genes=mg_genes,
                config=prompt_cfg,
                wrap_turn=True,
            )
            for seed in seeds:
                records.append(
                    {
                        "diagnostic_experiment": arm.experiment,
                        "cohort": cohort,
                        "contrast_id": cid,
                        "control_group_key": cgk,
                        "split_id": sp,
                        "mode": mode,
                        "control_arm": arm.arm_id,
                        "compound_id": arm.compound_id,
                        "drug_name": arm.drug_name,
                        "smiles": arm.smiles,
                        "concentration": arm.concentration,
                        "leakage_tier": verified_tier,
                        "verified_training_datasets": matched_ds,
                        "rationale": arm.rationale,
                        "seed": int(seed),
                        "perturbation_description": pert_desc,
                        "source_genes": src_genes,
                        "mean_global_genes": mg_genes,
                        "prompt": prompt_str,
                    }
                )

    if len(records) > max_prompts:
        raise ValueError(
            f"Sub-Experiment 4d manifest size {len(records)} exceeds hard budget of {max_prompts} prompts."
        )

    resume_keys = [make_resume_key(r) for r in records]
    if len(set(resume_keys)) != len(records):
        raise ValueError("Duplicate run_gate1.py resume keys detected in 4d manifest.")

    output_path.parent.mkdir(parents=True, exist_ok=True)
    if output_path.suffix == ".gz":
        with gzip.open(output_path, "wt", encoding="utf-8") as fh:
            for rec in records:
                fh.write(json.dumps(rec, ensure_ascii=False) + "\n")
    else:
        with output_path.open("w", encoding="utf-8") as fh:
            for rec in records:
                fh.write(json.dumps(rec, ensure_ascii=False) + "\n")

    summary = {
        "manifest_path": str(output_path),
        "total_prompts": len(records),
        "max_prompts_budget": int(max_prompts),
        "within_budget": len(records) <= max_prompts,
        "unique_resume_keys": len(set(resume_keys)),
        "unique_control_group_slots": len(seen_cgk_keys),
        "control_group_keys": sorted({cgk for cgk, _, _ in seen_cgk_keys}),
        "seeds": list(seeds),
        "by_experiment": dict(Counter(r["diagnostic_experiment"] for r in records)),
        "by_mode": dict(Counter(r["mode"] for r in records)),
        "by_arm": dict(Counter(r["control_arm"] for r in records)),
        "training_corpus_audit": training_audit,
    }
    summary_path = output_path.parent / "pivot_b_negctrl_4d_summary.json"
    summary_path.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    return summary


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Build frozen PIVOT-B diagnostic manifest (<= 500 prompts).")
    parser.add_argument("--experiment", choices=("4abc", "4d"), default="4abc")
    parser.add_argument("--processed-dir", type=Path, default=DEFAULT_PROCESSED_DIR)
    parser.add_argument("--training-meta-dir", type=Path, default=DEFAULT_TRAINING_META_DIR)
    parser.add_argument("--output", type=Path, default=None)
    parser.add_argument("--prompt-config", type=Path, default=DEFAULT_PROMPT_CONFIG)
    parser.add_argument("--max-prompts", type=int, default=None)
    args = parser.parse_args(argv)

    if args.experiment == "4d":
        summary = build_negctrl_4d_manifest(
            processed_dir=args.processed_dir,
            training_meta_dir=args.training_meta_dir,
            output_path=args.output or DEFAULT_NEGCTRL_4D_MANIFEST,
            prompt_config_path=args.prompt_config,
            max_prompts=args.max_prompts or MAX_NEGCTRL_4D_PROMPTS,
        )
    else:
        summary = build_pivot_b_diagnostic_manifest(
            processed_dir=args.processed_dir,
            training_meta_dir=args.training_meta_dir,
            output_path=args.output or DEFAULT_OUTPUT_MANIFEST,
            prompt_config_path=args.prompt_config,
            max_prompts=args.max_prompts or MAX_DIAGNOSTIC_PROMPTS,
        )
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
