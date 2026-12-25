"""Unit tests for PIVOT-B Step B3 local 0-CU manuscript addons and verified numbers manifest."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from src.evaluation.build_manuscript_addons import (
    LADDER_PLUS_ENTINOSTAT_SPECS,
    audit_compound_training_presence,
    build_table_a_potency_regime,
    build_table_b_prior_collapse_and_2x2,
    compute_dose_matched_5uM_pairwise_table,
    compute_ecfp4_tanimoto,
    compute_prior_collapse_metrics,
    compute_stratified_2x2_table,
    generate_verified_numbers_manifest,
    is_ribosomal_protein_gene,
)


def test_ecfp4_tanimoto_identity_and_known_pair() -> None:
    vor = "O=C(CCCCCCC(=O)Nc1ccccc1)NO"
    pba = "O=C(O)CCCc1ccccc1"
    but = "CCCC(=O)O"
    assert compute_ecfp4_tanimoto(vor, vor) == pytest.approx(1.0)
    t_pba = compute_ecfp4_tanimoto(pba, vor)
    t_but = compute_ecfp4_tanimoto(but, vor)
    assert 0.25 < t_pba < 0.45
    assert t_pba > t_but > 0.0


def test_ribosomal_protein_gene_filter() -> None:
    assert is_ribosomal_protein_gene("RPS3")
    assert is_ribosomal_protein_gene("RPL7A")
    assert is_ribosomal_protein_gene("RPLP0")
    assert is_ribosomal_protein_gene("RPSA")
    assert not is_ribosomal_protein_gene("RPS6KA1")
    assert not is_ribosomal_protein_gene("GAPDH")
    assert not is_ribosomal_protein_gene("H1-0")


def test_ladder_specs_have_no_purged_pmids_and_separate_biochem_vs_cellular() -> None:
    purged_ids = ("18562149", "18076639", "PMC4548981", "29317660")
    for spec in LADDER_PLUS_ENTINOSTAT_SPECS:
        combined_src = f"{spec['biochem_ic50_source']} {spec['cellular_effective_source']}"
        for bad in purged_ids:
            assert bad not in combined_src, f"Purged erroneous ID {bad} found in {spec['compound_name']}"
        assert spec["biochem_ic50_le_10uM"] in (True, False, None)
        assert spec["cellular_effective_le_10uM"] in (True, False, None)
        if spec["compound_name"] == "Tacedinaline":
            assert spec["biochem_ic50_le_10uM"] is True
            assert spec["cellular_effective_le_10uM"] is False
            assert spec["biochem_hdac1_ic50_uM_low"] == pytest.approx(0.41)
            assert spec["biochem_hdac1_ic50_uM_high"] == pytest.approx(1.54)
            assert spec["cellular_effective_uM_low"] == pytest.approx(5.0)
            assert spec["cellular_effective_uM_high"] == pytest.approx(25.0)
        if spec["compound_name"] == "Butyric acid":
            assert spec["prompt_conc_uM_display"] == "5000/10000"


def test_compute_prior_collapse_metrics() -> None:
    source_genes = [f"G{i}" for i in range(1, 201)] + [f"LOW{i}" for i in range(1, 50)]
    source_genes[0] = "RPS3"
    source_genes[1] = "RPL4"
    source_genes[2] = "GAPDH"
    consensus_dn = ["RPS3", "RPL4", "GAPDH", "LOW1"]
    consensus_up = ["H1-0", "G50"]

    res = compute_prior_collapse_metrics(consensus_dn, consensus_up, source_genes)
    assert res["n_consensus_dn"] == 4
    assert res["n_consensus_up"] == 2
    assert res["dn_in_source_top200_count"] == 3
    assert res["prior_collapse_index"] == pytest.approx(0.75)
    assert res["dn_ribosomal_count"] == 2
    assert res["dn_ribosomal_fraction"] == pytest.approx(0.50)
    assert res["up_in_source_top200_fraction"] == pytest.approx(0.50)


def test_audit_compound_training_presence_synthetic() -> None:
    tahoe_df = pd.DataFrame(
        [
            {"drug": "Panobinostat", "canonical_smiles": "Cc1[nH]c2ccccc2c1CCNCc1ccc(C=CC(=O)NO)cc1"},
            {"drug": "Oleic acid", "canonical_smiles": "CCCCCCCC=CCCCCCCCC(=O)O"},
        ]
    )
    eb_df = pd.DataFrame([{"drug": "Erlotinib", "canonical-smiles": "COCCOc1cc2ncnc(Nc3cccc(C#C)c3)c2cc1OCCOC"}])
    l1000_92742_df = pd.DataFrame(
        [
            {
                "pert_id": "BRD-K81418486",
                "pert_iname": "vorinostat",
                "pert_type": "trt_cp",
                "is_touchstone": 1,
                "inchi_key_prefix": "WAEXFXRVDQXREF",
                "inchi_key": "WAEXFXRVDQXREF-UHFFFAOYSA-N",
                "canonical_smiles": "ONC(=O)CCCCCCC(=O)Nc1ccccc1",
            },
            {
                "pert_id": "BRD-K41260949",
                "pert_iname": "valproic-acid",
                "pert_type": "trt_cp",
                "is_touchstone": 1,
                "inchi_key_prefix": "NIJJYAXOARWZEE",
                "inchi_key": "NIJJYAXOARWZEE-UHFFFAOYSA-N",
                "canonical_smiles": "CCCC(CCC)C(=O)O",
            },
        ]
    )
    l1000_70138_df = pd.DataFrame(
        [
            {
                "pert_id": "BRD-K81418486",
                "pert_iname": "vorinostat",
                "pert_type": "trt_cp",
                "inchi_key": "WAEXFXRVDQXREF-UHFFFAOYSA-N",
                "canonical_smiles": "ONC(=O)CCCCCCC(=O)Nc1ccccc1",
            }
        ]
    )
    sciplex_df = pd.DataFrame(
        [
            {"name": "Sodium valproate", "SMILES": "CCCC(CCC)C(=O)[O-].[Na+]", "dose": 10000, "cell_type": "A549"},
            {"name": "Sodium valproate", "SMILES": "CCCC(CCC)C(=O)[O-].[Na+]", "dose": 1000, "cell_type": "MCF7"},
        ]
    )

    vor_audit = audit_compound_training_presence(
        compound_name="Vorinostat",
        smiles="O=C(CCCCCCC(=O)Nc1ccccc1)NO",
        tahoe_df=tahoe_df,
        emeraldbay_df=eb_df,
        l1000_92742_df=l1000_92742_df,
        l1000_70138_df=l1000_70138_df,
        sciplex_df=sciplex_df,
    )
    assert vor_audit["in_tahoe"] is False
    assert vor_audit["in_l1000_gse92742"] is True
    assert vor_audit["l1000_touchstone"] is True
    assert vor_audit["in_l1000_gse70138"] is True
    assert vor_audit["in_sciplex3"] is False
    assert vor_audit["max_training_conc_uM"] == pytest.approx(10.0)

    vpa_audit = audit_compound_training_presence(
        compound_name="Valproic acid",
        smiles="CCCC(CCC)C(=O)O",
        tahoe_df=tahoe_df,
        emeraldbay_df=eb_df,
        l1000_92742_df=l1000_92742_df,
        l1000_70138_df=l1000_70138_df,
        sciplex_df=sciplex_df,
    )
    assert vpa_audit["in_sciplex3"] is True
    assert vpa_audit["sciplex_n_wells"] == 2
    assert vpa_audit["max_training_conc_uM"] == pytest.approx(10.0)


def test_build_table_a_potency_regime_separated_columns_and_13_arms() -> None:
    ladder_rows = []
    for spec in LADDER_PLUS_ENTINOSTAT_SPECS:
        if spec["source_table"] == "ladder":
            ladder_rows.append(
                {
                    "control_arm": spec["control_arm"],
                    "display_name": spec["compound_name"],
                    "sign_acc_top50": 0.90 if spec["biochem_ic50_le_10uM"] is True else 0.55,
                    "weighted_spearman": 0.70 if spec["biochem_ic50_le_10uM"] is True else 0.05,
                    "kendall_w": 0.65,
                    "jaccard_vs_vorinostat": 0.30,
                    "jaccard_vs_butyrate": 0.05,
                }
            )
    ladder_df = pd.DataFrame(ladder_rows)
    ent_df = pd.DataFrame(
        [
            {"mode": "mode_a_zero_shift", "entinostat_1uM_sa50": 0.767, "entinostat_5uM_sa50": 0.807, "entinostat_1uM_wspearman": 0.478, "entinostat_5uM_wspearman": 0.517, "entinostat_1uM_kendall_w": 0.482, "entinostat_5uM_kendall_w": 0.546},
            {"mode": "mode_b_tahoe", "entinostat_1uM_sa50": 0.787, "entinostat_5uM_sa50": 0.820, "entinostat_1uM_wspearman": 0.518, "entinostat_5uM_wspearman": 0.570, "entinostat_1uM_kendall_w": 0.496, "entinostat_5uM_kendall_w": 0.613},
        ]
    )
    table_a = build_table_a_potency_regime(
        ladder_df=ladder_df,
        entinostat_df=ent_df,
        tahoe_df=pd.DataFrame(columns=["drug", "canonical_smiles"]),
        emeraldbay_df=pd.DataFrame(columns=["drug", "canonical-smiles"]),
        l1000_92742_df=pd.DataFrame(columns=["pert_id", "pert_iname", "pert_type", "is_touchstone", "inchi_key_prefix", "inchi_key", "canonical_smiles"]),
        l1000_70138_df=pd.DataFrame(columns=["pert_id", "pert_iname", "pert_type", "inchi_key", "canonical_smiles"]),
        sciplex_df=pd.DataFrame(columns=["name", "SMILES", "dose", "cell_type"]),
    )
    assert table_a["compound_name"].nunique() == 12
    assert len(table_a) == 13
    for col in (
        "prompt_conc_uM_display",
        "biochem_hdac1_ic50_uM_range",
        "biochem_hdac1_ic50_uM_low",
        "biochem_hdac1_ic50_uM_high",
        "biochem_hdac1_ic50_uM_geom_mid",
        "biochem_ic50_source",
        "cellular_effective_uM_range",
        "cellular_effective_uM_low",
        "cellular_effective_uM_high",
        "cellular_effective_source",
        "biochem_ic50_le_10uM",
        "cellular_effective_le_10uM",
        "in_training_corpus",
    ):
        assert col in table_a.columns
    tac = table_a[table_a["compound_name"] == "Tacedinaline"].iloc[0]
    assert bool(tac["biochem_ic50_le_10uM"]) is True
    assert bool(tac["cellular_effective_le_10uM"]) is False
    assert (table_a["biochem_ic50_source"].str.len() > 0).all()
    assert not table_a["ecfp4_tanimoto_to_vorinostat"].isna().any()


def test_compute_stratified_2x2_and_5uM_pairwise_exact_math() -> None:
    rows = []
    cells = [
        ("GSE200309__butyrate_10mM", "split_0", "mode_a_zero_shift"),
        ("GSE200309__butyrate_10mM", "split_0", "mode_b_tahoe"),
        ("GSE200309__butyrate_10mM", "split_1", "mode_b_tahoe"),
        ("GSE298547__Caco2_16h_butyrate", "split_0", "mode_a_zero_shift"),
        ("GSE298547__Caco2_16h_butyrate", "split_0", "mode_b_tahoe"),
        ("GSE298547__Caco2_16h_butyrate", "split_1", "mode_b_tahoe"),
    ]
    arm_vals = {
        "vorinostat_positive_control": (0.90, 0.70, 0.40, 0.60),
        "diag_4a__swap_vor_name__but_smiles__5uM": (0.60, 0.20, 0.00, 0.80),
        "diag_4a__swap_but_name__vor_smiles__5uM": (0.90, 0.70, 0.20, 0.60),
        "target": (0.60, 0.20, 0.00, 0.80),
        "diag_4a__swap_unknown_name__vor_smiles__5uM": (0.86, 0.62, 0.30, 0.58),
        "diag_4a__swap_vor_name__rand_smiles__5uM": (0.53, 0.08, 0.30, 0.56),
    }
    for contrast_id, split_id, mode in cells:
        for arm, (sa, wr, nes, kw) in arm_vals.items():
            rows.append(
                {
                    "contrast_id": contrast_id,
                    "split_id": split_id,
                    "mode": mode,
                    "control_arm": arm,
                    "sign_acc_top50": sa,
                    "weighted_spearman": wr,
                    "pathway_nes_spearman": nes,
                    "kendall_w": kw,
                }
            )
    df = pd.DataFrame(rows)
    out = compute_stratified_2x2_table(df)
    assert "smiles_share_incl_interaction" in out.columns
    pooled_sa = out[(out["slice"] == "pooled_6cells") & (out["metric"] == "sign_acc_top50")].iloc[0]
    assert pooled_sa["smiles_main_effect"] == pytest.approx(0.30)
    assert pooled_sa["name_main_effect"] == pytest.approx(0.0)
    assert pooled_sa["smiles_relative_share"] == pytest.approx(1.0)
    assert pooled_sa["smiles_share_incl_interaction"] == pytest.approx(1.0)
    pooled_nes = out[(out["slice"] == "pooled_6cells") & (out["metric"] == "pathway_nes_spearman")].iloc[0]
    # VV=0.40, VB=0.00, BV=0.20, BB=0.00 -> name=0.10, smiles=0.30, interaction=0.20
    assert pooled_nes["interaction"] == pytest.approx(0.20)
    assert pooled_nes["smiles_share_incl_interaction"] == pytest.approx(0.30 / (0.10 + 0.30 + 0.20))

    pw = compute_dose_matched_5uM_pairwise_table(df)
    p_wr = pw[(pw["slice"] == "pooled_6cells") & (pw["metric"] == "weighted_spearman")].iloc[0]
    assert p_wr["vv_minus_vb"] == pytest.approx(0.50)
    assert p_wr["vv_minus_bv"] == pytest.approx(0.00)
    assert p_wr["unk_vor_minus_vor_decoy"] == pytest.approx(0.54)


def test_build_table_b_combines_sections() -> None:
    s2x2 = pd.DataFrame([{"slice": "pooled_6cells", "metric": "sign_acc_top50", "smiles_main_effect": 0.287}])
    pc = pd.DataFrame([{"contrast_id": "GSE200309__butyrate_10mM", "control_arm": "target", "prior_collapse_index": 0.65}])
    combined = build_table_b_prior_collapse_and_2x2(s2x2, pc)
    assert set(combined["section"]) == {"stratified_2x2", "prior_collapse"}
    assert len(combined) == 2


def test_generate_verified_numbers_manifest_writes_expanded_markdown(tmp_path: Path) -> None:
    out_md = tmp_path / "MANUSCRIPT_VERIFIED_NUMBERS.md"
    summary_payload = {
        "gate1_n_records": 2060,
        "pivot_b_n_records": 450,
        "total_n_records": 2510,
        "n_cohorts_rnaseq": 6,
        "n_contrasts_total": 21,
        "n_contrasts_gut": 19,
        "n_contrasts_hepatic_mps": 2,
        "n_splits": 58,
        "gse123553_n_arrays": 95,
        "tier_metrics": pd.DataFrame(
            [
                {"mode": "mode_b_tahoe", "tier_group": "tier2_stereoisomer_neighbor", "n_contrasts": 0, "sign_acc_top50_mean": np.nan, "weighted_spearman_mean": np.nan, "kendall_w_mean": np.nan},
                {"mode": "mode_b_tahoe", "tier_group": "tier3_strict_zero_shot", "n_contrasts": 16, "sign_acc_top50_mean": 0.470, "weighted_spearman_mean": -0.040, "kendall_w_mean": 0.632},
            ]
        ),
        "baseline_comparisons": pd.DataFrame(
            [
                {"mode": "mode_b_tahoe", "baseline": "random_smiles_control", "metric": "sign_acc_top50", "target_mean": 0.470, "baseline_mean": 0.445, "p_value_two_sided": 0.3929},
                {"mode": "mode_b_tahoe", "baseline": "random_smiles_control", "metric": "weighted_spearman", "target_mean": -0.040, "baseline_mean": -0.061, "p_value_two_sided": 0.6781},
            ]
        ),
        "vorinostat_paradox": {"scfa_n": 10, "vor_wins": 10, "but_n": 7, "prop_n": 3, "but_target_sa50": 0.524, "but_target_wr": 0.059, "but_vor_sa50": 0.754, "but_vor_wr": 0.501, "prop_target_sa50": 0.460, "prop_target_wr": -0.075, "prop_vor_sa50": 0.656, "prop_vor_wr": 0.355, "tier3_simultaneous_wins": 0},
        "stratified_2x2": pd.DataFrame([{"slice": "pooled_6cells", "metric": "weighted_spearman", "vv": 0.677, "vb": 0.214, "bv": 0.684, "bb": 0.193, "name_main_effect": 0.007, "smiles_main_effect": 0.477, "interaction": -0.029, "smiles_relative_share": 0.986, "smiles_share_incl_interaction": 0.930, "n_cells": 6, "n_independent_contrasts": 2}]),
        "dose_matched_5uM": pd.DataFrame([{"slice": "pooled_6cells", "metric": "weighted_spearman", "n_cells": 6, "n_independent_contrasts": 2, "vv_minus_vb": 0.463, "vv_minus_bv": -0.007, "unk_vor_minus_vor_decoy": 0.546}]),
        "prior_collapse_summary": pd.DataFrame([{"cohort_group": "GSE200309", "control_arm": "vorinostat_positive_control", "prior_collapse_index_mean": 0.455, "dn_ribosomal_fraction_mean": 0.002, "kendall_w_mean": 0.673}]),
        "table_a": pd.DataFrame([{"compound_name": "Vorinostat", "eval_context": "GSE200309+Caco2", "prompt_conc_uM": 5.0, "prompt_conc_uM_display": "5", "training_corpora": "l1000", "max_training_conc_uM": 10.0, "ecfp4_tanimoto_to_vorinostat": 1.0, "weighted_spearman": 0.677, "sign_acc_top50": 0.907, "biochem_hdac1_ic50_uM_range": "0.01-0.089", "cellular_effective_uM_range": "0.5-5.0", "biochem_ic50_le_10uM": True, "cellular_effective_le_10uM": True, "biochem_ic50_source": "PMID: 17868033; PMID: 20139990"}]),
        "tanimoto_vs_wspearman_rho": -0.200,
        "tanimoto_vs_wspearman_p": 0.606,
        "entinostat_df": pd.DataFrame([{"mode": "mode_b_tahoe", "entinostat_1uM_sa50": 0.787, "entinostat_5uM_sa50": 0.820, "entinostat_1uM_wspearman": 0.518, "entinostat_5uM_wspearman": 0.570, "entinostat_1uM_pathway_r": -0.105, "entinostat_5uM_pathway_r": 0.386, "entinostat_1uM_kendall_w": 0.482, "entinostat_5uM_kendall_w": 0.613, "jaccard_1uM_vs_5uM": 0.245}]),
        "gse123553_temporal": pd.DataFrame([{"cell_state": "EpOCs", "timepoint_a": "1h", "timepoint_b": "24h", "pearson_r": 0.003, "top200_sign_acc": 0.390}]),
        "gse123553_rnaseq_range": {"min_sign_acc": 0.545, "max_sign_acc": 0.945, "n_pairs": 16},
    }
    text = generate_verified_numbers_manifest(summary_payload, out_md)
    assert out_md.exists()
    assert "2,510" in text
    assert "10 / 10" in text
    assert "PMID: 17868033" in text
    assert "+0.470" not in text  # No plus sign prefix on unsigned accuracies
    assert "+nan" not in text
    assert "N/A (n=0)" in text
    assert "VV - VB" in text
