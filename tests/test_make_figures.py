"""Unit tests for PIVOT-B publication figure generator (Figures 1-4 & Source Data CSVs)."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from src.downstream.make_figures import (
    OKABE_ITO,
    configure_publication_style,
    plot_figure1,
    plot_figure2,
    plot_figure3,
    plot_figure4,
)


def test_publication_style_and_palette() -> None:
    configure_publication_style()
    import matplotlib as mpl

    assert mpl.rcParams["pdf.fonttype"] == 42
    assert mpl.rcParams["svg.fonttype"] == "none"
    assert len(OKABE_ITO) >= 7


def test_plot_figure1_from_synthetic_source_data(tmp_path: Path) -> None:
    sd_dir = tmp_path / "source_data"
    fig_dir = tmp_path / "figures"
    sd_dir.mkdir()
    fig_dir.mkdir()

    pd.DataFrame(
        [
            {"tier": "Tier 1: Exact In-Dist", "count": 5, "examples": "IPA, LCA, DCA, L-Lactate, Spermidine"},
            {"tier": "Tier 2: Stereoisomer Trap", "count": 2, "examples": "isoalloLCA, UDCA"},
            {"tier": "Tier 3: Strict Zero-Shot", "count": 13, "examples": "Butyrate, Propionate, Acetate, Valerate, ILA, UroA"},
        ]
    ).to_csv(sd_dir / "fig1a_metabolite_leakage_audit.csv", index=False)

    rows_b = []
    for mode in ("mode_a_zero_shift", "mode_b_l1000", "mode_b_sciplex", "mode_b_tahoe"):
        rows_b.append(
            {
                "contrast_id": "GSE298547__HCT116_24h_entinostat",
                "mode": mode,
                "tier_group": "tier1_exact_in_dist",
                "tissue_group": "Gut epithelial/organoid",
                "sign_acc_top50": 0.81,
                "weighted_spearman": 0.55,
            }
        )
        rows_b.append(
            {
                "contrast_id": "GSE198478__T84_bile_acids",
                "mode": mode,
                "tier_group": "combinatorial",
                "tissue_group": "Gut epithelial/organoid",
                "sign_acc_top50": 0.54,
                "weighted_spearman": 0.15,
            }
        )
        for i in range(4):
            rows_b.append(
                {
                    "contrast_id": f"C{i}",
                    "mode": mode,
                    "tier_group": "tier3_strict_zero_shot",
                    "tissue_group": "Auxiliary hepatic MPS" if i == 3 else "Gut epithelial/organoid",
                    "sign_acc_top50": 0.47,
                    "weighted_spearman": -0.03,
                }
            )
    pd.DataFrame(rows_b).to_csv(sd_dir / "fig1b_per_contrast_performance.csv", index=False)

    pd.DataFrame(
        [
            {"mode": "mode_b_tahoe", "arm": "Target (Metabolite)", "sign_acc_top50": 0.470, "weighted_spearman": -0.030, "p_two_sided": np.nan},
            {"mode": "mode_b_tahoe", "arm": "Random SMILES", "sign_acc_top50": 0.485, "weighted_spearman": -0.015, "p_two_sided": 0.45},
            {"mode": "mode_b_tahoe", "arm": "Cell-Context-Null", "sign_acc_top50": 0.480, "weighted_spearman": -0.020, "p_two_sided": 0.60},
            {"mode": "mode_b_tahoe", "arm": "Mean Global (0-param)", "sign_acc_top50": 0.536, "weighted_spearman": 0.045, "p_two_sided": 0.72},
        ]
    ).to_csv(sd_dir / "fig1c_tier3_baseline_comparison.csv", index=False)

    out_paths = plot_figure1(sd_dir, fig_dir)
    for ext in ("pdf", "svg", "png"):
        assert (fig_dir / f"fig1_benchmark_zeroshot.{ext}").exists()
        assert (fig_dir / f"fig1_benchmark_zeroshot.{ext}").stat().st_size > 1000
    assert len(out_paths) == 3


def test_plot_figure2_3_4_from_synthetic_source_data(tmp_path: Path) -> None:
    sd_dir = tmp_path / "source_data"
    fig_dir = tmp_path / "figures"
    sd_dir.mkdir()
    fig_dir.mkdir()

    # Figure 2 source data
    pd.DataFrame(
        [
            {"contrast_label": "GSE200309 Butyrate 10mM", "compound_group": "Butyrate", "target_wspearman": 0.21, "vorinostat_wspearman": 0.68, "target_sa50": 0.63, "vorinostat_sa50": 0.89},
            {"contrast_label": "GSE200309 Propionate 10mM", "compound_group": "Propionate", "target_wspearman": -0.05, "vorinostat_wspearman": 0.40, "target_sa50": 0.46, "vorinostat_sa50": 0.68},
            {"contrast_label": "GSE200309 Acetate 1mM", "compound_group": "Acetate", "target_wspearman": -0.10, "vorinostat_wspearman": -0.20, "target_sa50": 0.42, "vorinostat_sa50": 0.40},
            {"contrast_label": "GSE228409 ILA", "compound_group": "ILA / UroA", "target_wspearman": -0.08, "vorinostat_wspearman": -0.19, "target_sa50": 0.45, "vorinostat_sa50": 0.41},
        ]
    ).to_csv(sd_dir / "fig2a_vorinostat_paradox.csv", index=False)

    pd.DataFrame(
        [
            {"contrast_short": "GSE200309\n(iPSC 24h)", "gene": g, "gt_stat": 15.0 if g in ("H1-0", "CDKN1A", "DHRS2") else -12.0, "vor_sign": 1 if g in ("H1-0", "CDKN1A", "DHRS2") else -1, "but_sign": -1 if g == "H1-0" else 0}
            for g in ("H1-0", "CDKN1A", "DHRS2", "MYC", "CCND1", "MKI67")
        ]
    ).to_csv(sd_dir / "fig2b_sentinel_genes.csv", index=False)

    pd.DataFrame(
        [
            {"panel_group": "temporal", "label": "EpOCs 1h vs 24h", "spearman_r": 0.003, "top200_sign_acc": 0.390},
            {"panel_group": "temporal", "label": "EpOCs 6h vs 24h", "spearman_r": 0.652, "top200_sign_acc": 0.975},
            {"panel_group": "rnaseq_concordance", "label": "EpOCs 24h vs GSE200309 10mM", "spearman_r": 0.55, "top200_sign_acc": 0.92},
            {"panel_group": "collision", "label": "HCT116 6h Acetate (Gate 1)", "spearman_r": -0.661, "top200_sign_acc": 0.127},
        ]
    ).to_csv(sd_dir / "fig2c_organoid_temporal_and_concordance.csv", index=False)

    # Figure 3 source data
    pd.DataFrame(
        [
            {"arm_short": "VV (Vor+Vor 5uM)", "arm_order": 0, "cohort": "GSE200309", "weighted_spearman": 0.68, "sign_acc_top50": 0.89, "jaccard_vs_vorinostat": 1.0, "jaccard_vs_butyrate": 0.04},
            {"arm_short": "VV (Vor+Vor 5uM)", "arm_order": 0, "cohort": "Caco2_16h", "weighted_spearman": 0.67, "sign_acc_top50": 0.93, "jaccard_vs_vorinostat": 1.0, "jaccard_vs_butyrate": 0.04},
            {"arm_short": "BV (But+Vor 5uM)", "arm_order": 1, "cohort": "GSE200309", "weighted_spearman": 0.68, "sign_acc_top50": 0.87, "jaccard_vs_vorinostat": 0.52, "jaccard_vs_butyrate": 0.04},
            {"arm_short": "VB (Vor+But 5uM)", "arm_order": 2, "cohort": "GSE200309", "weighted_spearman": 0.26, "sign_acc_top50": 0.65, "jaccard_vs_vorinostat": 0.04, "jaccard_vs_butyrate": 0.45},
            {"arm_short": "BB (But+But Gate1)", "arm_order": 3, "cohort": "GSE200309", "weighted_spearman": 0.20, "sign_acc_top50": 0.63, "jaccard_vs_vorinostat": 0.04, "jaccard_vs_butyrate": 1.0},
        ]
    ).to_csv(sd_dir / "fig3a_causal_2x2_and_probes.csv", index=False)

    pd.DataFrame(
        [
            {"label": "Entinostat 1uM", "group": "Tier 1: Entinostat (1 uM)", "kendall_w": 0.49, "weighted_spearman": 0.52},
            {"label": "Entinostat 5uM", "group": "Tier 1: Entinostat (5 uM)", "kendall_w": 0.58, "weighted_spearman": 0.55},
            {"label": "Caco2 Butyrate", "group": "Tier 3: Zero-Shot", "kendall_w": 0.82, "weighted_spearman": 0.19},
            {"label": "HCT116 6h Acetate", "group": "Tier 3: Zero-Shot", "kendall_w": 0.72, "weighted_spearman": -0.66},
        ]
    ).to_csv(sd_dir / "fig3b_kendall_w_calibration.csv", index=False)

    pd.DataFrame(
        [
            {"arm_short": "Vorinostat (VV)", "arm_order": 0, "cohort_group": "Caco2_16h", "prior_collapse_index": 0.259, "dn_ribosomal_fraction": 0.015},
            {"arm_short": "Butyrate (BB)", "arm_order": 1, "cohort_group": "Caco2_16h", "prior_collapse_index": 0.647, "dn_ribosomal_fraction": 0.509},
            {"arm_short": "Vorinostat (VV)", "arm_order": 0, "cohort_group": "GSE200309", "prior_collapse_index": 0.455, "dn_ribosomal_fraction": 0.002},
            {"arm_short": "Butyrate (BB)", "arm_order": 1, "cohort_group": "GSE200309", "prior_collapse_index": 0.181, "dn_ribosomal_fraction": 0.351},
        ]
    ).to_csv(sd_dir / "fig3c_prior_collapse_index.csv", index=False)

    # Figure 4 source data (with separated biochemical IC50 & cellular effective columns)
    df4 = pd.DataFrame(
        [
            {"compound_label": "Panobinostat (1 uM)", "compound_name": "Panobinostat", "eval_context": "GSE200309+Caco2", "training_corpora": "tahoe,l1000,sciplex3", "weighted_spearman": 0.730, "sign_acc_top50": 0.897, "gse200309_wspearman": 0.72, "caco2_wspearman": 0.74, "ecfp4_tanimoto_to_vorinostat": 0.190, "biochem_hdac1_ic50_uM_low": 0.002, "biochem_hdac1_ic50_uM_high": 0.005, "biochem_hdac1_ic50_uM_geom_mid": 0.00316, "cellular_effective_uM_low": 0.005, "cellular_effective_uM_high": 0.1, "hdac1_ic50_uM_low": 0.002, "hdac1_ic50_uM_high": 0.005, "hdac1_ic50_uM_midpoint": 0.00316, "potency_regime": "sub_uM_potent", "biochem_ic50_le_10uM": True, "cellular_effective_le_10uM": True, "active_at_le_10uM": True},
            {"compound_label": "Entinostat (1 uM)", "compound_name": "Entinostat", "eval_context": "HCT116_24h", "training_corpora": "l1000,sciplex3", "weighted_spearman": 0.518, "sign_acc_top50": 0.787, "gse200309_wspearman": np.nan, "caco2_wspearman": np.nan, "ecfp4_tanimoto_to_vorinostat": 0.188, "biochem_hdac1_ic50_uM_low": 0.2, "biochem_hdac1_ic50_uM_high": 0.51, "biochem_hdac1_ic50_uM_geom_mid": 0.319, "cellular_effective_uM_low": 0.5, "cellular_effective_uM_high": 5.0, "hdac1_ic50_uM_low": 0.2, "hdac1_ic50_uM_high": 0.51, "hdac1_ic50_uM_midpoint": 0.319, "potency_regime": "sub_uM_potent", "biochem_ic50_le_10uM": True, "cellular_effective_le_10uM": True, "active_at_le_10uM": True},
            {"compound_label": "Sodium Phenylbutyrate (1 mM)", "compound_name": "Sodium Phenylbutyrate", "eval_context": "GSE200309+Caco2", "training_corpora": "l1000,sciplex3", "weighted_spearman": 0.056, "sign_acc_top50": 0.557, "gse200309_wspearman": 0.05, "caco2_wspearman": 0.06, "ecfp4_tanimoto_to_vorinostat": 0.333, "biochem_hdac1_ic50_uM_low": 1210.0, "biochem_hdac1_ic50_uM_high": 1920.0, "biochem_hdac1_ic50_uM_geom_mid": 1524.2, "cellular_effective_uM_low": 1000.0, "cellular_effective_uM_high": 5000.0, "hdac1_ic50_uM_low": 1210.0, "hdac1_ic50_uM_high": 1920.0, "hdac1_ic50_uM_midpoint": 1524.2, "potency_regime": "mM_carboxylic_acid", "biochem_ic50_le_10uM": False, "cellular_effective_le_10uM": False, "active_at_le_10uM": False},
            {"compound_label": "Tacedinaline (5 uM)", "compound_name": "Tacedinaline", "eval_context": "GSE200309+Caco2", "training_corpora": "l1000,sciplex3", "weighted_spearman": -0.011, "sign_acc_top50": 0.487, "gse200309_wspearman": -0.02, "caco2_wspearman": 0.00, "ecfp4_tanimoto_to_vorinostat": 0.255, "biochem_hdac1_ic50_uM_low": 0.41, "biochem_hdac1_ic50_uM_high": 1.54, "biochem_hdac1_ic50_uM_geom_mid": 0.7946, "cellular_effective_uM_low": 5.0, "cellular_effective_uM_high": 25.0, "hdac1_ic50_uM_low": 0.41, "hdac1_ic50_uM_high": 1.54, "hdac1_ic50_uM_midpoint": 0.7946, "potency_regime": "borderline_uM_slow_binding", "biochem_ic50_le_10uM": True, "cellular_effective_le_10uM": False, "active_at_le_10uM": True},
        ]
    )
    df4.to_csv(sd_dir / "fig4a_hdaci_ladder_ranking.csv", index=False)
    df4.to_csv(sd_dir / "fig4b_tanimoto_vs_wspearman.csv", index=False)
    df4.to_csv(sd_dir / "fig4c_potency_regime_map.csv", index=False)

    plot_figure2(sd_dir, fig_dir)
    plot_figure3(sd_dir, fig_dir)
    plot_figure4(sd_dir, fig_dir)

    for stem in ("fig2_decoupling_organoid", "fig3_causal_2x2_prior_collapse", "fig4_hts_potency_ceiling"):
        for ext in ("pdf", "svg", "png"):
            p = fig_dir / f"{stem}.{ext}"
            assert p.exists() and p.stat().st_size > 1000

    # Verify SVG text contains explicit Figure 4A section headers and Figure 3C GSE200309 inversion note
    fig4_svg = (fig_dir / "fig4_hts_potency_ceiling.svg").read_text(encoding="utf-8")
    assert "Butyrate-Proxy Evaluation (GSE200309 + Caco-2)" in fig4_svg
    assert "Self-Drug Reference (HCT116 24h)" in fig4_svg
    fig3_svg = (fig_dir / "fig3_causal_2x2_prior_collapse.svg").read_text(encoding="utf-8")
    assert "GSE200309" in fig3_svg
    assert "inverted" in fig3_svg.lower()
