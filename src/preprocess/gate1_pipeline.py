"""Gate 1 preprocessing pipeline: HGNC mapping, Split-Control, Ground Truth DEGs, and frozen JSONL manifest."""

from __future__ import annotations

import argparse
from collections import defaultdict
from dataclasses import dataclass
import gzip
import json
import math
from pathlib import Path
import random
import re
from typing import Any
import warnings

import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
from scipy import special, stats
from statsmodels.stats.multitest import multipletests
import xlrd
import yaml

from src.inference.prompt_builder import (
    build_cellgemma_prompt,
    format_concentration,
    format_small_molecule_perturbation,
    load_prompt_config,
)


DEFAULT_BENCHMARKS_DIR = Path("data/gate1_benchmarks")
DEFAULT_REF_DIR = Path("data/reference")
DEFAULT_OUT_DIR = Path("data/gate1_processed")
DEFAULT_SEEDS = [42, 43, 44, 45, 46]
ENTINOSTAT_CANONICAL_SMILES = "Nc1ccccc1NC(=O)c1ccc(CNC(=O)OCc2cccnc2)cc1"


@dataclass(frozen=True)
class HgncReference:
    """Lookup tables for human protein-coding HGNC symbols."""

    protein_coding_symbols: set[str]
    ensembl_to_symbol: dict[str, str]
    prev_symbol_to_symbol: dict[str, str]
    entrez_to_symbol: dict[str, str]


@dataclass(frozen=True)
class ControlSplit:
    """Disjoint control sample split for Nicol et al. (2026) Split-Control protocol."""

    split_id: str
    c_in: list[str]
    c_eval: list[str]


@dataclass(frozen=True)
class ContrastSpec:
    """Declarative specification for one Gate 1 experimental contrast."""

    cohort: str
    contrast_id: str
    control_group_key: str
    control_cols: list[str]
    treated_cols: list[str]
    compound_id: str
    compound_name: str
    smiles: str
    concentration: str
    leakage_tier: str
    perturbation_description: str
    deg_method: str  # "pydeseq2" | "moderated_t"
    is_log_or_rpkm: bool
    benchmark_role: str
    batches: dict[str, str] | None = None


def load_hgnc_reference(path: Path) -> HgncReference:
    """Load official HGNC complete set filtered strictly to approved protein-coding genes."""
    df = pd.read_csv(path, sep="\t", low_memory=False)
    coding = df[(df["locus_group"] == "protein-coding gene") & (df["status"] == "Approved")].copy()

    symbols: set[str] = set()
    ens_map: dict[str, str] = {}
    entrez_map: dict[str, str] = {}
    prev_candidates: dict[str, set[str]] = defaultdict(set)

    for _, row in coding.iterrows():
        sym = str(row["symbol"]).strip().upper()
        if not sym or sym == "NAN":
            continue
        symbols.add(sym)

        ens = str(row.get("ensembl_gene_id", "")).strip()
        if ens and ens.lower() != "nan":
            ens_base = ens.split(".")[0].upper()
            ens_map[ens_base] = sym

        entrez = row.get("entrez_id")
        if pd.notna(entrez):
            try:
                entrez_str = str(int(float(entrez)))
                entrez_map[entrez_str] = sym
            except (ValueError, TypeError):
                pass

        prev_raw = str(row.get("prev_symbol", "")).strip()
        if prev_raw and prev_raw.lower() != "nan":
            for tok in re.split(r"[|,]", prev_raw):
                p = tok.strip().strip('"').upper()
                if p and p not in symbols:
                    prev_candidates[p].add(sym)

    # Keep only unambiguous 1-to-1 previous symbols
    prev_map = {p: next(iter(syms)) for p, syms in prev_candidates.items() if len(syms) == 1}
    return HgncReference(
        protein_coding_symbols=symbols,
        ensembl_to_symbol=ens_map,
        prev_symbol_to_symbol=prev_map,
        entrez_to_symbol=entrez_map,
    )


def map_and_filter_protein_coding(
    df: pd.DataFrame,
    id_type: str,
    hgnc: HgncReference,
    agg: str = "sum",
) -> pd.DataFrame:
    """Map gene identifiers to uppercase HGNC protein-coding symbols and aggregate duplicates."""
    if id_type not in ("ensembl", "symbol", "entrez_or_symbol"):
        raise ValueError(f"Unsupported id_type: {id_type!r}")
    if agg not in ("sum", "mean"):
        raise ValueError(f"Unsupported agg: {agg!r}")

    mapped_names: list[str | None] = []
    for raw_id in df.index:
        key = str(raw_id).strip()
        sym: str | None = None
        if id_type == "ensembl":
            base = key.split(".")[0].upper()
            sym = hgnc.ensembl_to_symbol.get(base)
        elif id_type == "symbol":
            up = key.upper()
            if up in hgnc.protein_coding_symbols:
                sym = up
            elif up in hgnc.prev_symbol_to_symbol:
                sym = hgnc.prev_symbol_to_symbol[up]
        elif id_type == "entrez_or_symbol":
            if isinstance(raw_id, tuple):
                entrez_raw, sym_raw = raw_id
                up = str(sym_raw).strip().upper()
                if up in hgnc.protein_coding_symbols:
                    sym = up
                elif up in hgnc.prev_symbol_to_symbol:
                    sym = hgnc.prev_symbol_to_symbol[up]
                else:
                    try:
                        sym = hgnc.entrez_to_symbol.get(str(int(float(entrez_raw))))
                    except (ValueError, TypeError):
                        sym = None
            else:
                up = key.upper()
                sym = up if up in hgnc.protein_coding_symbols else hgnc.prev_symbol_to_symbol.get(up)
        mapped_names.append(sym)

    keep_mask = [m is not None for m in mapped_names]
    sub = df.loc[keep_mask].copy()
    sub = sub.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    sub.index = pd.Index([m for m in mapped_names if m is not None], name="gene")

    if agg == "sum":
        return sub.groupby(level=0, sort=True).sum()
    return sub.groupby(level=0, sort=True).mean()


def generate_control_splits(
    control_samples: list[str],
    batches: dict[str, str] | None = None,
    n_balanced_splits: int = 2,
    seed: int = 42,
) -> list[ControlSplit]:
    """Create strict disjoint Split-Control partitions (C_in vs C_eval)."""
    n = len(control_samples)
    if n <= 2:
        return []

    if n == 3:
        splits: list[ControlSplit] = []
        for idx in range(3):
            c_in = [control_samples[idx]]
            c_eval = [control_samples[j] for j in range(3) if j != idx]
            assert set(c_in).isdisjoint(set(c_eval))
            splits.append(ControlSplit(split_id=f"split_{idx}", c_in=c_in, c_eval=c_eval))
        return splits

    # n >= 4: deterministic balanced (optionally batch-stratified) disjoint splits
    splits = []
    for s_idx in range(n_balanced_splits):
        rng = random.Random(seed + s_idx)
        if batches:
            by_batch: dict[str, list[str]] = defaultdict(list)
            for s in control_samples:
                by_batch[batches[s]].append(s)
            c_in: list[str] = []
            c_eval: list[str] = []
            for b_key in sorted(by_batch.keys()):
                items = list(by_batch[b_key])
                rng.shuffle(items)
                n_in_b = max(1, len(items) // 2) if len(items) >= 2 else len(items)
                if len(items) >= 2 and n_in_b >= len(items):
                    n_in_b = len(items) - 1
                c_in.extend(items[:n_in_b])
                c_eval.extend(items[n_in_b:])
        else:
            items = list(control_samples)
            rng.shuffle(items)
            n_in = len(items) // 2
            c_in = items[:n_in]
            c_eval = items[n_in:]

        assert c_in and c_eval
        assert set(c_in).isdisjoint(set(c_eval))
        splits.append(ControlSplit(split_id=f"split_{s_idx}", c_in=sorted(c_in), c_eval=sorted(c_eval)))
    return splits


def run_pydeseq2_deg(
    counts_df: pd.DataFrame,
    control_cols: list[str],
    treated_cols: list[str],
    batch_series: pd.Series | None = None,
    min_total_count: int = 10,
) -> pd.DataFrame:
    """Compute Ground Truth DEGs using PyDESeq2 negative binomial Wald test."""
    sample_cols = [*control_cols, *treated_cols]
    sub = counts_df.loc[:, sample_cols].copy()
    sub = np.rint(np.clip(sub.to_numpy(dtype=float), 0.0, None)).astype(int)
    sub_df = pd.DataFrame(sub, index=counts_df.index, columns=sample_cols)
    keep = sub_df.sum(axis=1) >= min_total_count
    sub_df = sub_df.loc[keep]

    meta = pd.DataFrame(
        {"condition": ["control"] * len(control_cols) + ["treated"] * len(treated_cols)},
        index=sample_cols,
    )

    use_batch = False
    if batch_series is not None:
        b_ctrl = set(batch_series.loc[control_cols].astype(str))
        b_trt = set(batch_series.loc[treated_cols].astype(str))
        if len(b_ctrl) >= 2 and b_ctrl == b_trt:
            meta["batch"] = batch_series.loc[sample_cols].astype(str)
            use_batch = True

    design = "~batch + condition" if use_batch else "~condition"
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        dds = DeseqDataSet(
            counts=sub_df.T,
            metadata=meta,
            design=design,
            refit_cooks=False,
            n_cpus=1,
            quiet=True,
        )
        dds.deseq2()
        ds = DeseqStats(
            dds,
            contrast=["condition", "treated", "control"],
            n_cpus=1,
            quiet=True,
        )
        ds.summary()

    res = ds.results_df.copy()
    res.index.name = "gene"
    res["padj"] = res["padj"].fillna(1.0)
    res["pvalue"] = res["pvalue"].fillna(1.0)
    res["stat"] = res["stat"].fillna(0.0)
    res["log2FoldChange"] = res["log2FoldChange"].fillna(0.0)
    res = res.sort_values(by=["padj", "pvalue"], ascending=[True, True])
    return res[["baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"]]


def _estimate_eb_prior_df(s2: np.ndarray, s0_trend: np.ndarray, df_resid: int) -> float:
    """Estimate empirical-Bayes prior degrees of freedom d0 (Smyth 2004 moments estimator)."""
    if df_resid <= 0 or len(s2) < 5:
        return 4.0
    z = np.log(np.maximum(s2, 1e-12)) - np.log(np.maximum(s0_trend, 1e-12))
    # Under scaled chi-square, Var(log s^2) = trigamma(df/2) + trigamma(d0/2)
    e_var = float(np.var(z, ddof=1)) - float(special.polygamma(1, df_resid / 2.0))
    if e_var <= 1e-4:
        return 100.0
    # Solve trigamma(d0/2) ~= e_var numerically by bisection on d0 in [0.5, 200.0]
    lo, hi = 0.5, 200.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if float(special.polygamma(1, mid / 2.0)) > e_var:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def run_moderated_ttest_deg(
    expr_df: pd.DataFrame,
    control_cols: list[str],
    treated_cols: list[str],
    log_transformed: bool = False,
) -> pd.DataFrame:
    """Empirical-Bayes moderated t-test with mean-variance trend (limma-trend equivalent)."""
    sample_cols = [*control_cols, *treated_cols]
    raw = expr_df.loc[:, sample_cols].to_numpy(dtype=float)
    mat = raw if log_transformed else np.log2(np.clip(raw, 0.0, None) + 1.0)

    keep = (np.max(mat, axis=1) > 0.0) & (np.std(mat, axis=1) > 1e-10)
    genes = expr_df.index[keep]
    mat = mat[keep]

    n_c = len(control_cols)
    n_t = len(treated_cols)
    df_resid = n_c + n_t - 2

    x_c = mat[:, :n_c]
    x_t = mat[:, n_c:]
    mean_c = np.mean(x_c, axis=1)
    mean_t = np.mean(x_t, axis=1)
    lfc = mean_t - mean_c
    ave_expr = np.mean(mat, axis=1)

    ss_c = np.sum((x_c - mean_c[:, None]) ** 2, axis=1)
    ss_t = np.sum((x_t - mean_t[:, None]) ** 2, axis=1)
    s2 = np.maximum((ss_c + ss_t) / max(df_resid, 1), 1e-8)

    # Mean-variance trend smoothing across intensity bins (limma-trend approximation)
    order = np.argsort(ave_expr)
    inv_order = np.argsort(order)
    log_s2_sorted = np.log(s2[order])
    win = max(21, min(201, len(log_s2_sorted) // 15 | 1))
    s0_sorted = (
        pd.Series(log_s2_sorted)
        .rolling(window=win, center=True, min_periods=1)
        .median()
        .to_numpy()
    )
    s0_trend = np.exp(s0_sorted[inv_order])
    d0 = _estimate_eb_prior_df(s2, s0_trend, df_resid)

    s2_post = (d0 * s0_trend + df_resid * s2) / (d0 + df_resid)
    se = np.sqrt(s2_post * (1.0 / n_c + 1.0 / n_t))
    t_stat = lfc / np.maximum(se, 1e-12)
    df_total = d0 + df_resid
    pvals = 2.0 * stats.t.sf(np.abs(t_stat), df=df_total)
    _, padj, _, _ = multipletests(pvals, method="fdr_bh")

    res = pd.DataFrame(
        {
            "baseMean": ave_expr,
            "log2FoldChange": lfc,
            "lfcSE": se,
            "stat": t_stat,
            "pvalue": pvals,
            "padj": padj,
        },
        index=pd.Index(genes, name="gene"),
    )
    return res.sort_values(by=["padj", "pvalue"], ascending=[True, True])


def _rank_nonzero_descending(vec: pd.Series, top_k: int = 1000) -> list[str]:
    nz = vec[vec > 0.0]
    if nz.empty:
        return []
    ordered = sorted(nz.items(), key=lambda kv: (-float(kv[1]), str(kv[0])))
    return [str(g) for g, _ in ordered[:top_k]]


def compute_source_and_baselines(
    c_in_df: pd.DataFrame,
    is_log_or_rpkm: bool = False,
    target_sum: float = 10000.0,
    top_k: int = 1000,
) -> tuple[pd.Series, list[str], dict[str, list[str]]]:
    """Compute CellGemma Source log1p vector, top-K gene list, and zero-parameter baselines from C_in."""
    vals = np.clip(c_in_df.to_numpy(dtype=float), 0.0, None)
    if is_log_or_rpkm:
        pooled = np.mean(vals, axis=1)
    else:
        pooled = np.sum(vals, axis=1)

    total = float(np.sum(pooled))
    safe_total = total if total > 0.0 else 1.0
    ctrl_log1p = pd.Series(np.log1p(pooled / safe_total * target_sum), index=c_in_df.index, dtype=float)
    source_genes = _rank_nonzero_descending(ctrl_log1p, top_k=top_k)

    # Zero-parameter baselines from C_in
    col_sums = np.sum(vals, axis=0)
    col_sums = np.where(col_sums > 0.0, col_sums, 1.0)
    per_sample_log1p = np.log1p((vals / col_sums[None, :]) * target_sum)
    mean_vec = pd.Series(np.mean(per_sample_log1p, axis=1), index=c_in_df.index, dtype=float)
    baseline_mean_rank = _rank_nonzero_descending(mean_vec, top_k=top_k)

    if c_in_df.shape[1] >= 2:
        var_vec = pd.Series(np.var(per_sample_log1p, axis=1, ddof=1), index=c_in_df.index, dtype=float)
        baseline_var_rank = _rank_nonzero_descending(var_vec, top_k=top_k)
    else:
        baseline_var_rank = list(baseline_mean_rank)

    baselines = {
        "baseline_mean_rank": baseline_mean_rank,
        "baseline_var_rank": baseline_var_rank,
    }
    return ctrl_log1p, source_genes, baselines


def build_mode_b_top_genes(
    ctrl_log1p: pd.Series,
    mean_delta_global: dict[str, float],
    top_k: int = 1000,
) -> list[str]:
    """Compute Mode B Mean Global prediction: max(0, ctrl + mean_delta_global) top-K genes."""
    deltas = pd.Series([float(mean_delta_global.get(str(g), 0.0)) for g in ctrl_log1p.index], index=ctrl_log1p.index)
    shifted = np.maximum(0.0, ctrl_log1p + deltas)
    return _rank_nonzero_descending(shifted, top_k=top_k)


def build_manifest_records(
    cohort: str,
    contrast_id: str,
    control_group_key: str,
    split_id: str,
    compound_id: str,
    compound_name: str,
    smiles: str,
    concentration: str,
    leakage_tier: str,
    perturbation_description: str,
    source_genes: list[str],
    mode_b_genes: dict[str, list[str]],
    seeds: list[int],
    include_shared_controls: bool,
    random_smiles_entry: dict[str, str],
    vorinostat_entry: dict[str, str],
    prompt_config: dict[str, Any] | None = None,
) -> list[dict[str, Any]]:
    """Build manifest JSONL prompt records across Mode A/B, controls, and seeds."""
    cfg = prompt_config if prompt_config is not None else load_prompt_config()
    modes: dict[str, list[str]] = {"mode_a_zero_shift": list(source_genes)}
    for ref_name, mg_genes in mode_b_genes.items():
        modes[f"mode_b_{ref_name}"] = list(mg_genes)

    records: list[dict[str, Any]] = []

    def _emit(
        arm: str,
        arm_compound_id: str,
        arm_pert_desc: str,
        arm_tier: str,
        mode_name: str,
        mg_genes: list[str],
        src_genes: list[str],
        seed: int,
    ) -> None:
        prompt = build_cellgemma_prompt(
            perturbation_description=arm_pert_desc,
            source_genes=src_genes,
            mean_global_genes=mg_genes,
            config=cfg,
            wrap_turn=True,
        )
        records.append(
            {
                "cohort": cohort,
                "contrast_id": contrast_id,
                "control_group_key": control_group_key,
                "split_id": split_id,
                "mode": mode_name,
                "control_arm": arm,
                "compound_id": arm_compound_id,
                "leakage_tier": arm_tier,
                "seed": int(seed),
                "perturbation_description": arm_pert_desc,
                "source_genes": list(src_genes),
                "mean_global_genes": list(mg_genes),
                "prompt": prompt,
            }
        )

    # 1. Target compound across all calibration modes (Mode A + Mode B tahoe/l1000/sciplex) × R=5
    for mode_name, mg_genes in modes.items():
        for seed in seeds:
            _emit(
                arm="target",
                arm_compound_id=compound_id,
                arm_pert_desc=perturbation_description,
                arm_tier=leakage_tier,
                mode_name=mode_name,
                mg_genes=mg_genes,
                src_genes=source_genes,
                seed=seed,
            )

    # 2. Shared controls (deduplicated per unique control_group_key × split_id)
    if include_shared_controls:
        ctrl_modes = ["mode_a_zero_shift"]
        if "mode_b_tahoe" in modes:
            ctrl_modes.append("mode_b_tahoe")

        rand_desc = format_small_molecule_perturbation(
            random_smiles_entry["name"],
            random_smiles_entry["smiles"],
            concentration,
        )
        vor_desc = format_small_molecule_perturbation(
            vorinostat_entry["name"],
            vorinostat_entry["smiles"],
            vorinostat_entry["concentration"],
        )

        for mode_name in ctrl_modes:
            mg_genes = modes[mode_name]
            for seed in seeds:
                # Random SMILES structure decoy
                _emit(
                    arm="random_smiles_control",
                    arm_compound_id="random_smiles_control",
                    arm_pert_desc=rand_desc,
                    arm_tier="control_decoy",
                    mode_name=mode_name,
                    mg_genes=mg_genes,
                    src_genes=source_genes,
                    seed=seed,
                )
                # Cell-Context-Null (shuffled Source gene order, tested against primary perturbation)
                shuffled_src = list(source_genes)
                random.Random(seed + 1000).shuffle(shuffled_src)
                _emit(
                    arm="cell_context_null",
                    arm_compound_id=f"{compound_id}__cell_context_null",
                    arm_pert_desc=perturbation_description,
                    arm_tier="control_context_null",
                    mode_name=mode_name,
                    mg_genes=mg_genes,
                    src_genes=shuffled_src,
                    seed=seed,
                )
                # Positive control Vorinostat (HDACi benchmark anchor)
                _emit(
                    arm="vorinostat_positive_control",
                    arm_compound_id="vorinostat",
                    arm_pert_desc=vor_desc,
                    arm_tier="control_positive_in_dist",
                    mode_name=mode_name,
                    mg_genes=mg_genes,
                    src_genes=source_genes,
                    seed=seed,
                )

    return records


# ---------------------------------------------------------------------------
# Dataset-specific loaders & Gate 1 contrast registry
# ---------------------------------------------------------------------------

def _load_metabolite_lookup(metabolites_yaml: Path) -> dict[str, dict[str, Any]]:
    with metabolites_yaml.open("r", encoding="utf-8") as fh:
        cfg = yaml.safe_load(fh)
    out: dict[str, dict[str, Any]] = {}
    for item in [*cfg.get("metabolites", []), *cfg.get("controls", [])]:
        out[str(item["id"])] = item
    return out


def _tier_from_overlap_status(status: str) -> str:
    s = status.lower()
    if s.startswith("zero_shot"):
        return "tier3_strict_zero_shot"
    return "tier1_exact_in_dist"


def _load_gse200309(benchmarks_dir: Path, hgnc: HgncReference, met: dict[str, Any]) -> tuple[pd.DataFrame, list[ContrastSpec]]:
    fp = benchmarks_dir / "GSE200309" / "GSE200309_TxImport.GeneLevel.counts.GEO.txt.gz"
    raw = pd.read_csv(fp, sep="\t").set_index("Unnamed: 0")
    raw.columns = [str(c) for c in raw.columns]
    df = map_and_filter_protein_coding(raw, id_type="ensembl", hgnc=hgnc, agg="sum")

    ctrl_cols = ["19", "20", "21"]
    arms = [
        ("butyrate_1mM", "butyrate", 1000.0, ["1", "2", "3"]),
        ("butyrate_10mM", "butyrate", 10000.0, ["4", "5", "6"]),
        ("acetate_1mM", "acetate", 1000.0, ["7", "8", "9"]),
        ("acetate_10mM", "acetate", 10000.0, ["10", "11", "12"]),
        ("propionate_1mM", "propionate", 1000.0, ["13", "14", "15"]),
        ("propionate_10mM", "propionate", 10000.0, ["16", "17", "18"]),
    ]
    specs: list[ContrastSpec] = []
    for cname, cid, conc_uM, tcols in arms:
        m = met[cid]
        conc_str = format_concentration(conc_uM)
        specs.append(
            ContrastSpec(
                cohort="GSE200309",
                contrast_id=f"GSE200309__{cname}",
                control_group_key="GSE200309__control_water",
                control_cols=ctrl_cols,
                treated_cols=tcols,
                compound_id=cid,
                compound_name=m["name"],
                smiles=m["smiles"],
                concentration=conc_str,
                leakage_tier=_tier_from_overlap_status(m["in_distribution_status"]),
                perturbation_description=format_small_molecule_perturbation(m["name"], m["smiles"], conc_str),
                deg_method="pydeseq2",
                is_log_or_rpkm=False,
                benchmark_role="primary_human_ipsc_epithelium",
            )
        )
    return df, specs


def _load_gse298547(benchmarks_dir: Path, hgnc: HgncReference, met: dict[str, Any]) -> list[tuple[pd.DataFrame, list[ContrastSpec]]]:
    d = benchmarks_dir / "GSE298547"
    out: list[tuple[pd.DataFrame, list[ContrastSpec]]] = []

    def _read_csv_mapped(fname: str) -> pd.DataFrame:
        raw = pd.read_csv(d / fname)
        raw.index = pd.MultiIndex.from_arrays([raw["ENTREZID"], raw["SYMBOL"]])
        raw = raw.drop(columns=["ENTREZID", "SYMBOL"])
        return map_and_filter_protein_coding(raw, id_type="entrez_or_symbol", hgnc=hgnc, agg="sum")

    # figS4: HCT116 & Caco2 butyrate
    df_s4 = _read_csv_mapped("GSE298547_RNAseq_HCT116_Caco2_butyrate_figS4_counts.csv.gz")
    but = met["butyrate"]
    specs_s4 = [
        ContrastSpec(
            cohort="GSE298547",
            contrast_id="GSE298547__HCT116_24h_butyrate",
            control_group_key="GSE298547__HCT116_DMEM_24hr_Vehicle",
            control_cols=["HCT116_DMEM_24hr_Vehicle_r1", "HCT116_DMEM_24hr_Vehicle_r2", "HCT116_DMEM_24hr_Vehicle_r3"],
            treated_cols=["HCT116_DMEM_24hr_Butyrate_r1", "HCT116_DMEM_24hr_Butyrate_r2", "HCT116_DMEM_24hr_Butyrate_r3"],
            compound_id="butyrate",
            compound_name=but["name"],
            smiles=but["smiles"],
            concentration="5000 uM",
            leakage_tier=_tier_from_overlap_status(but["in_distribution_status"]),
            perturbation_description=format_small_molecule_perturbation(but["name"], but["smiles"], "5000 uM"),
            deg_method="pydeseq2",
            is_log_or_rpkm=False,
            benchmark_role="primary_crc_epithelium",
        ),
        ContrastSpec(
            cohort="GSE298547",
            contrast_id="GSE298547__Caco2_16h_butyrate",
            control_group_key="GSE298547__Caco2_DMEM_16hr_Vehicle",
            control_cols=["Caco2_DMEM_16hr_Vehicle_r1", "Caco2_DMEM_16hr_Vehicle_r2", "Caco2_DMEM_16hr_Vehicle_r3"],
            treated_cols=["Caco2_DMEM_16hr_Butyrate_r1", "Caco2_DMEM_16hr_Butyrate_r2", "Caco2_DMEM_16hr_Butyrate_r3"],
            compound_id="butyrate",
            compound_name=but["name"],
            smiles=but["smiles"],
            concentration="5000 uM",
            leakage_tier=_tier_from_overlap_status(but["in_distribution_status"]),
            perturbation_description=format_small_molecule_perturbation(but["name"], but["smiles"], "5000 uM"),
            deg_method="pydeseq2",
            is_log_or_rpkm=False,
            benchmark_role="primary_caco2_epithelium",
        ),
    ]
    out.append((df_s4, specs_s4))

    # fig3: HCT116 6h single SCFAs
    df_f3 = _read_csv_mapped("GSE298547_RNAseq_HCT116_DMEM_6hr_SCFAs_fig3_counts.csv.gz")
    specs_f3: list[ContrastSpec] = []
    for prefix, cid in [("Propionate", "propionate"), ("Butyrate", "butyrate"), ("Acetate", "acetate")]:
        m = met[cid]
        specs_f3.append(
            ContrastSpec(
                cohort="GSE298547",
                contrast_id=f"GSE298547__HCT116_6h_{cid}",
                control_group_key="GSE298547__HCT116_6h_vehicle",
                control_cols=["vehicle_r1", "vehicle_r2", "vehicle_r3"],
                treated_cols=[f"{prefix}_r1", f"{prefix}_r2", f"{prefix}_r3"],
                compound_id=cid,
                compound_name=m["name"],
                smiles=m["smiles"],
                concentration="5000 uM",
                leakage_tier=_tier_from_overlap_status(m["in_distribution_status"]),
                perturbation_description=format_small_molecule_perturbation(m["name"], m["smiles"], "5000 uM"),
                deg_method="pydeseq2",
                is_log_or_rpkm=False,
                benchmark_role="primary_crc_scfa_specificity",
            )
        )
    out.append((df_f3, specs_f3))

    # fig4: HCT116 HPLM 24h Butyrate & Entinostat (HDACi positive control)
    df_f4 = _read_csv_mapped("GSE298547_RNAseq_HCT116_inhibitors_fig4_counts.csv.gz")
    specs_f4 = [
        ContrastSpec(
            cohort="GSE298547",
            contrast_id="GSE298547__HCT116_HPLM_24h_butyrate",
            control_group_key="GSE298547__HCT116_HPLM_24h_DMSO",
            control_cols=["HCT116_HPLM_24_hr_DMSO_r1", "HCT116_HPLM_24_hr_DMSO_r2", "HCT116_HPLM_24_hr_DMSO_r3"],
            treated_cols=[
                "HCT116_HPLM_24_hr_DMSO_Butyrate_r1",
                "HCT116_HPLM_24_hr_DMSO_Butyrate_r2",
                "HCT116_HPLM_24_hr_DMSO_Butyrate_r3",
            ],
            compound_id="butyrate",
            compound_name=but["name"],
            smiles=but["smiles"],
            concentration="5000 uM",
            leakage_tier=_tier_from_overlap_status(but["in_distribution_status"]),
            perturbation_description=format_small_molecule_perturbation(but["name"], but["smiles"], "5000 uM"),
            deg_method="pydeseq2",
            is_log_or_rpkm=False,
            benchmark_role="primary_crc_hdac_comparison",
        ),
        ContrastSpec(
            cohort="GSE298547",
            contrast_id="GSE298547__HCT116_HPLM_24h_entinostat",
            control_group_key="GSE298547__HCT116_HPLM_24h_DMSO",
            control_cols=["HCT116_HPLM_24_hr_DMSO_r1", "HCT116_HPLM_24_hr_DMSO_r2", "HCT116_HPLM_24_hr_DMSO_r3"],
            treated_cols=[
                "HCT116_HPLM_24_hr_Entinostat_r1",
                "HCT116_HPLM_24_hr_Entinostat_r2",
                "HCT116_HPLM_24_hr_Entinostat_r3",
            ],
            compound_id="entinostat",
            compound_name="Entinostat",
            smiles=ENTINOSTAT_CANONICAL_SMILES,
            concentration="5 uM",
            leakage_tier="tier1_exact_in_dist",
            perturbation_description=format_small_molecule_perturbation("Entinostat", ENTINOSTAT_CANONICAL_SMILES, "5 uM"),
            deg_method="pydeseq2",
            is_log_or_rpkm=False,
            benchmark_role="primary_positive_control_hdaci",
        ),
    ]
    out.append((df_f4, specs_f4))
    return out


def _load_gse198478(benchmarks_dir: Path, hgnc: HgncReference, met: dict[str, Any]) -> tuple[pd.DataFrame, list[ContrastSpec]]:
    fp = benchmarks_dir / "GSE198478" / "GSE198478_gene_id_featureCounts_copy.tsv.gz"
    raw = pd.read_csv(fp, sep="\t").set_index("gene").drop(columns=["length"])
    df = map_and_filter_protein_coding(raw, id_type="symbol", hgnc=hgnc, agg="sum")

    ctrl_cols = [f"Control_{i}_sorted" for i in range(1, 7)]
    but = met["butyrate"]
    ba_blocks = [
        format_small_molecule_perturbation(met[cid]["name"], met[cid]["smiles"], "50 uM")
        for cid in ("lca", "dca", "udca")
    ]
    combo_blocks = [
        format_small_molecule_perturbation(but["name"], but["smiles"], "5000 uM"),
        *ba_blocks,
    ]

    specs = [
        ContrastSpec(
            cohort="GSE198478",
            contrast_id="GSE198478__T84_butyrate_5mM",
            control_group_key="GSE198478__Control",
            control_cols=ctrl_cols,
            treated_cols=[f"Butyrate_{i}_sorted" for i in range(1, 7)],
            compound_id="butyrate",
            compound_name=but["name"],
            smiles=but["smiles"],
            concentration="5000 uM",
            leakage_tier=_tier_from_overlap_status(but["in_distribution_status"]),
            perturbation_description=format_small_molecule_perturbation(but["name"], but["smiles"], "5000 uM"),
            deg_method="pydeseq2",
            is_log_or_rpkm=False,
            benchmark_role="primary_t84_butyrate",
        ),
        ContrastSpec(
            cohort="GSE198478",
            contrast_id="GSE198478__T84_bile_acid_mix",
            control_group_key="GSE198478__Control",
            control_cols=ctrl_cols,
            treated_cols=[f"BileAcid_{i}_sorted" for i in range(1, 7)],
            compound_id="lca_dca_udca_mix",
            compound_name="LCA + DCA + UDCA",
            smiles=";".join(met[c]["smiles"] for c in ("lca", "dca", "udca")),
            concentration="50 uM each",
            leakage_tier="tier1_tier2_combinatorial",
            perturbation_description="\n".join(ba_blocks),
            deg_method="pydeseq2",
            is_log_or_rpkm=False,
            benchmark_role="combinatorial_bile_acid_benchmark",
        ),
        ContrastSpec(
            cohort="GSE198478",
            contrast_id="GSE198478__T84_butyrate_plus_bile_acids",
            control_group_key="GSE198478__Control",
            control_cols=ctrl_cols,
            treated_cols=[f"Combo_{i}_sorted" for i in range(1, 7)],
            compound_id="butyrate_lca_dca_udca_combo",
            compound_name="Butyrate + LCA + DCA + UDCA",
            smiles=";".join([but["smiles"], *(met[c]["smiles"] for c in ("lca", "dca", "udca"))]),
            concentration="5000 uM + 50 uM each",
            leakage_tier="combinatorial_mixed_tier",
            perturbation_description="\n".join(combo_blocks),
            deg_method="pydeseq2",
            is_log_or_rpkm=False,
            benchmark_role="combinatorial_scfa_bile_acid",
        ),
    ]
    return df, specs


def _load_gse312490(benchmarks_dir: Path, hgnc: HgncReference, met: dict[str, Any]) -> tuple[pd.DataFrame, list[ContrastSpec]]:
    fp = benchmarks_dir / "GSE312490" / "GSE312490_raw_counts_all_samples.txt.gz"
    raw = pd.read_csv(fp, sep="\t").set_index("Column1")
    df = map_and_filter_protein_coding(raw, id_type="symbol", hgnc=hgnc, agg="sum")

    batches = {c: ("Batch1" if "Batch1" in c else "Batch2") for c in df.columns}
    uro = met["urolithin_a"]
    uro_desc = format_small_molecule_perturbation(uro["name"], uro["smiles"], "100 uM")
    tier = _tier_from_overlap_status(uro["in_distribution_status"])

    wt_dmso = [c for c in df.columns if c.startswith("WT_DMSO_")]
    wt_uro = [c for c in df.columns if c.startswith("WT_UroA_")]
    nec_dmso = [c for c in df.columns if c.startswith("NEC_DMSO_")]
    nec_uro = [c for c in df.columns if c.startswith("NEC_UroA_")]

    specs = [
        ContrastSpec(
            cohort="GSE312490",
            contrast_id="GSE312490__enteroid_WT_urolithin_a",
            control_group_key="GSE312490__WT_DMSO",
            control_cols=wt_dmso,
            treated_cols=wt_uro,
            compound_id="urolithin_a",
            compound_name=uro["name"],
            smiles=uro["smiles"],
            concentration="100 uM",
            leakage_tier=tier,
            perturbation_description=uro_desc,
            deg_method="pydeseq2",
            is_log_or_rpkm=False,
            benchmark_role="primary_human_enteroid_uninflamed",
            batches={c: batches[c] for c in [*wt_dmso, *wt_uro]},
        ),
        ContrastSpec(
            cohort="GSE312490",
            contrast_id="GSE312490__enteroid_NEC_urolithin_a",
            control_group_key="GSE312490__NEC_DMSO",
            control_cols=nec_dmso,
            treated_cols=nec_uro,
            compound_id="urolithin_a",
            compound_name=uro["name"],
            smiles=uro["smiles"],
            concentration="100 uM",
            leakage_tier=tier,
            perturbation_description=uro_desc,
            deg_method="pydeseq2",
            is_log_or_rpkm=False,
            benchmark_role="primary_human_enteroid_inflamed",
            batches={c: batches[c] for c in [*nec_dmso, *nec_uro]},
        ),
    ]
    return df, specs


def _load_gse228409(benchmarks_dir: Path, hgnc: HgncReference, met: dict[str, Any]) -> tuple[pd.DataFrame, list[ContrastSpec]]:
    fp = benchmarks_dir / "GSE228409" / "GSE228409_IHL.xls.gz"
    with gzip.open(fp, "rb") as fh:
        wb = xlrd.open_workbook(file_contents=fh.read())
    raw = pd.read_excel(wb, sheet_name=wb.sheet_names()[0], engine="xlrd")
    sample_cols = ["ILA3", "ILA2", "ILA1", "pos3", "pos2", "pos1", "neg4", "neg2", "neg1"]
    sub = raw.set_index("Gene id")[sample_cols]
    df = map_and_filter_protein_coding(sub, id_type="ensembl", hgnc=hgnc, agg="mean")

    ila = met["ila"]
    conc = format_concentration(ila["physiological_conc_uM"])
    specs = [
        ContrastSpec(
            cohort="GSE228409",
            contrast_id="GSE228409__SW480_LPS_ila",
            control_group_key="GSE228409__LPS_pos",
            control_cols=["pos1", "pos2", "pos3"],
            treated_cols=["ILA1", "ILA2", "ILA3"],
            compound_id="ila",
            compound_name=ila["name"],
            smiles=ila["smiles"],
            concentration=conc,
            leakage_tier=_tier_from_overlap_status(ila["in_distribution_status"]),
            perturbation_description=format_small_molecule_perturbation(ila["name"], ila["smiles"], conc),
            deg_method="moderated_t",
            is_log_or_rpkm=True,
            benchmark_role="secondary_sw480_lps_indole",
        )
    ]
    return df, specs


def _load_gse135428(benchmarks_dir: Path, hgnc: HgncReference, met: dict[str, Any]) -> tuple[pd.DataFrame, list[ContrastSpec]]:
    fp = benchmarks_dir / "GSE135428" / "GSE135428_MPS_samples_RPKMs.txt.gz"
    raw = pd.read_csv(fp, sep="\t")
    drop_cols = ["GeneSymbol", "biotype", "Gene", "Transcript", "Length", "Effective_Length"]
    sub = raw.set_index("Gene")[ [c for c in raw.columns if c not in drop_cols] ]
    df = map_and_filter_protein_coding(sub, id_type="ensembl", hgnc=hgnc, agg="mean")

    scfa_blocks = [
        format_small_molecule_perturbation(met["acetate"]["name"], met["acetate"]["smiles"], "700 uM"),
        format_small_molecule_perturbation(met["propionate"]["name"], met["propionate"]["smiles"], "200 uM"),
        format_small_molecule_perturbation(met["butyrate"]["name"], met["butyrate"]["smiles"], "100 uM"),
    ]
    scfa_desc = "\n".join(scfa_blocks)
    scfa_smiles = ";".join(met[c]["smiles"] for c in ("acetate", "propionate", "butyrate"))

    specs = [
        ContrastSpec(
            cohort="GSE135428",
            contrast_id="GSE135428__LiverMPS_SCFA_no_tcell",
            control_group_key="GSE135428__LiverMPS_1L_ctrl",
            control_cols=["D18-192104_1L1_D4", "D18-192105_1L2_D4", "D18-192106_1L3_D4"],
            treated_cols=["D18-192110_2L1S_D4", "D18-192111_2L2S_D4", "D18-192112_2L3S_D4"],
            compound_id="scfa_1mM_mix",
            compound_name="SCFA mix (Acetate 700 uM + Propionate 200 uM + Butyrate 100 uM)",
            smiles=scfa_smiles,
            concentration="1000 uM total",
            leakage_tier="tier3_combinatorial_zero_shot",
            perturbation_description=scfa_desc,
            deg_method="moderated_t",
            is_log_or_rpkm=True,
            benchmark_role="secondary_cross_tissue_paradox_uninflamed",
        ),
        ContrastSpec(
            cohort="GSE135428",
            contrast_id="GSE135428__LiverMPS_SCFA_with_TregTh17",
            control_group_key="GSE135428__LiverMPS_3Ll_TregTh17",
            control_cols=["D18-192116_3L1l_D4", "D18-192117_3L2l_D4", "D18-192118_3L3l_D4"],
            treated_cols=["D18-192122_4L1Sl_D4", "D18-192123_4L2Sl_D4", "D18-192124_4L3Sl_D4"],
            compound_id="scfa_1mM_mix",
            compound_name="SCFA mix (Acetate 700 uM + Propionate 200 uM + Butyrate 100 uM)",
            smiles=scfa_smiles,
            concentration="1000 uM total",
            leakage_tier="tier3_combinatorial_zero_shot",
            perturbation_description=scfa_desc,
            deg_method="moderated_t",
            is_log_or_rpkm=True,
            benchmark_role="secondary_cross_tissue_paradox_tcell_inflamed",
        ),
    ]
    return df, specs


def run_gate1_pipeline(
    benchmarks_dir: Path = DEFAULT_BENCHMARKS_DIR,
    ref_dir: Path = DEFAULT_REF_DIR,
    out_dir: Path = DEFAULT_OUT_DIR,
    metabolites_yaml: Path = Path("configs/metabolites.yaml"),
    prompt_yaml: Path = Path("configs/cellgemma_prompt.yaml"),
    seeds: list[int] | None = None,
) -> dict[str, Any]:
    """Run full Gate 1 preprocessing, Split-Control DEG calculation, and manifest freezing."""
    seeds_list = seeds if seeds is not None else list(DEFAULT_SEEDS)
    hgnc = load_hgnc_reference(ref_dir / "hgnc_complete_set.txt")
    met = _load_metabolite_lookup(metabolites_yaml)
    prompt_cfg = load_prompt_config(prompt_yaml)

    mode_b_deltas: dict[str, dict[str, float]] = {}
    for ref_name in ("tahoe", "l1000", "sciplex"):
        raw_d = json.loads((ref_dir / f"{ref_name}_mean_delta_global.json").read_text(encoding="utf-8"))
        mode_b_deltas[ref_name] = {str(k).upper(): float(v) for k, v in raw_d.items()}

    out_dir.mkdir(parents=True, exist_ok=True)
    deg_dir = out_dir / "ground_truth_degs"
    base_dir = out_dir / "baselines"
    deg_dir.mkdir(parents=True, exist_ok=True)
    base_dir.mkdir(parents=True, exist_ok=True)

    dataset_bundles: list[tuple[pd.DataFrame, list[ContrastSpec]]] = [
        _load_gse200309(benchmarks_dir, hgnc, met),
        *_load_gse298547(benchmarks_dir, hgnc, met),
        _load_gse198478(benchmarks_dir, hgnc, met),
        _load_gse312490(benchmarks_dir, hgnc, met),
        _load_gse228409(benchmarks_dir, hgnc, met),
        _load_gse135428(benchmarks_dir, hgnc, met),
    ]

    rand_entry = {
        "name": met["random_smiles_control"]["name"],
        "smiles": met["random_smiles_control"]["smiles"],
    }
    vor_entry = {
        "name": met["vorinostat"]["name"],
        "smiles": met["vorinostat"]["smiles"],
        "concentration": format_concentration(met["vorinostat"]["physiological_conc_uM"]),
    }

    manifest_path = out_dir / "gate1_inference_manifest.jsonl"
    seen_control_splits: set[tuple[str, str]] = set()
    contrast_summaries: list[dict[str, Any]] = []
    tier_counts: dict[str, int] = defaultdict(int)
    arm_prompt_counts: dict[str, int] = defaultdict(int)
    mode_prompt_counts: dict[str, int] = defaultdict(int)
    total_prompts = 0

    with manifest_path.open("w", encoding="utf-8") as mf_fh:
        for expr_df, specs in dataset_bundles:
            for spec in specs:
                splits = generate_control_splits(
                    spec.control_cols,
                    batches=spec.batches,
                    n_balanced_splits=2,
                    seed=42,
                )
                if not splits:
                    continue

                tier_counts[spec.leakage_tier] += 1
                batch_series = pd.Series(spec.batches) if spec.batches else None
                split_deg_stats: list[dict[str, Any]] = []

                for sp in splits:
                    assert set(sp.c_in).isdisjoint(set(sp.c_eval))
                    if spec.deg_method == "pydeseq2":
                        deg_df = run_pydeseq2_deg(
                            expr_df,
                            control_cols=sp.c_eval,
                            treated_cols=spec.treated_cols,
                            batch_series=batch_series,
                        )
                    else:
                        deg_df = run_moderated_ttest_deg(
                            expr_df,
                            control_cols=sp.c_eval,
                            treated_cols=spec.treated_cols,
                            log_transformed=False,
                        )

                    deg_path = deg_dir / f"{spec.contrast_id}__{sp.split_id}.parquet"
                    deg_df.to_parquet(deg_path)
                    n_sig = int((deg_df["padj"] < 0.05).sum())

                    ctrl_log1p, source_genes, baselines = compute_source_and_baselines(
                        expr_df.loc[:, sp.c_in],
                        is_log_or_rpkm=spec.is_log_or_rpkm,
                    )
                    mode_b_genes = {
                        ref_name: build_mode_b_top_genes(ctrl_log1p, delta_map, top_k=1000)
                        for ref_name, delta_map in mode_b_deltas.items()
                    }

                    base_payload = {
                        "contrast_id": spec.contrast_id,
                        "split_id": sp.split_id,
                        "c_in": sp.c_in,
                        "c_eval": sp.c_eval,
                        "n_genes_mapped": int(len(expr_df)),
                        "source_genes": source_genes,
                        "mode_b_genes": mode_b_genes,
                        "baselines": baselines,
                    }
                    (base_dir / f"{spec.contrast_id}__{sp.split_id}.json").write_text(
                        json.dumps(base_payload, indent=2),
                        encoding="utf-8",
                    )

                    ctrl_key = (spec.control_group_key, sp.split_id)
                    include_controls = ctrl_key not in seen_control_splits
                    seen_control_splits.add(ctrl_key)

                    recs = build_manifest_records(
                        cohort=spec.cohort,
                        contrast_id=spec.contrast_id,
                        control_group_key=spec.control_group_key,
                        split_id=sp.split_id,
                        compound_id=spec.compound_id,
                        compound_name=spec.compound_name,
                        smiles=spec.smiles,
                        concentration=spec.concentration,
                        leakage_tier=spec.leakage_tier,
                        perturbation_description=spec.perturbation_description,
                        source_genes=source_genes,
                        mode_b_genes=mode_b_genes,
                        seeds=seeds_list,
                        include_shared_controls=include_controls,
                        random_smiles_entry=rand_entry,
                        vorinostat_entry=vor_entry,
                        prompt_config=prompt_cfg,
                    )
                    for rec in recs:
                        mf_fh.write(json.dumps(rec, ensure_ascii=False) + "\n")
                        arm_prompt_counts[rec["control_arm"]] += 1
                        mode_prompt_counts[rec["mode"]] += 1
                        total_prompts += 1

                    split_deg_stats.append(
                        {
                            "split_id": sp.split_id,
                            "n_c_in": len(sp.c_in),
                            "n_c_eval": len(sp.c_eval),
                            "n_treated": len(spec.treated_cols),
                            "n_deg_genes": int(len(deg_df)),
                            "n_sig_fdr05": n_sig,
                        }
                    )

                contrast_summaries.append(
                    {
                        "cohort": spec.cohort,
                        "contrast_id": spec.contrast_id,
                        "compound_id": spec.compound_id,
                        "leakage_tier": spec.leakage_tier,
                        "benchmark_role": spec.benchmark_role,
                        "deg_method": spec.deg_method,
                        "n_splits": len(splits),
                        "splits": split_deg_stats,
                    }
                )
                print(
                    f"[{spec.contrast_id}] splits={len(splits)} tier={spec.leakage_tier} "
                    f"sig_FDR<0.05={[s['n_sig_fdr05'] for s in split_deg_stats]}",
                    flush=True,
                )

    summary = {
        "out_dir": str(out_dir),
        "n_contrasts": len(contrast_summaries),
        "n_contrast_splits": sum(c["n_splits"] for c in contrast_summaries),
        "n_unique_control_splits": len(seen_control_splits),
        "seeds": seeds_list,
        "contrasts_by_tier": dict(tier_counts),
        "total_prompts": total_prompts,
        "prompts_by_control_arm": dict(arm_prompt_counts),
        "prompts_by_mode": dict(mode_prompt_counts),
        "estimated_gpu_hours": {
            "L4_seq_est_3sec_per_prompt": round(total_prompts * 3.0 / 3600.0, 2),
            "A100_batched_est_1sec_per_prompt": round(total_prompts * 1.0 / 3600.0, 2),
        },
        "excluded_ineligible_contrasts": [
            {
                "cohort": "GSE135428",
                "contrast": "Tr/Th17+IFN/IL-12+SCFA vs Tr/Th17+IFN/IL-12",
                "reason": "n=1 per group (ineligible for Split-Control and differential testing)",
            }
        ],
        "auxiliary_tracks": [
            {
                "cohort": "GSE123553",
                "format": "Affymetrix CEL (RAW.tar, n=95)",
                "handling": "Separate auxiliary microarray / butyrate-module calibration track; excluded from primary RNA-seq JSONL",
            }
        ],
        "contrasts": contrast_summaries,
    }
    (out_dir / "manifest_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False),
        encoding="utf-8",
    )
    print(
        f"GATE1 PREPROCESS COMPLETE: {summary['n_contrasts']} contrasts, "
        f"{summary['n_contrast_splits']} contrast-splits, {total_prompts} total prompts -> {manifest_path}",
        flush=True,
    )
    return summary


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Run Gate 1 preprocessing, Split-Control DEGs, and manifest build.")
    parser.add_argument("--benchmarks-dir", type=Path, default=DEFAULT_BENCHMARKS_DIR)
    parser.add_argument("--ref-dir", type=Path, default=DEFAULT_REF_DIR)
    parser.add_argument("--out-dir", type=Path, default=DEFAULT_OUT_DIR)
    args = parser.parse_args(argv)
    run_gate1_pipeline(
        benchmarks_dir=args.benchmarks_dir,
        ref_dir=args.ref_dir,
        out_dir=args.out_dir,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
