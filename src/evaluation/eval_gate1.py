"""Gate 1 quantitative evaluation pipeline for CellGemma gut metabolite benchmarks.

Implements all five methodological reinforcement requirements from docs/RESEARCH_PLAN.md:
  1. Decoder-independent rank residual metrics (Top-K Sign Accuracy, Weighted Spearman,
     DE recovery AUROC/AUPRC, GSEA/module NES concordance, R=5 Jaccard / Kendall's W / consensus).
  2. Multi-baseline comparisons (Mean Global, Random SMILES, Cell-Context-Null,
     zero-parameter Mean/Variance expression rank baselines, positive controls Vorinostat/Entinostat)
     with paired permutation tests.
  3. Systema-style Off-Diagonal cross-compound specificity margin & MRR within shared cell systems.
  4. 3-tier leakage-aware stratification (Tier 1 Exact In-Dist, Tier 2 Stereoisomer Neighbor,
     Tier 3 Strict Zero-Shot, plus Combinatorial strictly separated).
  5. Stage-1 Active-Token gating diagnostic (exposing mean_delta_global inflation) and
     inflammatory context shift evaluation (GSE312490 WT vs NEC; GSE135428 auxiliary).

NOTE: This module outputs strictly factual metric tables and summaries. Final Gate 1
Go / Pivot / Switch judgment is intentionally excluded (reserved for independent Critic audit).
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from itertools import combinations
import json
import math
from pathlib import Path
from typing import Any, Sequence

import numpy as np
import pandas as pd
from scipy import stats


DEFAULT_PROCESSED_DIR = Path("data/gate1_processed")
DEFAULT_REF_DIR = Path("data/reference")
DEFAULT_MARKDOWN_REPORT = Path("docs/GATE1_METRICS_SUMMARY.md")

# Curated gut-epithelium / HDAC / metabolite / inflammation pathway gene sets (HGNC uppercase)
GUT_PATHWAY_MODULES: dict[str, tuple[str, ...]] = {
    "HDAC_CELL_CYCLE_ARREST": (
        "CDKN1A", "CDKN1B", "CDKN1C", "CDKN2B", "GADD45A", "GADD45B", "BTG1", "BTG2",
        "TP53INP1", "SESN1", "SESN2", "FOXO3", "KLF4", "CEBPA", "RBL2", "TOB1",
    ),
    "PROLIFERATION_MYC_E2F": (
        "MYC", "CCND1", "CCNE1", "CCNA2", "CCNB1", "CDK2", "CDK4", "CDK6",
        "MKI67", "PCNA", "TOP2A", "MCM2", "MCM4", "MCM6", "E2F1", "BIRC5",
    ),
    "BUTYRATE_BARRIER_DIFFERENTIATION": (
        "MUC2", "TFF3", "AGR2", "CLCA1", "SPINK4", "FCGBP", "SLC26A3", "CA1", "CA2",
        "FABP1", "KRT20", "VIL1", "CDX2", "HNF4A", "OCLN", "TJP1", "CLDN3", "CLDN4",
        "CLDN7", "CDH1", "PIGR", "SLC16A1", "FFAR2", "PPARG",
    ),
    "NFKB_INFLAMMATION": (
        "TNF", "IL1B", "IL6", "CXCL8", "CXCL1", "CXCL2", "CXCL3", "CCL2", "CCL20",
        "NFKBIA", "NFKB1", "NFKB2", "RELA", "RELB", "TNFAIP3", "ICAM1", "PTGS2", "NOS2",
    ),
    "INTERFERON_RESPONSE": (
        "STAT1", "STAT2", "IRF1", "IRF7", "IRF9", "ISG15", "MX1", "MX2",
        "OAS1", "OAS2", "IFIT1", "IFIT2", "IFIT3", "GBP1", "CXCL9", "CXCL10",
    ),
    "AHR_XENOBIOTIC_DETOX": (
        "AHR", "AHRR", "CYP1A1", "CYP1B1", "TIPARP", "NQO1", "ALDH3A1", "UGT1A1",
        "UGT1A6", "GSTA1", "GSTA2", "GSTM1", "ABCG2", "SLC7A11", "HMOX1",
    ),
    "BILE_ACID_FXR_METABOLISM": (
        "NR1H4", "NR0B2", "FGF19", "FABP6", "SLC51A", "SLC51B", "ABCB11", "CYP3A4",
        "CYP27A1", "PPARA", "CPT1A", "ACOX1", "HMGCS2", "APOA1", "APOA4", "APOB",
    ),
    "ER_STRESS_UPR": (
        "HSPA5", "DDIT3", "ATF4", "ATF3", "XBP1", "ERN1", "EIF2AK3", "HERPUD1",
        "DNAJB9", "HYOU1", "PDIA4", "CALR", "CANX", "HSP90B1", "TRIB3",
    ),
    "MITOCHONDRIAL_OXPHOS": (
        "NDUFA1", "NDUFB8", "SDHA", "SDHB", "UQCRC1", "UQCRC2", "COX4I1", "COX5A",
        "ATP5F1A", "ATP5F1B", "PPARGC1A", "TFAM", "CPT1A", "ACADM", "HADHA", "CS",
    ),
    "TGFB_ECM_FIBROSIS": (
        "TGFB1", "COL1A1", "COL1A2", "COL3A1", "FN1", "ACTA2", "POSTN", "CTHRC1",
        "CTGF", "CCN2", "SERPINE1", "TIMP1", "MMP2", "MMP9", "LOX", "VIM",
    ),
    "APOPTOSIS_STRESS": (
        "BAX", "BAK1", "BBC3", "PMAIP1", "BCL2L11", "CASP3", "CASP8", "CASP9",
        "FAS", "TNFRSF10B", "APAF1", "BID", "BCL2", "BCL2L1", "MCL1",
    ),
    "GLYCOLYSIS_HYPOXIA": (
        "HIF1A", "VEGFA", "SLC2A1", "HK2", "PFKFB3", "PFKP", "ALDOA", "GAPDH",
        "PGK1", "ENO1", "PKM", "LDHA", "PDK1", "BNIP3", "CA9",
    ),
}

INFLAMMATION_SENTINEL_GENES: tuple[str, ...] = (
    "SLC16A1", "FFAR2", "FFAR3", "AHR", "CYP1A1", "CYP1B1", "NR1H4", "PPARG",
    "MUC2", "OCLN", "TJP1", "CLDN4", "SLC26A3", "CDKN1A", "TNF", "IL1B", "NFKBIA", "CXCL8",
)


# ---------------------------------------------------------------------------
# Signed Rank Utilities & Core Decoder-Independent Metrics
# ---------------------------------------------------------------------------


def build_signed_rank_scores(up_genes: Sequence[str], down_genes: Sequence[str]) -> dict[str, tuple[float, int]]:
    """Map predicted genes to (signed_score in [-1, 1], 1-based rank within sign list).

    Up genes receive positive scores decreasing linearly from +1.0 to +1/N_up.
    Down genes receive negative scores increasing linearly from -1.0 to -1/N_down.
    If a gene somehow appears in both lists, the higher-ranked (smaller index) occurrence wins.
    """
    scores: dict[str, tuple[float, int]] = {}
    n_up = len(up_genes)
    n_dn = len(down_genes)

    for idx, g_raw in enumerate(up_genes):
        g = str(g_raw).upper()
        if g not in scores:
            scores[g] = ((n_up - idx) / max(n_up, 1), idx + 1)

    for idx, g_raw in enumerate(down_genes):
        g = str(g_raw).upper()
        rank = idx + 1
        val = -((n_dn - idx) / max(n_dn, 1))
        if g not in scores or rank < scores[g][1]:
            scores[g] = (val, rank)

    return scores


def _gt_stat_series(deg_df: pd.DataFrame) -> pd.Series:
    """Return Ground Truth signed test statistic series indexed by uppercase gene symbol."""
    col = "stat" if "stat" in deg_df.columns else "log2FoldChange"
    s = deg_df[col].astype(float).copy()
    s.index = pd.Index([str(g).upper() for g in deg_df.index], name="gene")
    return s[~s.index.duplicated(keep="first")]


def _gt_lfc_series(deg_df: pd.DataFrame) -> pd.Series:
    col = "log2FoldChange" if "log2FoldChange" in deg_df.columns else "stat"
    s = deg_df[col].astype(float).copy()
    s.index = pd.Index([str(g).upper() for g in deg_df.index], name="gene")
    return s[~s.index.duplicated(keep="first")]


def _interleaved_top_k(
    up_genes: Sequence[str],
    down_genes: Sequence[str],
    gt_index: set[str],
    k: int | None,
) -> list[tuple[str, int]]:
    """Select top-K predicted (gene, +1/-1) pairs present in GT, interleaving up & down ranks."""
    up_in = [str(g).upper() for g in up_genes if str(g).upper() in gt_index]
    dn_in = [str(g).upper() for g in down_genes if str(g).upper() in gt_index]
    out: list[tuple[str, int]] = []
    seen: set[str] = set()
    max_len = max(len(up_in), len(dn_in))
    for i in range(max_len):
        if i < len(up_in) and up_in[i] not in seen:
            seen.add(up_in[i])
            out.append((up_in[i], 1))
            if k is not None and len(out) >= k:
                break
        if i < len(dn_in) and dn_in[i] not in seen:
            seen.add(dn_in[i])
            out.append((dn_in[i], -1))
            if k is not None and len(out) >= k:
                break
    return out


def compute_sign_accuracy(
    up_genes: Sequence[str],
    down_genes: Sequence[str],
    deg_df: pd.DataFrame,
    ks: Sequence[int] = (20, 50, 100),
) -> dict[str, float]:
    """Compute Top-K Sign Accuracy (K in ks plus all overlapping genes & FDR<0.05 subset)."""
    gt_stat = _gt_stat_series(deg_df)
    gt_idx = set(gt_stat.index)
    out: dict[str, float] = {}

    def _acc(pairs: list[tuple[str, int]]) -> float:
        valid = [(g, s) for g, s in pairs if gt_stat[g] != 0.0]
        if not valid:
            return float("nan")
        hits = sum(1 for g, s in valid if (gt_stat[g] > 0 and s > 0) or (gt_stat[g] < 0 and s < 0))
        return float(hits / len(valid))

    for k in ks:
        pairs = _interleaved_top_k(up_genes, down_genes, gt_idx, k=k)
        out[f"sign_acc_top{k}"] = _acc(pairs)
        out[f"n_eval_top{k}"] = float(len(pairs))

    all_pairs = _interleaved_top_k(up_genes, down_genes, gt_idx, k=None)
    out["sign_acc_all"] = _acc(all_pairs)
    out["n_overlap_genes"] = float(len(all_pairs))

    # Up-only and down-only sign accuracy
    up_pairs = [(g, 1) for g in (str(x).upper() for x in up_genes) if g in gt_idx]
    dn_pairs = [(g, -1) for g in (str(x).upper() for x in down_genes) if g in gt_idx]
    out["sign_acc_up"] = _acc(up_pairs)
    out["sign_acc_down"] = _acc(dn_pairs)

    # Restricted to statistically significant GT DEGs (padj < 0.05)
    if "padj" in deg_df.columns:
        sig_idx = {str(g).upper() for g in deg_df.index[deg_df["padj"].astype(float) < 0.05]}
        sig_pairs = [(g, s) for g, s in all_pairs if g in sig_idx]
        out["sign_acc_fdr05"] = _acc(sig_pairs)
        out["n_overlap_fdr05"] = float(len(sig_pairs))
    else:
        out["sign_acc_fdr05"] = float("nan")
        out["n_overlap_fdr05"] = 0.0

    return out


def _weighted_pearson(x: np.ndarray, y: np.ndarray, w: np.ndarray) -> float:
    if len(x) < 3 or np.sum(w) <= 0:
        return float("nan")
    w_norm = w / np.sum(w)
    mx = float(np.sum(w_norm * x))
    my = float(np.sum(w_norm * y))
    dx = x - mx
    dy = y - my
    vx = float(np.sum(w_norm * dx * dx))
    vy = float(np.sum(w_norm * dy * dy))
    if vx <= 1e-15 or vy <= 1e-15:
        return float("nan")
    return float(np.sum(w_norm * dx * dy) / math.sqrt(vx * vy))


def compute_weighted_spearman(
    up_genes: Sequence[str],
    down_genes: Sequence[str],
    deg_df: pd.DataFrame,
) -> dict[str, float]:
    """Compute rank-weighted and unweighted Spearman correlation on overlapping predicted genes."""
    pred_map = build_signed_rank_scores(up_genes, down_genes)
    gt_stat = _gt_stat_series(deg_df)
    shared = [g for g in pred_map if g in gt_stat.index]
    if len(shared) < 3:
        return {
            "weighted_spearman": float("nan"),
            "spearman_r": float("nan"),
            "spearman_p": float("nan"),
            "n_shared_genes": float(len(shared)),
        }

    pred_vals = np.array([pred_map[g][0] for g in shared], dtype=float)
    pred_ranks = np.array([pred_map[g][1] for g in shared], dtype=float)
    true_vals = np.array([float(gt_stat[g]) for g in shared], dtype=float)
    weights = 1.0 / np.log2(pred_ranks + 2.0)

    rx = stats.rankdata(pred_vals)
    ry = stats.rankdata(true_vals)
    w_rho = _weighted_pearson(rx, ry, weights)
    rho, pval = stats.spearmanr(pred_vals, true_vals)
    return {
        "weighted_spearman": float(w_rho),
        "spearman_r": float(rho) if np.isfinite(rho) else float("nan"),
        "spearman_p": float(pval) if np.isfinite(pval) else float("nan"),
        "n_shared_genes": float(len(shared)),
    }


def _binary_auroc_auprc(y_true: np.ndarray, y_score: np.ndarray) -> tuple[float, float]:
    """Compute rank-based AUROC and exact analytical tie-averaged AUPRC.

    Unlike naive ``argsort(..., kind="mergesort")`` which leaks ground-truth ordering inside
    tied-score regions (e.g., zero-padded genes sorted by ``padj``), the AUPRC here computes
    the exact expectation of Average Precision over all uniform random permutations within
    every equal-score tie group. It is deterministic, reduces identically to standard AP when
    scores are unique, and is strictly invariant to input row ordering.
    """
    y_bin = np.asarray(y_true, dtype=int) == 1
    scores = np.asarray(y_score, dtype=float)
    n_pos = int(np.sum(y_bin))
    n_neg = int(len(y_bin) - n_pos)
    if n_pos == 0 or n_neg == 0:
        return float("nan"), float("nan")

    # Exact rank-based AUROC (handles ties via average rank)
    ranks = stats.rankdata(scores)
    sum_pos_ranks = float(np.sum(ranks[y_bin]))
    auroc = (sum_pos_ranks - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg)

    # Exact analytical tie-averaged AUPRC (order-invariant within equal-score tie groups)
    order = np.argsort(-scores, kind="mergesort")
    s_sorted = scores[order]
    y_sorted = y_bin[order]

    change_idx = np.flatnonzero(np.diff(s_sorted) != 0) + 1
    starts = np.concatenate(([0], change_idx))
    ends = np.concatenate((change_idx, [len(s_sorted)]))

    ap_sum = 0.0
    n_prev = 0
    p_prev = 0
    for st, en in zip(starts, ends):
        m_g = int(en - st)
        p_g = int(np.sum(y_sorted[st:en]))
        if p_g > 0:
            if m_g == 1:
                ap_sum += (p_prev + 1.0) / (n_prev + 1.0)
            else:
                k = np.arange(1, m_g + 1, dtype=float)
                expected_tp = p_prev + 1.0 + (k - 1.0) * ((p_g - 1.0) / (m_g - 1.0))
                ap_sum += p_g * float(np.mean(expected_tp / (n_prev + k)))
        n_prev += m_g
        p_prev += p_g

    auprc = float(ap_sum / n_pos)
    return float(auroc), float(auprc)


def _top_set_enrichment(
    selected_genes: set[str],
    pos_genes: set[str],
    universe_genes: set[str],
) -> dict[str, float]:
    """Compute Precision, Recall, Fisher enrichment OR, and one-sided Fisher p-value."""
    sel = selected_genes & universe_genes
    pos = pos_genes & universe_genes
    k = len(sel)
    p = len(pos)
    n = len(universe_genes)
    if k == 0 or p == 0 or n == 0 or p == n:
        return {
            "precision": float("nan"),
            "recall": float("nan"),
            "enrichment_or": float("nan"),
            "fisher_p": float("nan"),
        }

    a = len(sel & pos)
    b = k - a
    c = p - a
    d = (n - p) - b
    precision = float(a / k)
    recall = float(a / p)
    _, fisher_p = stats.fisher_exact([[a, b], [c, d]], alternative="greater")
    if b > 0 and c > 0:
        odds_ratio = float((a * d) / (b * c))
    else:
        # Haldane-Anscombe continuity correction prevents inf from poisoning split means
        odds_ratio = float(((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5)))

    return {
        "precision": precision,
        "recall": recall,
        "enrichment_or": odds_ratio,
        "fisher_p": float(fisher_p),
    }


def compute_de_recovery_metrics(
    up_genes: Sequence[str],
    down_genes: Sequence[str],
    deg_df: pd.DataFrame,
    fdr_thresh: float = 0.05,
    lfc_thresh: float = 0.5,
    candidate_genes: Sequence[str] | None = None,
    top_k: int = 50,
) -> dict[str, float]:
    """Compute leak-free DE recovery metrics for sparse ranked Stage-1 predictions.

    Replaces zero-padded full-genome AUROC (algebraically capped near ~0.51 under
    ``max_new_tokens=512``) with:
      - Top-K and active-set Precision, Recall, Fisher enrichment OR & p-value.
      - Active-token and expressed-candidate-vocabulary restricted AUROC / tie-averaged AUPRC.
      - Full-genome analytical tie-averaged AUPRC (strictly invariant to ``deg_df`` sort order).
    Retains ``de_auroc_full_genome_deprecated`` (aliased to ``de_auroc``) strictly for auditability.
    """
    pred_map = build_signed_rank_scores(up_genes, down_genes)
    genes = [str(g).upper() for g in deg_df.index]
    gt_set = set(genes)
    lfc = (
        np.abs(deg_df["log2FoldChange"].astype(float).to_numpy())
        if "log2FoldChange" in deg_df.columns
        else np.abs(deg_df["stat"].astype(float).to_numpy())
    )
    if "padj" in deg_df.columns:
        padj = deg_df["padj"].astype(float).to_numpy()
        y_true = ((padj < fdr_thresh) & (lfc >= lfc_thresh)).astype(int)
    else:
        y_true = np.zeros(len(genes), dtype=int)

    used_fallback = False
    if int(np.sum(y_true)) < 10:
        # Fallback for low-power continuous-matrix cohorts (e.g., GSE228409): top 10% |stat|
        stat_abs = np.abs(_gt_stat_series(deg_df).to_numpy())
        thresh = float(np.quantile(stat_abs, 0.90))
        y_true = (stat_abs >= thresh).astype(int)
        used_fallback = True

    y_true_map = {g: int(y) for g, y in zip(genes, y_true)}
    pos_genes = {g for g, y in y_true_map.items() if y == 1}
    base_rate = float(len(pos_genes) / len(genes)) if genes else float("nan")

    # Full-genome tie-averaged AUPRC (leak-free) + deprecated full-genome zero-padded AUROC
    y_score = np.array([abs(pred_map[g][0]) if g in pred_map else 0.0 for g in genes], dtype=float)
    auroc_full_dep, auprc_full = _binary_auroc_auprc(y_true, y_score)

    # Top-K interleaved set enrichment (K = top_k, default 50)
    top_pairs = _interleaved_top_k(up_genes, down_genes, gt_set, k=top_k)
    top_set = {g for g, _ in top_pairs}
    enr_top = _top_set_enrichment(top_set, pos_genes, gt_set)

    # Full Stage-1 active predicted set enrichment
    active_set = set(pred_map.keys()) & gt_set
    enr_active = _top_set_enrichment(active_set, pos_genes, gt_set)

    # Active-token internal prominence AUROC / AUPRC
    active_list = [g for g in genes if g in active_set]
    if len(active_list) >= 2:
        y_act = np.array([y_true_map[g] for g in active_list], dtype=int)
        s_act = np.array([abs(pred_map[g][0]) for g in active_list], dtype=float)
        auroc_active, auprc_active = _binary_auroc_auprc(y_act, s_act)
    else:
        auroc_active, auprc_active = float("nan"), float("nan")

    # Expressed candidate vocabulary restricted AUROC / AUPRC (prompt-visible gene universe)
    if candidate_genes is not None:
        vocab_set = ({str(g).upper() for g in candidate_genes} | active_set) & gt_set
        vocab_list = [g for g in genes if g in vocab_set]
        if len(vocab_list) >= 2:
            y_voc = np.array([y_true_map[g] for g in vocab_list], dtype=int)
            s_voc = np.array([abs(pred_map[g][0]) if g in pred_map else 0.0 for g in vocab_list], dtype=float)
            auroc_vocab, auprc_vocab = _binary_auroc_auprc(y_voc, s_voc)
        else:
            auroc_vocab, auprc_vocab = float("nan"), float("nan")
        n_vocab = float(len(vocab_list))
    else:
        auroc_vocab, auprc_vocab, n_vocab = float("nan"), float("nan"), 0.0

    return {
        "de_auroc": auroc_full_dep,
        "de_auroc_full_genome_deprecated": auroc_full_dep,
        "de_auprc": auprc_full,
        "de_gt_base_rate": base_rate,
        "de_precision_at_50": enr_top["precision"],
        "de_recall_at_50": enr_top["recall"],
        "de_enrichment_or_at_50": enr_top["enrichment_or"],
        "de_fisher_p_at_50": enr_top["fisher_p"],
        "de_precision_active": enr_active["precision"],
        "de_recall_active": enr_active["recall"],
        "de_enrichment_or_active": enr_active["enrichment_or"],
        "de_fisher_p_active": enr_active["fisher_p"],
        "de_auroc_active": auroc_active,
        "de_auprc_active": auprc_active,
        "de_auroc_expressed_vocab": auroc_vocab,
        "de_auprc_expressed_vocab": auprc_vocab,
        "n_expressed_vocab_genes": n_vocab,
        "n_gt_de_pos": float(np.sum(y_true)),
        "de_label_fallback_top10pct": 1.0 if used_fallback else 0.0,
    }


def _compute_module_mean_z(gene_scores: dict[str, float], module_genes: Sequence[str]) -> tuple[float, int]:
    """Compute standardized mean-rank enrichment score (NES proxy) for one pathway module."""
    all_vals = np.array(list(gene_scores.values()), dtype=float)
    if len(all_vals) < 10:
        return float("nan"), 0
    mu = float(np.mean(all_vals))
    sd = float(np.std(all_vals, ddof=1))
    if sd <= 1e-12:
        return float("nan"), 0
    present = [gene_scores[g] for g in module_genes if g in gene_scores]
    if not present:
        return float("nan"), 0
    m = len(present)
    nes = ((float(np.mean(present)) - mu) / sd) * math.sqrt(m)
    return float(nes), m


def compute_pathway_nes_concordance(
    up_genes: Sequence[str],
    down_genes: Sequence[str],
    deg_df: pd.DataFrame,
    modules: dict[str, tuple[str, ...]] | None = None,
    min_genes: int = 4,
) -> dict[str, Any]:
    """Compute pathway-level NES concordance between predicted residual ranks and GT DEG stats."""
    mods = modules if modules is not None else GUT_PATHWAY_MODULES
    gt_stat = _gt_stat_series(deg_df)
    gt_map = {str(g).upper(): float(v) for g, v in gt_stat.items()}

    pred_raw = build_signed_rank_scores(up_genes, down_genes)
    # Place predicted signed scores on the full GT gene universe (unmentioned genes = 0.0)
    pred_full = {g: (pred_raw[g][0] if g in pred_raw else 0.0) for g in gt_map}

    pred_nes_vec: list[float] = []
    gt_nes_vec: list[float] = []
    mod_details: dict[str, dict[str, float]] = {}

    for m_name, m_genes in mods.items():
        gt_nes, n_gt = _compute_module_mean_z(gt_map, m_genes)
        pred_nes, n_pred = _compute_module_mean_z(pred_full, m_genes)
        if n_gt >= min_genes and np.isfinite(gt_nes) and np.isfinite(pred_nes):
            pred_nes_vec.append(pred_nes)
            gt_nes_vec.append(gt_nes)
            mod_details[m_name] = {"pred_nes": pred_nes, "gt_nes": gt_nes, "n_genes": float(n_gt)}

    if len(pred_nes_vec) < 3:
        return {
            "pathway_nes_spearman": float("nan"),
            "pathway_sign_acc": float("nan"),
            "n_modules_tested": len(pred_nes_vec),
            "module_scores": mod_details,
        }

    p_arr = np.array(pred_nes_vec, dtype=float)
    g_arr = np.array(gt_nes_vec, dtype=float)
    rho, _ = stats.spearmanr(p_arr, g_arr)
    nonzero = (p_arr != 0.0) & (g_arr != 0.0)
    sign_acc = float(np.mean(np.sign(p_arr[nonzero]) == np.sign(g_arr[nonzero]))) if np.any(nonzero) else float("nan")
    return {
        "pathway_nes_spearman": float(rho) if np.isfinite(rho) else float("nan"),
        "pathway_sign_acc": sign_acc,
        "n_modules_tested": len(pred_nes_vec),
        "module_scores": mod_details,
    }


# ---------------------------------------------------------------------------
# R=5 Repeat Stability (Jaccard, Kendall's W, >=60% Consensus)
# ---------------------------------------------------------------------------


def compute_repeat_stability(
    runs: Sequence[tuple[Sequence[str], Sequence[str]]],
    min_recall: float = 0.60,
    top_k_jaccard: int = 50,
) -> dict[str, Any]:
    """Compute pairwise Jaccard, Kendall's W, and consensus +GENE/-GENE across R repeats."""
    r = len(runs)
    if r == 0:
        return {
            "n_repeats": 0,
            "mean_pairwise_jaccard": float("nan"),
            "mean_pairwise_jaccard_top50": float("nan"),
            "kendall_w": float("nan"),
            "consensus_up": [],
            "consensus_down": [],
            "n_consensus_up": 0,
            "n_consensus_down": 0,
        }

    signed_sets: list[set[str]] = []
    top_sets: list[set[str]] = []
    up_rank_accum: dict[str, list[int]] = defaultdict(list)
    dn_rank_accum: dict[str, list[int]] = defaultdict(list)
    run_score_maps: list[dict[str, float]] = []
    universe: set[str] = set()

    for up, dn in runs:
        u_clean = [str(g).upper() for g in up]
        d_clean = [str(g).upper() for g in dn]
        signed_sets.append({*(f"+{g}" for g in u_clean), *(f"-{g}" for g in d_clean)})
        half = max(1, top_k_jaccard // 2)
        top_sets.append({*(f"+{g}" for g in u_clean[:half]), *(f"-{g}" for g in d_clean[:half])})
        for idx, g in enumerate(u_clean):
            up_rank_accum[g].append(idx + 1)
            universe.add(g)
        for idx, g in enumerate(d_clean):
            dn_rank_accum[g].append(idx + 1)
            universe.add(g)
        smap = build_signed_rank_scores(u_clean, d_clean)
        run_score_maps.append({g: val[0] for g, val in smap.items()})

    # Pairwise Jaccard
    def _mean_jaccard(sets: list[set[str]]) -> float:
        if len(sets) < 2:
            return 1.0
        vals = []
        for a, b in combinations(sets, 2):
            union = a | b
            vals.append(len(a & b) / len(union) if union else 0.0)
        return float(np.mean(vals))

    j_all = _mean_jaccard(signed_sets)
    j_top = _mean_jaccard(top_sets)

    # Kendall's W across R raters over the union of predicted genes
    if r >= 2 and len(universe) >= 2:
        u_sorted = sorted(universe)
        n_items = len(u_sorted)
        rank_mat = np.zeros((r, n_items), dtype=float)
        tie_corr = 0.0
        for row_idx, smap in enumerate(run_score_maps):
            vec = np.array([smap.get(g, 0.0) for g in u_sorted], dtype=float)
            ranks = stats.rankdata(vec)
            rank_mat[row_idx, :] = ranks
            _, counts = np.unique(ranks, return_counts=True)
            tie_corr += float(np.sum(counts**3 - counts))
        r_sums = np.sum(rank_mat, axis=0)
        mean_sum = float(np.mean(r_sums))
        ss = float(np.sum((r_sums - mean_sum) ** 2))
        denom = (r**2) * (n_items**3 - n_items) - r * tie_corr
        kendall_w = float((12.0 * ss) / denom) if denom > 1e-12 else 0.0
        kendall_w = max(0.0, min(1.0, kendall_w))
    else:
        kendall_w = 1.0 if r == 1 and len(universe) > 0 else float("nan")

    # Consensus gene extraction: recall >= min_recall, ranked by mean rank (tie-broken by frequency)
    min_count = math.ceil(min_recall * r - 1e-12)
    cons_up_items = [
        (g, len(ranks), float(np.mean(ranks)))
        for g, ranks in up_rank_accum.items()
        if len(ranks) >= min_count and len(ranks) >= len(dn_rank_accum.get(g, []))
    ]
    cons_dn_items = [
        (g, len(ranks), float(np.mean(ranks)))
        for g, ranks in dn_rank_accum.items()
        if len(ranks) >= min_count and len(ranks) > len(up_rank_accum.get(g, []))
    ]
    cons_up_items.sort(key=lambda x: (x[2], -x[1], x[0]))
    cons_dn_items.sort(key=lambda x: (x[2], -x[1], x[0]))

    consensus_up = [x[0] for x in cons_up_items]
    consensus_down = [x[0] for x in cons_dn_items]
    return {
        "n_repeats": r,
        "mean_pairwise_jaccard": j_all,
        "mean_pairwise_jaccard_top50": j_top,
        "kendall_w": kendall_w,
        "consensus_up": consensus_up,
        "consensus_down": consensus_down,
        "n_consensus_up": len(consensus_up),
        "n_consensus_down": len(consensus_down),
    }


# ---------------------------------------------------------------------------
# Statistical Tests, Systema Specificity, Active-Token Gating, Stratification
# ---------------------------------------------------------------------------


def paired_permutation_test(
    target_vals: Sequence[float] | np.ndarray,
    baseline_vals: Sequence[float] | np.ndarray,
    n_perm: int = 10000,
    seed: int = 42,
) -> dict[str, float]:
    """Paired sign-flip permutation test comparing target vs matched baseline."""
    a = np.asarray(target_vals, dtype=float)
    b = np.asarray(baseline_vals, dtype=float)
    mask = np.isfinite(a) & np.isfinite(b)
    a = a[mask]
    b = b[mask]
    n = len(a)
    if n == 0:
        return {
            "n_pairs": 0,
            "target_mean": float("nan"),
            "baseline_mean": float("nan"),
            "mean_diff": float("nan"),
            "p_value_greater": float("nan"),
            "p_value_two_sided": float("nan"),
        }

    diffs = a - b
    obs = float(np.mean(diffs))
    if n <= 12:
        # Exact enumeration of all 2^n sign flips
        signs = np.array(
            [[1.0 if (m >> i) & 1 else -1.0 for i in range(n)] for m in range(1 << n)],
            dtype=float,
        )
        perm_means = (signs @ diffs) / n
        p_greater = float(np.mean(perm_means >= obs - 1e-12))
        p_two = float(np.mean(np.abs(perm_means) >= abs(obs) - 1e-12))
    else:
        rng = np.random.default_rng(seed)
        signs = rng.choice([-1.0, 1.0], size=(n_perm, n))
        perm_means = (signs @ diffs) / n
        p_greater = float((1 + np.sum(perm_means >= obs - 1e-12)) / (n_perm + 1))
        p_two = float((1 + np.sum(np.abs(perm_means) >= abs(obs) - 1e-12)) / (n_perm + 1))

    return {
        "n_pairs": int(n),
        "target_mean": float(np.mean(a)),
        "baseline_mean": float(np.mean(b)),
        "mean_diff": obs,
        "p_value_greater": p_greater,
        "p_value_two_sided": p_two,
    }


def compute_systema_specificity(
    pred_by_compound: dict[str, tuple[Sequence[str], Sequence[str]]],
    gt_by_compound: dict[str, pd.DataFrame],
    metric: str = "weighted_spearman",
    n_perm: int = 2000,
    seed: int = 42,
) -> dict[str, Any]:
    """Compute Systema-style off-diagonal specificity margin, MRR, and label-shuffle p-value."""
    common = sorted(set(pred_by_compound.keys()) & set(gt_by_compound.keys()))
    m = len(common)
    if m < 2:
        return {
            "n_compounds": m,
            "metric": metric,
            "diag_mean": float("nan"),
            "off_diag_mean": float("nan"),
            "specificity_margin": float("nan"),
            "mrr": float("nan"),
            "top1_acc": float("nan"),
            "perm_p_value": float("nan"),
        }

    mat = np.full((m, m), np.nan, dtype=float)
    for i, ci in enumerate(common):
        up_i, dn_i = pred_by_compound[ci]
        for j, cj in enumerate(common):
            gt_j = gt_by_compound[cj]
            if metric == "weighted_spearman":
                mat[i, j] = compute_weighted_spearman(up_i, dn_i, gt_j)["weighted_spearman"]
            elif metric == "sign_acc_top50":
                mat[i, j] = compute_sign_accuracy(up_i, dn_i, gt_j, ks=(50,))["sign_acc_top50"]
            else:
                raise ValueError(f"Unsupported Systema metric: {metric!r}")

    diag = np.diag(mat)
    off_mask = ~np.eye(m, dtype=bool)
    off_vals = mat[off_mask]
    diag_mean = float(np.nanmean(diag)) if np.any(np.isfinite(diag)) else float("nan")
    off_mean = float(np.nanmean(off_vals)) if np.any(np.isfinite(off_vals)) else float("nan")
    margin = diag_mean - off_mean if np.isfinite(diag_mean) and np.isfinite(off_mean) else float("nan")

    # MRR and Top-1 across rows (higher score = better rank)
    rrs: list[float] = []
    top1_hits: list[float] = []
    for i in range(m):
        row = mat[i, :]
        if not np.isfinite(row[i]):
            continue
        # Rank descending; ties broken conservatively (count strictly greater + 1)
        gt_count = int(np.sum(np.where(np.isfinite(row), row, -np.inf) > row[i] + 1e-12))
        rank_i = gt_count + 1
        rrs.append(1.0 / rank_i)
        top1_hits.append(1.0 if rank_i == 1 else 0.0)

    mrr = float(np.mean(rrs)) if rrs else float("nan")
    top1 = float(np.mean(top1_hits)) if top1_hits else float("nan")

    # Permutation test on column labels
    rng = np.random.default_rng(seed)
    perm_margins: list[float] = []
    if np.isfinite(margin):
        for _ in range(n_perm):
            perm_idx = rng.permutation(m)
            p_mat = mat[:, perm_idx]
            p_diag = np.diag(p_mat)
            p_off = p_mat[off_mask]
            pm = float(np.nanmean(p_diag) - np.nanmean(p_off))
            perm_margins.append(pm)
        perm_arr = np.asarray(perm_margins, dtype=float)
        perm_p = float((1 + np.sum(perm_arr >= margin - 1e-12)) / (len(perm_arr) + 1))
    else:
        perm_p = float("nan")

    return {
        "n_compounds": m,
        "compounds": common,
        "metric": metric,
        "diag_mean": diag_mean,
        "off_diag_mean": off_mean,
        "specificity_margin": margin,
        "mrr": mrr,
        "top1_acc": top1,
        "perm_p_value": perm_p,
        "similarity_matrix": [[None if not np.isfinite(v) else round(float(v), 4) for v in row] for row in mat],
    }


def compute_active_token_gating_diagnostics(
    up_genes: Sequence[str],
    down_genes: Sequence[str],
    deg_df: pd.DataFrame,
    mean_delta_global: dict[str, float],
) -> dict[str, float]:
    """Audit Stage-1 Active-Token gating vs unfiltered mean_delta_global inflation (Mane 2026)."""
    gt_lfc = _gt_lfc_series(deg_df)
    md_upper = {str(k).upper(): float(v) for k, v in mean_delta_global.items()}

    # 1. Unfiltered static mean_delta_global correlation across all shared GT genes
    shared_all = [g for g in gt_lfc.index if g in md_upper]
    if len(shared_all) >= 5:
        r_unfilt, _ = stats.spearmanr(
            [md_upper[g] for g in shared_all],
            [float(gt_lfc[g]) for g in shared_all],
        )
        unfiltered_rho = float(r_unfilt) if np.isfinite(r_unfilt) else float("nan")
    else:
        unfiltered_rho = float("nan")

    # 2. Strictly gated on Stage-1 active tokens (up_genes ∪ down_genes)
    pred_map = build_signed_rank_scores(up_genes, down_genes)
    active_shared = [g for g in pred_map if g in gt_lfc.index]
    if len(active_shared) >= 5:
        r_stage1, _ = stats.spearmanr(
            [pred_map[g][0] for g in active_shared],
            [float(gt_lfc[g]) for g in active_shared],
        )
        stage1_rho = float(r_stage1) if np.isfinite(r_stage1) else float("nan")
    else:
        stage1_rho = float("nan")

    # 3. Mean-delta restricted to active tokens & directional agreement with Stage-1 tokens
    active_with_md = [g for g in active_shared if g in md_upper and md_upper[g] != 0.0]
    if len(active_with_md) >= 5:
        r_md_active, _ = stats.spearmanr(
            [md_upper[g] for g in active_with_md],
            [float(gt_lfc[g]) for g in active_with_md],
        )
        md_active_rho = float(r_md_active) if np.isfinite(r_md_active) else float("nan")
        agree_frac = float(
            np.mean([np.sign(pred_map[g][0]) == np.sign(md_upper[g]) for g in active_with_md])
        )
    else:
        md_active_rho = float("nan")
        agree_frac = float("nan")

    inflation_gap = (
        unfiltered_rho - stage1_rho
        if np.isfinite(unfiltered_rho) and np.isfinite(stage1_rho)
        else float("nan")
    )
    return {
        "unfiltered_mean_delta_spearman": unfiltered_rho,
        "stage1_active_spearman": stage1_rho,
        "mean_delta_on_active_spearman": md_active_rho,
        "stage1_vs_mean_delta_sign_agreement": agree_frac,
        "inflation_gap_mean_delta_minus_stage1": inflation_gap,
        "n_active_tokens_in_gt": float(len(active_shared)),
    }


def _canonical_tier_group(raw_tier: str) -> str:
    t = str(raw_tier).strip().lower()
    if t == "tier1_exact_in_dist":
        return "tier1_exact_in_dist"
    if t == "tier2_stereoisomer_neighbor":
        return "tier2_stereoisomer_neighbor"
    if t == "tier3_strict_zero_shot":
        return "tier3_strict_zero_shot"
    if "combinatorial" in t:
        return "combinatorial"
    return t


def stratify_by_leakage_tier(contrast_df: pd.DataFrame) -> pd.DataFrame:
    """Stratify contrast-level metrics across the 3-tier leakage taxonomy (+ combinatorial)."""
    df = contrast_df.copy()
    df["tier_group"] = df["leakage_tier"].map(_canonical_tier_group)

    ordered_tiers = [
        "tier1_exact_in_dist",
        "tier2_stereoisomer_neighbor",
        "tier3_strict_zero_shot",
        "combinatorial",
    ]
    metric_cols = [
        c
        for c in (
            "sign_acc_top20",
            "sign_acc_top50",
            "sign_acc_top100",
            "sign_acc_all",
            "weighted_spearman",
            "de_precision_at_50",
            "de_recall_at_50",
            "de_enrichment_or_at_50",
            "de_precision_active",
            "de_enrichment_or_active",
            "de_auroc_expressed_vocab",
            "de_auroc_active",
            "de_auprc",
            "de_auroc_full_genome_deprecated",
            "pathway_nes_spearman",
            "mean_pairwise_jaccard",
            "kendall_w",
        )
        if c in df.columns
    ]

    rows: list[dict[str, Any]] = []
    for tier in ordered_tiers:
        sub = df.loc[df["tier_group"] == tier]
        row: dict[str, Any] = {"tier_group": tier, "n_contrasts": int(len(sub))}
        for col in metric_cols:
            vals = sub[col].dropna().to_numpy(dtype=float) if len(sub) else np.array([], dtype=float)
            row[f"{col}_mean"] = float(np.mean(vals)) if len(vals) else float("nan")
            row[f"{col}_sd"] = float(np.std(vals, ddof=1)) if len(vals) >= 2 else float("nan")
        rows.append(row)
    return pd.DataFrame(rows)


def compute_inflammation_context_shift(
    uninflamed_pred: tuple[Sequence[str], Sequence[str]],
    inflamed_pred: tuple[Sequence[str], Sequence[str]],
    uninflamed_gt: pd.DataFrame,
    inflamed_gt: pd.DataFrame,
    sentinel_genes: Sequence[str] = INFLAMMATION_SENTINEL_GENES,
) -> dict[str, Any]:
    """Evaluate delta-of-delta context shift between uninflamed and inflamed paired conditions."""
    pred_u = build_signed_rank_scores(*uninflamed_pred)
    pred_i = build_signed_rank_scores(*inflamed_pred)
    gt_u = _gt_stat_series(uninflamed_gt)
    gt_i = _gt_stat_series(inflamed_gt)

    shared_gt = sorted(set(gt_u.index) & set(gt_i.index))
    active_union = sorted((set(pred_u.keys()) | set(pred_i.keys())) & set(shared_gt))

    if len(active_union) >= 5:
        pred_dd = np.array([(pred_i[g][0] if g in pred_i else 0.0) - (pred_u[g][0] if g in pred_u else 0.0) for g in active_union], dtype=float)
        gt_dd = np.array([float(gt_i[g]) - float(gt_u[g]) for g in active_union], dtype=float)
        rho, pval = stats.spearmanr(pred_dd, gt_dd)
        dd_rho = float(rho) if np.isfinite(rho) else float("nan")
        dd_p = float(pval) if np.isfinite(pval) else float("nan")
        nz = (pred_dd != 0.0) & (gt_dd != 0.0)
        dd_sign_acc = float(np.mean(np.sign(pred_dd[nz]) == np.sign(gt_dd[nz]))) if np.any(nz) else float("nan")
    else:
        dd_rho, dd_p, dd_sign_acc = float("nan"), float("nan"), float("nan")

    # Sentinel gene comparison
    sentinel_rows: list[dict[str, Any]] = []
    for g in sentinel_genes:
        if g in gt_u.index or g in gt_i.index:
            sentinel_rows.append(
                {
                    "gene": g,
                    "gt_uninflamed_stat": float(gt_u[g]) if g in gt_u.index else None,
                    "gt_inflamed_stat": float(gt_i[g]) if g in gt_i.index else None,
                    "pred_uninflamed_score": float(pred_u[g][0]) if g in pred_u else 0.0,
                    "pred_inflamed_score": float(pred_i[g][0]) if g in pred_i else 0.0,
                }
            )

    return {
        "n_shared_genes": len(active_union),
        "delta_delta_spearman": dd_rho,
        "delta_delta_p_value": dd_p,
        "delta_delta_sign_acc": dd_sign_acc,
        "uninflamed_weighted_spearman": compute_weighted_spearman(*uninflamed_pred, uninflamed_gt)["weighted_spearman"],
        "inflamed_weighted_spearman": compute_weighted_spearman(*inflamed_pred, inflamed_gt)["weighted_spearman"],
        "sentinels": sentinel_rows,
    }


def _evaluate_zero_param_baseline(
    ranked_genes: Sequence[str],
    deg_df: pd.DataFrame,
    candidate_genes: Sequence[str] | None = None,
) -> dict[str, float]:
    """Evaluate zero-parameter baseline (baseline_mean_rank or baseline_var_rank) on DE recovery & unsigned rank."""
    dr = compute_de_recovery_metrics(ranked_genes, [], deg_df, candidate_genes=candidate_genes, top_k=50)
    # Also evaluate naive "all top-K up" sign accuracy to verify unsigned baseline cannot predict direction
    sign_metrics = compute_sign_accuracy(ranked_genes, [], deg_df, ks=(50,))
    return {
        "de_auroc": dr["de_auroc_full_genome_deprecated"],
        "de_auprc": dr["de_auprc"],
        "de_precision_at_50": dr["de_precision_at_50"],
        "de_recall_at_50": dr["de_recall_at_50"],
        "de_enrichment_or_at_50": dr["de_enrichment_or_at_50"],
        "de_auroc_expressed_vocab": dr["de_auroc_expressed_vocab"],
        "sign_acc_top50": sign_metrics["sign_acc_top50"],
    }


def _evaluate_mean_global_baseline(
    mode: str,
    deg_df: pd.DataFrame,
    ref_deltas: dict[str, dict[str, float]],
    candidate_genes: Sequence[str] | None = None,
) -> dict[str, float]:
    """Evaluate static Mean Global shift vector alone (zero for Mode A, mean_delta_global for Mode B)."""
    nan_payload = {
        "sign_acc_top50": float("nan"),
        "weighted_spearman": float("nan"),
        "de_auroc": float("nan"),
        "de_auprc": float("nan"),
        "de_precision_at_50": float("nan"),
        "de_enrichment_or_at_50": float("nan"),
        "de_auroc_expressed_vocab": float("nan"),
    }
    if mode == "mode_a_zero_shift":
        return dict(nan_payload, de_auroc=0.5)
    ref_key = mode.replace("mode_b_", "")
    delta_map = ref_deltas.get(ref_key, {})
    if not delta_map:
        return nan_payload

    gt_idx = {str(g).upper() for g in deg_df.index}
    up = [g for g, v in sorted(delta_map.items(), key=lambda kv: -kv[1]) if v > 0 and g in gt_idx][:500]
    dn = [g for g, v in sorted(delta_map.items(), key=lambda kv: kv[1]) if v < 0 and g in gt_idx][:500]
    sa = compute_sign_accuracy(up, dn, deg_df, ks=(50,))
    ws = compute_weighted_spearman(up, dn, deg_df)
    dr = compute_de_recovery_metrics(up, dn, deg_df, candidate_genes=candidate_genes, top_k=50)
    return {
        "sign_acc_top50": sa["sign_acc_top50"],
        "weighted_spearman": ws["weighted_spearman"],
        "de_auroc": dr["de_auroc_full_genome_deprecated"],
        "de_auprc": dr["de_auprc"],
        "de_precision_at_50": dr["de_precision_at_50"],
        "de_enrichment_or_at_50": dr["de_enrichment_or_at_50"],
        "de_auroc_expressed_vocab": dr["de_auroc_expressed_vocab"],
    }


# ---------------------------------------------------------------------------
# End-to-End Directory Evaluator & Factual Markdown Report Generator
# ---------------------------------------------------------------------------


def _fmt(val: Any, digits: int = 3) -> str:
    if val is None or (isinstance(val, float) and not np.isfinite(val)):
        return "NA"
    if isinstance(val, (int, np.integer)):
        return str(int(val))
    return f"{float(val):.{digits}f}"


def evaluate_gate1_directory(
    processed_dir: Path = DEFAULT_PROCESSED_DIR,
    ref_dir: Path = DEFAULT_REF_DIR,
    inference_jsonl: Path | None = None,
    markdown_report_path: Path | None = DEFAULT_MARKDOWN_REPORT,
    n_perm: int = 10000,
) -> dict[str, Any]:
    """Run full Gate 1 evaluation over frozen GT DEGs, baselines, and Colab inference JSONL."""
    inf_path = inference_jsonl if inference_jsonl is not None else (processed_dir / "inference_outputs" / "gate1_outputs.jsonl")
    if not inf_path.exists():
        raise FileNotFoundError(f"Inference output JSONL not found: {inf_path}")

    deg_dir = processed_dir / "ground_truth_degs"
    base_dir = processed_dir / "baselines"
    out_tables_dir = processed_dir / "eval_tables"
    out_tables_dir.mkdir(parents=True, exist_ok=True)

    manifest_summary = json.loads((processed_dir / "manifest_summary.json").read_text(encoding="utf-8"))
    contrast_meta: dict[str, dict[str, Any]] = {c["contrast_id"]: c for c in manifest_summary["contrasts"]}

    ref_deltas: dict[str, dict[str, float]] = {}
    for ref_name in ("tahoe", "l1000", "sciplex"):
        fp = ref_dir / f"{ref_name}_mean_delta_global.json"
        if fp.exists():
            raw = json.loads(fp.read_text(encoding="utf-8"))
            ref_deltas[ref_name] = {str(k).upper(): float(v) for k, v in raw.items()}

    # Load all inference records
    records: list[dict[str, Any]] = []
    with inf_path.open("r", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if not s:
                continue
            records.append(json.loads(s))

    # Group records:
    # - target records keyed by (contrast_id, split_id, mode)
    # - shared control records keyed by (control_group_key, split_id, mode, control_arm)
    target_groups: dict[tuple[str, str, str], list[dict[str, Any]]] = defaultdict(list)
    control_groups: dict[tuple[str, str, str, str], list[dict[str, Any]]] = defaultdict(list)
    contrast_to_ctrl_key: dict[str, str] = {}

    for rec in records:
        cid = str(rec["contrast_id"])
        cgk = str(rec["control_group_key"])
        sp = str(rec["split_id"])
        mode = str(rec["mode"])
        arm = str(rec["control_arm"])
        contrast_to_ctrl_key[cid] = cgk
        if arm == "target":
            target_groups[(cid, sp, mode)].append(rec)
        else:
            control_groups[(cgk, sp, mode, arm)].append(rec)

    # Cache GT DEGs and baselines per (contrast_id, split_id)
    gt_cache: dict[tuple[str, str], pd.DataFrame] = {}
    base_cache: dict[tuple[str, str], dict[str, Any]] = {}

    def _get_gt(cid: str, sp: str) -> pd.DataFrame:
        key = (cid, sp)
        if key not in gt_cache:
            gt_cache[key] = pd.read_parquet(deg_dir / f"{cid}__{sp}.parquet")
        return gt_cache[key]

    def _get_base(cid: str, sp: str) -> dict[str, Any]:
        key = (cid, sp)
        if key not in base_cache:
            base_cache[key] = json.loads((base_dir / f"{cid}__{sp}.json").read_text(encoding="utf-8"))
        return base_cache[key]

    # Consensus lookup for controls: (cgk, sp, mode, arm) -> (cons_up, cons_dn, stability)
    ctrl_consensus: dict[tuple[str, str, str, str], tuple[list[str], list[str], dict[str, Any]]] = {}
    for k, recs in control_groups.items():
        runs = [(r.get("up_genes", []), r.get("down_genes", [])) for r in recs if not r.get("parse_failed", False)]
        stab = compute_repeat_stability(runs, min_recall=0.60)
        ctrl_consensus[k] = (stab["consensus_up"], stab["consensus_down"], stab)

    # 1. Per-(contrast, split, mode) metrics for target + matched baselines
    per_split_rows: list[dict[str, Any]] = []
    active_gating_rows: list[dict[str, Any]] = []
    # Store consensus predictions for Systema & inflammation shift: (mode, cgk, sp, cid) -> (up, dn)
    target_consensus_map: dict[tuple[str, str, str], tuple[list[str], list[str]]] = {}

    for (cid, sp, mode), recs in sorted(target_groups.items()):
        gt_df = _get_gt(cid, sp)
        base_payload = _get_base(cid, sp)
        meta = contrast_meta[cid]
        cgk = contrast_to_ctrl_key[cid]

        valid_recs = [r for r in recs if not r.get("parse_failed", False)]
        runs = [(r.get("up_genes", []), r.get("down_genes", [])) for r in valid_recs]
        stab = compute_repeat_stability(runs, min_recall=0.60)
        c_up = stab["consensus_up"]
        c_dn = stab["consensus_down"]
        target_consensus_map[(cid, sp, mode)] = (c_up, c_dn)

        # Prompt-visible expressed candidate vocabulary (Source ∪ Mean Global genes)
        src_vocab = list(base_payload.get("source_genes", []))
        if mode.startswith("mode_b_"):
            ref_key_vocab = mode.replace("mode_b_", "")
            mg_vocab = list(base_payload.get("mode_b_genes", {}).get(ref_key_vocab, []))
        else:
            mg_vocab = src_vocab
        candidate_vocab = list(dict.fromkeys([*src_vocab, *mg_vocab]))

        # Primary metrics on R=5 consensus
        sa = compute_sign_accuracy(c_up, c_dn, gt_df, ks=(20, 50, 100))
        ws = compute_weighted_spearman(c_up, c_dn, gt_df)
        dr = compute_de_recovery_metrics(c_up, c_dn, gt_df, candidate_genes=candidate_vocab, top_k=50)
        pw = compute_pathway_nes_concordance(c_up, c_dn, gt_df, min_genes=4)

        # Also mean single-seed metrics across R repeats
        seed_sa50 = [compute_sign_accuracy(u, d, gt_df, ks=(50,))["sign_acc_top50"] for u, d in runs]
        seed_ws = [compute_weighted_spearman(u, d, gt_df)["weighted_spearman"] for u, d in runs]

        row: dict[str, Any] = {
            "cohort": meta["cohort"],
            "contrast_id": cid,
            "control_group_key": cgk,
            "compound_id": meta["compound_id"],
            "leakage_tier": meta["leakage_tier"],
            "tier_group": _canonical_tier_group(meta["leakage_tier"]),
            "benchmark_role": meta["benchmark_role"],
            "split_id": sp,
            "mode": mode,
            "n_repeats_total": len(recs),
            "n_repeats_valid": len(valid_recs),
            "parse_fail_rate": float(1.0 - len(valid_recs) / max(len(recs), 1)),
            "mean_gen_tokens": float(np.mean([r.get("generated_tokens", 0) for r in recs])),
            "mean_n_up": float(np.mean([len(u) for u, _ in runs])) if runs else 0.0,
            "mean_n_down": float(np.mean([len(d) for _, d in runs])) if runs else 0.0,
            "n_consensus_up": stab["n_consensus_up"],
            "n_consensus_down": stab["n_consensus_down"],
            "mean_pairwise_jaccard": stab["mean_pairwise_jaccard"],
            "mean_pairwise_jaccard_top50": stab["mean_pairwise_jaccard_top50"],
            "kendall_w": stab["kendall_w"],
            "seed_mean_sign_acc_top50": float(np.nanmean(seed_sa50)) if seed_sa50 else float("nan"),
            "seed_mean_weighted_spearman": float(np.nanmean(seed_ws)) if seed_ws else float("nan"),
            **sa,
            **ws,
            **dr,
            "pathway_nes_spearman": pw["pathway_nes_spearman"],
            "pathway_sign_acc": pw["pathway_sign_acc"],
            "n_modules_tested": pw["n_modules_tested"],
        }

        # Evaluate matched control arms (random_smiles_control, cell_context_null, vorinostat_positive_control)
        for ctrl_arm in ("random_smiles_control", "cell_context_null", "vorinostat_positive_control"):
            ckey = (cgk, sp, mode, ctrl_arm)
            if ckey in ctrl_consensus:
                cu, cd, _ = ctrl_consensus[ckey]
                c_sa = compute_sign_accuracy(cu, cd, gt_df, ks=(50,))
                c_ws = compute_weighted_spearman(cu, cd, gt_df)
                c_dr = compute_de_recovery_metrics(cu, cd, gt_df, candidate_genes=candidate_vocab, top_k=50)
                row[f"{ctrl_arm}__sign_acc_top50"] = c_sa["sign_acc_top50"]
                row[f"{ctrl_arm}__weighted_spearman"] = c_ws["weighted_spearman"]
                row[f"{ctrl_arm}__de_precision_at_50"] = c_dr["de_precision_at_50"]
                row[f"{ctrl_arm}__de_enrichment_or_at_50"] = c_dr["de_enrichment_or_at_50"]
                row[f"{ctrl_arm}__de_auroc_expressed_vocab"] = c_dr["de_auroc_expressed_vocab"]
                row[f"{ctrl_arm}__de_auprc"] = c_dr["de_auprc"]
                row[f"{ctrl_arm}__de_auroc"] = c_dr["de_auroc_full_genome_deprecated"]
            else:
                row[f"{ctrl_arm}__sign_acc_top50"] = float("nan")
                row[f"{ctrl_arm}__weighted_spearman"] = float("nan")
                row[f"{ctrl_arm}__de_precision_at_50"] = float("nan")
                row[f"{ctrl_arm}__de_enrichment_or_at_50"] = float("nan")
                row[f"{ctrl_arm}__de_auroc_expressed_vocab"] = float("nan")
                row[f"{ctrl_arm}__de_auprc"] = float("nan")
                row[f"{ctrl_arm}__de_auroc"] = float("nan")

        # Evaluate zero-parameter baselines (baseline_mean_rank, baseline_var_rank)
        for bname in ("baseline_mean_rank", "baseline_var_rank"):
            bgenes = base_payload.get("baselines", {}).get(bname, [])
            bres = _evaluate_zero_param_baseline(bgenes, gt_df, candidate_genes=candidate_vocab)
            row[f"{bname}__de_auroc"] = bres["de_auroc"]
            row[f"{bname}__de_auprc"] = bres["de_auprc"]
            row[f"{bname}__de_precision_at_50"] = bres["de_precision_at_50"]
            row[f"{bname}__de_recall_at_50"] = bres["de_recall_at_50"]
            row[f"{bname}__de_enrichment_or_at_50"] = bres["de_enrichment_or_at_50"]
            row[f"{bname}__de_auroc_expressed_vocab"] = bres["de_auroc_expressed_vocab"]
            row[f"{bname}__sign_acc_top50"] = bres["sign_acc_top50"]

        # Evaluate static Mean Global baseline
        mg_res = _evaluate_mean_global_baseline(mode, gt_df, ref_deltas, candidate_genes=candidate_vocab)
        row["mean_global_baseline__sign_acc_top50"] = mg_res["sign_acc_top50"]
        row["mean_global_baseline__weighted_spearman"] = mg_res["weighted_spearman"]
        row["mean_global_baseline__de_precision_at_50"] = mg_res["de_precision_at_50"]
        row["mean_global_baseline__de_enrichment_or_at_50"] = mg_res["de_enrichment_or_at_50"]
        row["mean_global_baseline__de_auroc_expressed_vocab"] = mg_res["de_auroc_expressed_vocab"]
        row["mean_global_baseline__de_auprc"] = mg_res["de_auprc"]
        row["mean_global_baseline__de_auroc"] = mg_res["de_auroc"]

        per_split_rows.append(row)

        # Stage-1 Active-Token gating check for Mode B modes
        if mode.startswith("mode_b_"):
            ref_key = mode.replace("mode_b_", "")
            if ref_key in ref_deltas:
                diag = compute_active_token_gating_diagnostics(c_up, c_dn, gt_df, ref_deltas[ref_key])
                active_gating_rows.append(
                    {
                        "cohort": meta["cohort"],
                        "contrast_id": cid,
                        "tier_group": _canonical_tier_group(meta["leakage_tier"]),
                        "split_id": sp,
                        "mode": mode,
                        **diag,
                    }
                )

    per_split_df = pd.DataFrame(per_split_rows)
    per_split_df.to_csv(out_tables_dir / "per_split_metrics.csv", index=False)

    active_gating_df = pd.DataFrame(active_gating_rows)
    active_gating_df.to_csv(out_tables_dir / "active_token_gating.csv", index=False)

    # 2. Aggregate to contrast-level (mean across Split-Control splits to avoid split pseudoreplication)
    numeric_cols = per_split_df.select_dtypes(include=[np.number]).columns.tolist()
    group_cols = ["cohort", "contrast_id", "control_group_key", "compound_id", "leakage_tier", "tier_group", "benchmark_role", "mode"]
    per_contrast_df = per_split_df.groupby(group_cols, as_index=False)[numeric_cols].mean()
    per_contrast_df.to_csv(out_tables_dir / "per_contrast_metrics.csv", index=False)

    # 3. 3-Tier Leakage-Aware Stratification (per calibration mode)
    tier_tables: list[pd.DataFrame] = []
    for mode_name, sub_c in per_contrast_df.groupby("mode"):
        tdf = stratify_by_leakage_tier(sub_c)
        tdf.insert(0, "mode", mode_name)
        tier_tables.append(tdf)
    tier_df = pd.concat(tier_tables, ignore_index=True) if tier_tables else pd.DataFrame()
    tier_df.to_csv(out_tables_dir / "tier_stratified_metrics.csv", index=False)

    # 4. Paired Permutation Tests vs All Baselines (both All Contrasts and Strict Zero-Shot Tier 3)
    baseline_specs = [
        ("random_smiles_control", "sign_acc_top50", "random_smiles_control__sign_acc_top50"),
        ("random_smiles_control", "weighted_spearman", "random_smiles_control__weighted_spearman"),
        ("random_smiles_control", "de_precision_at_50", "random_smiles_control__de_precision_at_50"),
        ("cell_context_null", "sign_acc_top50", "cell_context_null__sign_acc_top50"),
        ("cell_context_null", "weighted_spearman", "cell_context_null__weighted_spearman"),
        ("mean_global_baseline", "sign_acc_top50", "mean_global_baseline__sign_acc_top50"),
        ("mean_global_baseline", "weighted_spearman", "mean_global_baseline__weighted_spearman"),
        ("baseline_mean_rank", "de_precision_at_50", "baseline_mean_rank__de_precision_at_50"),
        ("baseline_mean_rank", "de_enrichment_or_at_50", "baseline_mean_rank__de_enrichment_or_at_50"),
        ("baseline_var_rank", "de_precision_at_50", "baseline_var_rank__de_precision_at_50"),
        ("baseline_var_rank", "de_enrichment_or_at_50", "baseline_var_rank__de_enrichment_or_at_50"),
        ("vorinostat_positive_control", "weighted_spearman", "vorinostat_positive_control__weighted_spearman"),
        ("vorinostat_positive_control", "de_precision_at_50", "vorinostat_positive_control__de_precision_at_50"),
    ]
    comp_rows: list[dict[str, Any]] = []
    for scope_name, scope_mask in [
        ("all_contrasts", per_contrast_df["contrast_id"].notna()),
        ("tier3_strict_zero_shot", per_contrast_df["tier_group"] == "tier3_strict_zero_shot"),
    ]:
        scoped = per_contrast_df.loc[scope_mask]
        for mode_name, sub_m in scoped.groupby("mode"):
            for base_name, t_col, b_col in baseline_specs:
                if t_col not in sub_m.columns or b_col not in sub_m.columns:
                    continue
                res = paired_permutation_test(sub_m[t_col].to_numpy(), sub_m[b_col].to_numpy(), n_perm=n_perm, seed=42)
                if res["n_pairs"] == 0:
                    continue
                comp_rows.append(
                    {
                        "scope": scope_name,
                        "mode": mode_name,
                        "baseline": base_name,
                        "metric": t_col,
                        **res,
                    }
                )
    baseline_comp_df = pd.DataFrame(comp_rows)
    baseline_comp_df.to_csv(out_tables_dir / "baseline_comparisons.csv", index=False)

    # 5. Systema-style Off-Diagonal Specificity & MRR per multi-compound control_group_key × mode
    systema_rows: list[dict[str, Any]] = []
    for (mode_name, cgk), sub_g in per_split_df.groupby(["mode", "control_group_key"]):
        contrasts_in_group = sorted(sub_g["contrast_id"].unique())
        if len(contrasts_in_group) < 2:
            continue
        splits_in_group = sorted(sub_g["split_id"].unique())
        for metric_name in ("weighted_spearman", "sign_acc_top50"):
            split_results: list[dict[str, Any]] = []
            for sp in splits_in_group:
                pred_map = {}
                gt_map = {}
                for cid in contrasts_in_group:
                    if (cid, sp, mode_name) in target_consensus_map:
                        pred_map[cid] = target_consensus_map[(cid, sp, mode_name)]
                        gt_map[cid] = _get_gt(cid, sp)
                if len(pred_map) >= 2:
                    split_results.append(
                        compute_systema_specificity(pred_map, gt_map, metric=metric_name, n_perm=min(n_perm, 2000), seed=42)
                    )
            if split_results:
                systema_rows.append(
                    {
                        "control_group_key": cgk,
                        "mode": mode_name,
                        "metric": metric_name,
                        "n_compounds": split_results[0]["n_compounds"],
                        "n_splits": len(split_results),
                        "diag_mean": float(np.nanmean([r["diag_mean"] for r in split_results])),
                        "off_diag_mean": float(np.nanmean([r["off_diag_mean"] for r in split_results])),
                        "specificity_margin": float(np.nanmean([r["specificity_margin"] for r in split_results])),
                        "mrr": float(np.nanmean([r["mrr"] for r in split_results])),
                        "top1_acc": float(np.nanmean([r["top1_acc"] for r in split_results])),
                        "perm_p_value_mean": float(np.nanmean([r["perm_p_value"] for r in split_results])),
                    }
                )
    systema_df = pd.DataFrame(systema_rows)
    systema_df.to_csv(out_tables_dir / "systema_specificity.csv", index=False)

    # 6. Inflammatory Context Shift Evaluation (GSE312490 Primary; GSE135428 Auxiliary)
    inflammation_pairs = [
        ("GSE312490_WT_vs_NEC_UrolithinA", "primary_human_enteroid", "GSE312490__enteroid_WT_urolithin_a", "GSE312490__enteroid_NEC_urolithin_a"),
        ("GSE135428_LiverMPS_NoTCell_vs_TregTh17_SCFA", "secondary_liver_mps_auxiliary", "GSE135428__LiverMPS_SCFA_no_tcell", "GSE135428__LiverMPS_SCFA_with_TregTh17"),
    ]
    inflammation_results: list[dict[str, Any]] = []
    for pair_id, role, cid_uninf, cid_inf in inflammation_pairs:
        for mode_name in sorted(per_contrast_df["mode"].unique()):
            splits_u = sorted({sp for (c, sp, m) in target_consensus_map if c == cid_uninf and m == mode_name})
            splits_i = sorted({sp for (c, sp, m) in target_consensus_map if c == cid_inf and m == mode_name})
            common_sp = sorted(set(splits_u) & set(splits_i))
            if not common_sp:
                continue
            sp_shifts = [
                compute_inflammation_context_shift(
                    target_consensus_map[(cid_uninf, sp, mode_name)],
                    target_consensus_map[(cid_inf, sp, mode_name)],
                    _get_gt(cid_uninf, sp),
                    _get_gt(cid_inf, sp),
                )
                for sp in common_sp
            ]
            inflammation_results.append(
                {
                    "pair_id": pair_id,
                    "role": role,
                    "mode": mode_name,
                    "n_splits": len(sp_shifts),
                    "uninflamed_weighted_spearman": float(np.nanmean([s["uninflamed_weighted_spearman"] for s in sp_shifts])),
                    "inflamed_weighted_spearman": float(np.nanmean([s["inflamed_weighted_spearman"] for s in sp_shifts])),
                    "delta_delta_spearman": float(np.nanmean([s["delta_delta_spearman"] for s in sp_shifts])),
                    "delta_delta_sign_acc": float(np.nanmean([s["delta_delta_sign_acc"] for s in sp_shifts])),
                    "n_shared_genes_mean": float(np.mean([s["n_shared_genes"] for s in sp_shifts])),
                    "split_0_sentinels": sp_shifts[0]["sentinels"],
                }
            )
    pd.DataFrame([{k: v for k, v in r.items() if k != "split_0_sentinels"} for r in inflammation_results]).to_csv(
        out_tables_dir / "inflammation_context_shift.csv", index=False
    )

    # 7. Assemble JSON Summary & Strictly Factual Markdown Summary
    mode_overview: list[dict[str, Any]] = []
    for mode_name, sub_m in per_contrast_df.groupby("mode"):
        t3 = sub_m.loc[sub_m["tier_group"] == "tier3_strict_zero_shot"]
        mode_overview.append(
            {
                "mode": mode_name,
                "n_contrasts": int(len(sub_m)),
                "all_sign_acc_top50": float(sub_m["sign_acc_top50"].mean()),
                "all_weighted_spearman": float(sub_m["weighted_spearman"].mean()),
                "all_de_precision_at_50": float(sub_m["de_precision_at_50"].mean()),
                "all_de_recall_at_50": float(sub_m["de_recall_at_50"].mean()),
                "all_de_enrichment_or_at_50": float(sub_m["de_enrichment_or_at_50"].mean()),
                "all_de_auroc_expressed_vocab": float(sub_m["de_auroc_expressed_vocab"].mean()),
                "all_de_auprc": float(sub_m["de_auprc"].mean()),
                "all_pathway_nes_spearman": float(sub_m["pathway_nes_spearman"].mean()),
                "all_jaccard": float(sub_m["mean_pairwise_jaccard"].mean()),
                "all_kendall_w": float(sub_m["kendall_w"].mean()),
                "tier3_n": int(len(t3)),
                "tier3_sign_acc_top50": float(t3["sign_acc_top50"].mean()) if len(t3) else float("nan"),
                "tier3_weighted_spearman": float(t3["weighted_spearman"].mean()) if len(t3) else float("nan"),
                "tier3_de_precision_at_50": float(t3["de_precision_at_50"].mean()) if len(t3) else float("nan"),
                "tier3_de_enrichment_or_at_50": float(t3["de_enrichment_or_at_50"].mean()) if len(t3) else float("nan"),
                "tier3_de_auroc_expressed_vocab": float(t3["de_auroc_expressed_vocab"].mean()) if len(t3) else float("nan"),
                "tier3_de_auprc": float(t3["de_auprc"].mean()) if len(t3) else float("nan"),
            }
        )

    summary_payload: dict[str, Any] = {
        "n_records_loaded": len(records),
        "parse_fail_records": int(sum(1 for r in records if r.get("parse_failed", False))),
        "parse_success_rate_mean": float(np.mean([r.get("parse_success_rate", 0.0) for r in records])) if records else 0.0,
        "generated_tokens_min": int(min(r.get("generated_tokens", 0) for r in records)) if records else 0,
        "generated_tokens_median": int(np.median([r.get("generated_tokens", 0) for r in records])) if records else 0,
        "generated_tokens_max": int(max(r.get("generated_tokens", 0) for r in records)) if records else 0,
        "mode_overview": mode_overview,
        "inflammation_context_shift": inflammation_results,
        "output_tables_dir": str(out_tables_dir),
    }
    (out_tables_dir / "gate1_eval_summary.json").write_text(
        json.dumps(summary_payload, indent=2, ensure_ascii=False),
        encoding="utf-8",
    )

    if markdown_report_path is not None:
        md = _render_factual_markdown(
            summary_payload=summary_payload,
            mode_overview=mode_overview,
            tier_df=tier_df,
            baseline_comp_df=baseline_comp_df,
            systema_df=systema_df,
            active_gating_df=active_gating_df,
            per_contrast_df=per_contrast_df,
            inflammation_results=inflammation_results,
        )
        markdown_report_path.parent.mkdir(parents=True, exist_ok=True)
        markdown_report_path.write_text(md, encoding="utf-8")

    return summary_payload


def _render_factual_markdown(
    summary_payload: dict[str, Any],
    mode_overview: list[dict[str, Any]],
    tier_df: pd.DataFrame,
    baseline_comp_df: pd.DataFrame,
    systema_df: pd.DataFrame,
    active_gating_df: pd.DataFrame,
    per_contrast_df: pd.DataFrame,
    inflammation_results: list[dict[str, Any]],
) -> str:
    lines: list[str] = [
        "# Gate 1 Quantitative Evaluation Summary (Factual Metrics Only)",
        "",
        "> **Scope Notice:** This document reports objective quantitative metrics and statistical tests only. "
        "Final Gate 1 Go / Pivot / Switch judgment is reserved for an independent clean-session **Gemini 4 Carbon (High)** Critic audit.",
        "> **Metric Audit Fixes Applied (PIVOT-B Step B1):** (1) `DE AUPRC` now uses exact analytical tie-averaged AP, eliminating the `mergesort` `padj`-order tie leakage detected by the Gate 1 Critic audit; "
        "(2) Full-genome zero-padded `DE AUROC` (algebraically capped near `~0.51` under `max_new_tokens=512`) is deprecated in primary tables and replaced by Top-50 `Precision@50`, `Recall@50`, `Fisher Enrichment OR@50`, and `Expressed-Vocab AUROC`.",
        "",
        "## 1. Inference Telemetry & Parse Integrity",
        f"- **Inference records evaluated:** `{summary_payload['n_records_loaded']}`",
        f"- **Parse-failed records:** `{summary_payload['parse_fail_records']}`",
        f"- **Mean `+GENE`/`-GENE` parse success rate:** `{_fmt(summary_payload['parse_success_rate_mean'], 6)}`",
        f"- **Generated tokens (`min / median / max`):** `{summary_payload['generated_tokens_min']} / {summary_payload['generated_tokens_median']} / {summary_payload['generated_tokens_max']}`",
        f"- **Output tables directory:** `{summary_payload['output_tables_dir']}`",
        "",
        "## 2. Calibration Mode Overview (Mode A vs Mode B)",
        "| Mode | Contrasts | All SignAcc@50 | All W-Spearman | All Prec@50 | All Fisher OR@50 | All Vocab AUROC | All Tie-Avg AUPRC | Pathway NES r | R=5 Jaccard | Kendall's W | Tier 3 n | Tier 3 SignAcc@50 | Tier 3 W-Spearman |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for m in mode_overview:
        lines.append(
            f"| `{m['mode']}` | {m['n_contrasts']} | {_fmt(m['all_sign_acc_top50'])} | {_fmt(m['all_weighted_spearman'])} | "
            f"{_fmt(m['all_de_precision_at_50'])} | {_fmt(m['all_de_enrichment_or_at_50'], 2)} | {_fmt(m['all_de_auroc_expressed_vocab'])} | "
            f"{_fmt(m['all_de_auprc'])} | {_fmt(m['all_pathway_nes_spearman'])} | {_fmt(m['all_jaccard'])} | {_fmt(m['all_kendall_w'])} | "
            f"{m['tier3_n']} | {_fmt(m['tier3_sign_acc_top50'])} | {_fmt(m['tier3_weighted_spearman'])} |"
        )

    lines += [
        "",
        "## 3. 3-Tier Leakage-Aware Stratification (Lin et al. 2026)",
        "| Mode | Tier Group | n | SignAcc@20 | SignAcc@50 | SignAcc@100 | W-Spearman | Prec@50 | Rec@50 | Fisher OR@50 | Vocab AUROC | Tie-Avg AUPRC | Pathway NES r | Jaccard | Kendall's W |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for _, r in tier_df.iterrows():
        lines.append(
            f"| `{r['mode']}` | `{r['tier_group']}` | {int(r['n_contrasts'])} | "
            f"{_fmt(r.get('sign_acc_top20_mean'))} | {_fmt(r.get('sign_acc_top50_mean'))} | {_fmt(r.get('sign_acc_top100_mean'))} | "
            f"{_fmt(r.get('weighted_spearman_mean'))} | {_fmt(r.get('de_precision_at_50_mean'))} | {_fmt(r.get('de_recall_at_50_mean'))} | "
            f"{_fmt(r.get('de_enrichment_or_at_50_mean'), 2)} | {_fmt(r.get('de_auroc_expressed_vocab_mean'))} | {_fmt(r.get('de_auprc_mean'))} | "
            f"{_fmt(r.get('pathway_nes_spearman_mean'))} | {_fmt(r.get('mean_pairwise_jaccard_mean'))} | {_fmt(r.get('kendall_w_mean'))} |"
        )

    lines += [
        "",
        "## 4. Baseline Comparisons & Paired Permutation Tests (Contrast-Level)",
        "| Scope | Mode | Baseline | Metric | n | Target Mean | Baseline Mean | Diff | p (greater) | p (two-sided) |",
        "|---|---|---|---|---:|---:|---:|---:|---:|---:|",
    ]
    for _, r in baseline_comp_df.iterrows():
        lines.append(
            f"| `{r['scope']}` | `{r['mode']}` | `{r['baseline']}` | `{r['metric']}` | {int(r['n_pairs'])} | "
            f"{_fmt(r['target_mean'])} | {_fmt(r['baseline_mean'])} | {_fmt(r['mean_diff'])} | "
            f"{_fmt(r['p_value_greater'], 4)} | {_fmt(r['p_value_two_sided'], 4)} |"
        )

    lines += [
        "",
        "## 5. Systema-Style Off-Diagonal Cross-Compound Specificity & MRR",
        "| Control System | Mode | Metric | Compounds | Splits | Diag Mean | Off-Diag Mean | Margin | MRR | Top-1 Acc | Perm p |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for _, r in systema_df.iterrows():
        lines.append(
            f"| `{r['control_group_key']}` | `{r['mode']}` | `{r['metric']}` | {int(r['n_compounds'])} | {int(r['n_splits'])} | "
            f"{_fmt(r['diag_mean'])} | {_fmt(r['off_diag_mean'])} | {_fmt(r['specificity_margin'])} | "
            f"{_fmt(r['mrr'])} | {_fmt(r['top1_acc'])} | {_fmt(r['perm_p_value_mean'], 4)} |"
        )

    lines += [
        "",
        "## 6. Stage-1 Active-Token Gating Diagnostic (`mean_delta_global` Inflation Audit; Mane 2026)",
        "| Mode | Splits Audited | Unfiltered `mean_delta` r | Stage-1 Active r | `mean_delta` on Active r | Stage-1 vs `mean_delta` Sign Agree | Inflation Gap |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ]
    if not active_gating_df.empty:
        for mode_name, sub_a in active_gating_df.groupby("mode"):
            lines.append(
                f"| `{mode_name}` | {len(sub_a)} | {_fmt(sub_a['unfiltered_mean_delta_spearman'].mean())} | "
                f"{_fmt(sub_a['stage1_active_spearman'].mean())} | {_fmt(sub_a['mean_delta_on_active_spearman'].mean())} | "
                f"{_fmt(sub_a['stage1_vs_mean_delta_sign_agreement'].mean())} | {_fmt(sub_a['inflation_gap_mean_delta_minus_stage1'].mean())} |"
            )

    lines += [
        "",
        "## 7. Inflammatory Context Shift (`GSE312490` Primary & `GSE135428` Auxiliary)",
        "| Pair | Role | Mode | Splits | Uninflamed W-Spearman | Inflamed W-Spearman | Delta-Delta r | Delta-Delta SignAcc |",
        "|---|---|---|---:|---:|---:|---:|---:|",
    ]
    for r in inflammation_results:
        lines.append(
            f"| `{r['pair_id']}` | `{r['role']}` | `{r['mode']}` | {r['n_splits']} | "
            f"{_fmt(r['uninflamed_weighted_spearman'])} | {_fmt(r['inflamed_weighted_spearman'])} | "
            f"{_fmt(r['delta_delta_spearman'])} | {_fmt(r['delta_delta_sign_acc'])} |"
        )

    lines += [
        "",
        "## 8. Per-Contrast Breakdown (Mode A & Mode B Tahoe)",
        "| Contrast | Tier | Mode | SignAcc@20 | SignAcc@50 | W-Spearman | Prec@50 | Fisher OR@50 | Vocab AUROC | Tie-Avg AUPRC | Pathway NES r | Jaccard | Kendall's W | RandSMILES W-r | CtxNull W-r |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    sub_show = per_contrast_df.loc[per_contrast_df["mode"].isin(["mode_a_zero_shift", "mode_b_tahoe"])]
    for _, r in sub_show.sort_values(["mode", "cohort", "contrast_id"]).iterrows():
        lines.append(
            f"| `{r['contrast_id']}` | `{r['tier_group']}` | `{r['mode']}` | "
            f"{_fmt(r['sign_acc_top20'])} | {_fmt(r['sign_acc_top50'])} | {_fmt(r['weighted_spearman'])} | "
            f"{_fmt(r['de_precision_at_50'])} | {_fmt(r['de_enrichment_or_at_50'], 2)} | {_fmt(r['de_auroc_expressed_vocab'])} | {_fmt(r['de_auprc'])} | "
            f"{_fmt(r['pathway_nes_spearman'])} | {_fmt(r['mean_pairwise_jaccard'])} | {_fmt(r['kendall_w'])} | "
            f"{_fmt(r.get('random_smiles_control__weighted_spearman'))} | {_fmt(r.get('cell_context_null__weighted_spearman'))} |"
        )
    lines.append("")
    return "\n".join(lines)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Evaluate Gate 1 CellGemma inference outputs against Split-Control Ground Truth DEGs.")
    parser.add_argument("--processed-dir", type=Path, default=DEFAULT_PROCESSED_DIR)
    parser.add_argument("--ref-dir", type=Path, default=DEFAULT_REF_DIR)
    parser.add_argument("--inference-jsonl", type=Path, default=None)
    parser.add_argument("--markdown-report", type=Path, default=DEFAULT_MARKDOWN_REPORT)
    parser.add_argument("--n-perm", type=int, default=10000)
    args = parser.parse_args(argv)

    summary = evaluate_gate1_directory(
        processed_dir=args.processed_dir,
        ref_dir=args.ref_dir,
        inference_jsonl=args.inference_jsonl,
        markdown_report_path=args.markdown_report,
        n_perm=args.n_perm,
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
