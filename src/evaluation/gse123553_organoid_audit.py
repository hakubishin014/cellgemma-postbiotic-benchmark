"""Local CPU audit of GSE123553 (primary human colon organoids EpOCs vs d-EpOCs x butyrate time course).

Uses the GEO GC-RMA normalized Series Matrix (GPL20650 Brainarray Entrez CDF) to quantify:
  1. Donor-paired empirical Bayes moderated differential expression (Smyth 2004 limma-style
     variance shrinkage, strictly at donor level n=3..4 to eliminate pseudoreplication) across
     undifferentiated stem organoids (EpOCs) and differentiated organoids (d-EpOCs),
     0.5 mM and 5 mM butyrate, at 1h, 3h, 6h, and 24h.
  2. Butyrate-response trajectories of canonical colonic epithelial / HDAC / metabolic sentinel
     genes (SLC16A1, ABCG2, ACADS, FFAR2, H1-0, CDKN1A, MYC, CCND1, MKI67, MUC2, SLC26A3, DHRS2)
     and GUT_PATHWAY_MODULES NES scores.
  3. Directional concordance (genome-wide Spearman r, top-200 DEG sign agreement, pathway NES r)
     against frozen Gate 1 RNA-seq ground-truth benchmarks (GSE200309, GSE298547, GSE198478),
     testing whether acute (1h-6h) vs late (24h) transcriptional divergence replicates in primary
     non-cancer human colonic epithelium.
"""

from __future__ import annotations

import argparse
from collections import defaultdict
import gzip
import io
import json
import math
from pathlib import Path
import re
from typing import Any, Sequence

import numpy as np
import pandas as pd
from scipy import optimize, special, stats

from src.evaluation.eval_gate1 import GUT_PATHWAY_MODULES, _compute_module_mean_z


DEFAULT_SERIES_MATRIX = Path(
    "data/gate1_benchmarks/GSE123553/GSE123553_series_matrix.txt.gz"
)
DEFAULT_METADATA = Path(
    "data/gate1_benchmarks/GSE123553/GSE123553_sample_metadata.tsv"
)
DEFAULT_GPL_SOFT = Path("data/reference/GPL20650_family.soft.gz")
DEFAULT_HGNC = Path("data/reference/hgnc_complete_set.txt")
DEFAULT_GT_DEG_DIR = Path("data/gate1_processed/ground_truth_degs")
DEFAULT_OUTPUT_DIR = Path("data/gate1_processed/gse123553_audit")
DEFAULT_REPORT_MD = Path("docs/GSE123553_ORGANOID_AUDIT.md")

ORGANOID_SENTINEL_GENES: tuple[str, ...] = (
    "SLC16A1",
    "ABCG2",
    "ACADS",
    "FFAR2",
    "H1-0",
    "CDKN1A",
    "DHRS2",
    "MYC",
    "CCND1",
    "MKI67",
    "MUC2",
    "SLC26A3",
    "CA1",
    "CA2",
    "FABP1",
    "KRT20",
    "PPARG",
    "GADD45A",
)

TIMEPOINT_ORDER: tuple[str, ...] = ("1h", "3h", "6h", "24h")
CONC_ORDER: tuple[str, ...] = ("0.5mM", "5mM")
STATE_ORDER: tuple[str, ...] = ("EpOCs", "d-EpOCs")


def _open_text(path: Path):
    return gzip.open(path, "rt", encoding="utf-8", errors="replace") if path.suffix == ".gz" else path.open("r", encoding="utf-8", errors="replace")


def parse_gse123553_metadata(metadata_path: Path) -> pd.DataFrame:
    """Parse GSE123553_sample_metadata.tsv into structured donor/state/timepoint/conc columns."""
    df = pd.read_csv(metadata_path, sep="\t")
    rows: list[dict[str, str]] = []
    for _, row in df.iterrows():
        chars = str(row.get("characteristics", ""))

        def _extract(key: str) -> str:
            m = re.search(rf"{re.escape(key)}:\s*([^|]+)", chars)
            return m.group(1).strip() if m else ""

        donor = _extract("patient id")
        raw_state = _extract("differentiated_organoid")
        state = "d-EpOCs" if "d-EpOCs" in raw_state else "EpOCs"
        tp = _extract("stimulus_time")
        conc = _extract("stimulus_conc")
        rows.append(
            {
                "gsm_id": str(row["gsm_id"]).strip(),
                "title": str(row.get("title", "")).strip(),
                "donor": donor,
                "state": state,
                "raw_state": raw_state,
                "timepoint": tp,
                "conc": conc,
            }
        )
    return pd.DataFrame(rows)


def parse_series_matrix_expression(series_matrix_path: Path) -> pd.DataFrame:
    """Extract GC-RMA expression matrix between !series_matrix_table_begin and _end."""
    table_lines: list[str] = []
    in_table = False
    with _open_text(series_matrix_path) as fh:
        for line in fh:
            stripped = line.strip()
            if stripped == "!series_matrix_table_begin":
                in_table = True
                continue
            if stripped == "!series_matrix_table_end":
                break
            if in_table and stripped:
                table_lines.append(line)

    if not table_lines:
        raise ValueError(f"No expression table found in Series Matrix: {series_matrix_path}")

    df = pd.read_csv(io.StringIO("".join(table_lines)), sep="\t")
    df.columns = [str(c).strip().strip('"') for c in df.columns]
    id_col = df.columns[0]
    df[id_col] = df[id_col].astype(str).str.strip().str.strip('"')
    df = df.set_index(id_col)
    df.index.name = "probe_id"
    return df.apply(pd.to_numeric, errors="coerce")


def _parse_gpl20650_entrez_map(gpl_path: Path) -> dict[str, str]:
    """Parse GPL20650 platform table mapping probe ID -> NCBI Entrez Gene ID string."""
    in_table = False
    header: list[str] | None = None
    probe_to_entrez: dict[str, str] = {}
    with _open_text(gpl_path) as fh:
        for line in fh:
            s = line.rstrip("\r\n")
            if s == "!platform_table_begin":
                in_table = True
                continue
            if s == "!platform_table_end":
                break
            if not in_table:
                continue
            parts = s.split("\t")
            if header is None:
                header = [p.strip() for p in parts]
                id_idx = header.index("ID")
                entrez_idx = header.index("ENTREZ_GENE_ID")
                continue
            if len(parts) <= max(id_idx, entrez_idx):
                continue
            pid = parts[id_idx].strip()
            eid = parts[entrez_idx].strip()
            if pid and eid and eid.isdigit():
                probe_to_entrez[pid] = eid
    return probe_to_entrez


def map_gpl20650_to_hgnc(
    probe_expr: pd.DataFrame,
    gpl_path: Path,
    hgnc_path: Path,
) -> pd.DataFrame:
    """Map GPL20650 Entrez probes to approved protein-coding HGNC uppercase gene symbols.

    Duplicate probes mapping to the same HGNC symbol are collapsed deterministically by
    retaining the probe with the highest mean expression across samples.
    """
    probe_to_entrez = _parse_gpl20650_entrez_map(gpl_path)
    hgnc = pd.read_csv(
        hgnc_path,
        sep="\t",
        usecols=["symbol", "entrez_id", "locus_group", "status"],
        dtype=str,
        low_memory=False,
    )
    hgnc = hgnc[
        (hgnc["status"] == "Approved")
        & (hgnc["locus_group"] == "protein-coding gene")
        & hgnc["entrez_id"].notna()
    ].copy()
    hgnc["entrez_clean"] = hgnc["entrez_id"].str.replace(r"\.0$", "", regex=True).str.strip()
    hgnc["symbol_upper"] = hgnc["symbol"].str.strip().str.upper()
    entrez_to_sym = dict(zip(hgnc["entrez_clean"], hgnc["symbol_upper"]))

    mapped_rows: list[tuple[str, str, float]] = []
    row_means = probe_expr.mean(axis=1)
    for pid in probe_expr.index:
        eid = probe_to_entrez.get(str(pid))
        if eid is None and str(pid).endswith("_at") and str(pid)[:-3].isdigit():
            eid = str(pid)[:-3]
        if eid is None:
            continue
        sym = entrez_to_sym.get(eid)
        if sym is None:
            continue
        mval = float(row_means.loc[pid])
        if np.isfinite(mval):
            mapped_rows.append((str(pid), sym, mval))

    if not mapped_rows:
        raise ValueError("No GPL20650 probes mapped to protein-coding HGNC symbols.")

    map_df = pd.DataFrame(mapped_rows, columns=["probe_id", "gene", "mean_expr"])
    best_probes = (
        map_df.sort_values(["gene", "mean_expr", "probe_id"], ascending=[True, False, True])
        .drop_duplicates(subset=["gene"], keep="first")
    )
    out = probe_expr.loc[best_probes["probe_id"].tolist()].copy()
    out.index = pd.Index(best_probes["gene"].tolist(), name="gene")
    return out.sort_index()


def _bh_adjust(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR adjustment handling NaN values."""
    p = np.asarray(pvals, dtype=float)
    out = np.full_like(p, np.nan, dtype=float)
    finite = np.isfinite(p)
    m = int(np.sum(finite))
    if m == 0:
        return out
    pf = p[finite]
    order = np.argsort(pf)
    ranked = pf[order]
    adj = ranked * m / np.arange(1, m + 1, dtype=float)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    res = np.empty(m, dtype=float)
    res[order] = adj
    out[finite] = res
    return out


def _fit_f_dist_smyth(s2: np.ndarray, df: float) -> tuple[float, float]:
    """Smyth (2004) method-of-moments empirical Bayes F-distribution prior (d0, s0^2)."""
    pos = s2[np.isfinite(s2) & (s2 > 1e-12)]
    if len(pos) < 10 or df <= 0:
        return 0.0, float(np.nanmedian(pos)) if len(pos) else 1.0

    z = np.log(pos)
    e = z - special.digamma(df / 2.0) + math.log(df / 2.0)
    emean = float(np.mean(e))
    evar = float(np.var(e, ddof=1))
    target_trigamma = evar - float(special.polygamma(1, df / 2.0))

    if target_trigamma <= 1e-8:
        d0 = 1e4  # strong shrinkage toward common variance
    else:
        # Solve trigamma(d0 / 2) == target_trigamma
        def _obj(x: float) -> float:
            return float(special.polygamma(1, x) - target_trigamma)

        lo, hi = 1e-4, 1e5
        if _obj(lo) * _obj(hi) < 0:
            x_root = float(optimize.brentq(_obj, lo, hi, maxiter=200))
            d0 = 2.0 * x_root
        else:
            d0 = max(1.0, 2.0 / target_trigamma)

    s0_sq = float(math.exp(emean + float(special.digamma(d0 / 2.0)) - math.log(d0 / 2.0)))
    return float(d0), max(s0_sq, 1e-12)


def compute_donor_paired_ebayes_deg(
    gene_expr: pd.DataFrame,
    ctrl_by_donor: dict[str, str],
    trt_by_donor: dict[str, str],
) -> pd.DataFrame:
    """Compute donor-paired empirical Bayes moderated t-test (treated - control on log2 GC-RMA)."""
    shared_donors = sorted(set(ctrl_by_donor.keys()) & set(trt_by_donor.keys()))
    n_donors = len(shared_donors)
    if n_donors < 2:
        raise ValueError(f"Need >= 2 paired donors for donor-paired DEG, got {n_donors}")

    ctrl_cols = [ctrl_by_donor[d] for d in shared_donors]
    trt_cols = [trt_by_donor[d] for d in shared_donors]

    c_mat = gene_expr[ctrl_cols].to_numpy(dtype=float)
    t_mat = gene_expr[trt_cols].to_numpy(dtype=float)
    diffs = t_mat - c_mat  # log2(treated / control) on log2 GC-RMA scale

    mean_lfc = np.mean(diffs, axis=1)
    s2 = np.var(diffs, axis=1, ddof=1)
    df_res = float(n_donors - 1)
    d0, s0_sq = _fit_f_dist_smyth(s2, df_res)

    # Posterior moderated variance and moderated t-statistic (Smyth 2004)
    if d0 >= 1e4:
        s2_post = np.full_like(s2, s0_sq)
        df_total = 1e4
    else:
        s2_post = (d0 * s0_sq + df_res * s2) / (d0 + df_res)
        df_total = d0 + df_res

    se_post = np.sqrt(np.maximum(s2_post, 1e-12) / n_donors)
    mod_t = mean_lfc / se_post
    pvals = 2.0 * stats.t.sf(np.abs(mod_t), df=df_total)
    padj = _bh_adjust(pvals)

    out = pd.DataFrame(
        {
            "baseMean": np.mean(c_mat, axis=1),
            "log2FoldChange": mean_lfc,
            "lfcSE": se_post,
            "stat": mod_t,
            "pvalue": pvals,
            "padj": padj,
        },
        index=gene_expr.index.copy(),
    )
    out.index.name = "gene"
    out.attrs["n_donors"] = n_donors
    out.attrs["donors"] = shared_donors
    out.attrs["d0_prior"] = d0
    out.attrs["s0_sq_prior"] = s0_sq
    return out


def _load_rnaseq_gt_benchmarks(gt_deg_dir: Path) -> dict[str, pd.DataFrame]:
    """Load and split-average RNA-seq GT DEG tables for SCFA / HDACi contrasts in gt_deg_dir."""
    by_contrast: dict[str, list[Path]] = defaultdict(list)
    for fp in sorted(gt_deg_dir.glob("*.parquet")):
        stem = fp.stem
        if "__split_" not in stem:
            continue
        cid = stem.split("__split_")[0]
        if any(tok in cid.lower() for tok in ("butyrate", "propionate", "acetate", "entinostat")):
            by_contrast[cid].append(fp)

    out: dict[str, pd.DataFrame] = {}
    for cid, fps in sorted(by_contrast.items()):
        dfs = [pd.read_parquet(fp) for fp in fps]
        common_idx = dfs[0].index
        for d in dfs[1:]:
            common_idx = common_idx.intersection(d.index)
        stat_mean = np.mean([d.loc[common_idx, "stat"].to_numpy(dtype=float) for d in dfs], axis=0)
        lfc_mean = np.mean([d.loc[common_idx, "log2FoldChange"].to_numpy(dtype=float) for d in dfs], axis=0)
        padj_med = np.median([d.loc[common_idx, "padj"].to_numpy(dtype=float) for d in dfs], axis=0)
        avg = pd.DataFrame(
            {"log2FoldChange": lfc_mean, "stat": stat_mean, "padj": padj_med},
            index=pd.Index([str(g).upper() for g in common_idx], name="gene"),
        )
        out[cid] = avg[~avg.index.duplicated(keep="first")]
    return out


def _pathway_nes_vector(deg_df: pd.DataFrame) -> dict[str, float]:
    gmap = {str(g).upper(): float(v) for g, v in deg_df["stat"].items() if np.isfinite(v)}
    res: dict[str, float] = {}
    for m_name, m_genes in GUT_PATHWAY_MODULES.items():
        nes, n_hit = _compute_module_mean_z(gmap, m_genes)
        if n_hit >= 4 and np.isfinite(nes):
            res[m_name] = nes
    return res


def compute_cross_benchmark_concordance(
    organoid_degs: dict[str, pd.DataFrame],
    rnaseq_benchmarks: dict[str, pd.DataFrame],
) -> pd.DataFrame:
    """Compare primary organoid DEG vectors against frozen Gate 1 RNA-seq benchmark DEGs."""
    org_nes = {cid: _pathway_nes_vector(df) for cid, df in organoid_degs.items()}
    rna_nes = {cid: _pathway_nes_vector(df) for cid, df in rnaseq_benchmarks.items()}

    rows: list[dict[str, Any]] = []
    for org_id, org_df in organoid_degs.items():
        o_stat = org_df["stat"].astype(float)
        o_lfc = org_df["log2FoldChange"].astype(float)
        for rna_id, rna_df in rnaseq_benchmarks.items():
            shared = org_df.index.intersection(rna_df.index)
            if len(shared) < 20:
                continue
            ov = o_stat.loc[shared].to_numpy(dtype=float)
            rv = rna_df.loc[shared, "stat"].to_numpy(dtype=float)
            ol = o_lfc.loc[shared].to_numpy(dtype=float)
            rl = rna_df.loc[shared, "log2FoldChange"].to_numpy(dtype=float)

            rho_all, p_all = stats.spearmanr(ov, rv)
            rho_lfc, _ = stats.spearmanr(ol, rl)

            # Top-200 by organoid |stat|
            k_top = min(200, len(shared))
            idx_org_top = np.argsort(-np.abs(ov))[:k_top]
            nz_o = (ov[idx_org_top] != 0.0) & (rv[idx_org_top] != 0.0)
            sa_org_top = float(np.mean(np.sign(ov[idx_org_top][nz_o]) == np.sign(rv[idx_org_top][nz_o]))) if np.any(nz_o) else float("nan")

            # Top-200 by RNA-seq |stat|
            idx_rna_top = np.argsort(-np.abs(rv))[:k_top]
            nz_r = (ov[idx_rna_top] != 0.0) & (rv[idx_rna_top] != 0.0)
            sa_rna_top = float(np.mean(np.sign(ov[idx_rna_top][nz_r]) == np.sign(rv[idx_rna_top][nz_r]))) if np.any(nz_r) else float("nan")

            # Significant organoid DEGs (padj < 0.05 & |LFC| >= 0.5) sign agreement
            o_sig_mask = (org_df.loc[shared, "padj"].to_numpy(dtype=float) < 0.05) & (np.abs(ol) >= 0.5)
            n_sig = int(np.sum(o_sig_mask))
            if n_sig >= 3:
                nz_sig = o_sig_mask & (ov != 0.0) & (rv != 0.0)
                sa_sig = float(np.mean(np.sign(ov[nz_sig]) == np.sign(rv[nz_sig]))) if np.any(nz_sig) else float("nan")
            else:
                sa_sig = float("nan")

            # Pathway NES Spearman
            shared_mods = sorted(set(org_nes[org_id].keys()) & set(rna_nes[rna_id].keys()))
            if len(shared_mods) >= 4:
                p_rho, _ = stats.spearmanr(
                    [org_nes[org_id][m] for m in shared_mods],
                    [rna_nes[rna_id][m] for m in shared_mods],
                )
            else:
                p_rho = float("nan")

            rows.append(
                {
                    "organoid_contrast": org_id,
                    "rnaseq_contrast": rna_id,
                    "n_shared_genes": int(len(shared)),
                    "n_org_sig_shared": n_sig,
                    "spearman_r_all": float(rho_all) if np.isfinite(rho_all) else float("nan"),
                    "spearman_p_all": float(p_all) if np.isfinite(p_all) else float("nan"),
                    "spearman_r_lfc": float(rho_lfc) if np.isfinite(rho_lfc) else float("nan"),
                    "sig_deg_sign_acc": sa_sig,
                    "top200_sign_acc": sa_org_top,
                    "rnaseq_top200_sign_acc": sa_rna_top,
                    "pathway_nes_spearman": float(p_rho) if np.isfinite(p_rho) else float("nan"),
                }
            )
    return pd.DataFrame(rows)


def _fmt(val: Any, digits: int = 3) -> str:
    if val is None or (isinstance(val, float) and not np.isfinite(val)):
        return "NA"
    if isinstance(val, (int, np.integer)):
        return str(int(val))
    return f"{float(val):.{digits}f}"


def _render_organoid_audit_markdown(
    summary: dict[str, Any],
    contrast_df: pd.DataFrame,
    sentinel_df: pd.DataFrame,
    pathway_df: pd.DataFrame,
    concordance_df: pd.DataFrame,
    internal_time_corr: pd.DataFrame,
) -> str:
    lines: list[str] = [
        "# GSE123553 Primary Human Colon Organoid Butyrate Time-Course Audit",
        "",
        "- **Dataset:** NCBI GEO `GSE123553` (Platform `GPL20650`, GC-RMA normalized Brainarray Entrez CDF; `n = 95` microarrays from `4` healthy human colon donors: `237, 241, 243, 245`).",
        "- **Experimental Design:** Undifferentiated stem-like colon organoids (`EpOCs`, `n=47`) vs. differentiated colon organoids (`d-EpOCs`, `n=48`) stimulated with `0.5 mM` or `5 mM` sodium butyrate vs. donor- and time-matched unstimulated control (`c-`) across `1h`, `3h`, `6h`, and `24h`.",
        "- **Statistical Method:** Donor-paired empirical Bayes moderated t-test (Smyth 2004 shrinkage on $\\Delta_{g,d} = X_{g,d,\\text{trt}} - X_{g,d,\\text{ctrl}}$; unit of inference strictly at donor level $n = 3\\text{--}4$, BH FDR).",
        f"- **Mapped Protein-Coding HGNC Genes:** `{summary['n_genes_mapped']}`",
        f"- **Output CSV Tables:** `{summary['output_dir']}`",
        "",
        "## 1. Donor-Paired Differential Expression Overview (`EpOCs` vs `d-EpOCs` × Dose × Time)",
        "| Contrast | State | Dose | Time | Donors | Prior `d0` | DEGs (`FDR<0.05 & |LFC|>=0.5`) | Up DEGs | Down DEGs | Top Up Genes (`|stat|`) | Top Down Genes (`|stat|`) |",
        "|---|---|---|---|---:|---:|---:|---:|---:|---|---|",
    ]
    for _, r in contrast_df.iterrows():
        lines.append(
            f"| `{r['contrast_id']}` | `{r['state']}` | `{r['conc']}` | `{r['timepoint']}` | {int(r['n_donors'])} | "
            f"{_fmt(r['d0_prior'], 2)} | {int(r['n_deg_sig'])} | {int(r['n_up_sig'])} | {int(r['n_down_sig'])} | "
            f"`{r['top_up_genes']}` | `{r['top_down_genes']}` |"
        )

    lines += [
        "",
        "## 2. Canonical Butyrate / Transporter / HDACi Sentinel Gene Trajectories (`5 mM` & `0.5 mM` log2FC [moderated t])",
        "",
        "### 2-1. High-Dose Butyrate (`5 mM`) Across Differentiation State & Time",
        "| Gene | EpOCs 1h | EpOCs 3h | EpOCs 6h | EpOCs 24h | d-EpOCs 1h | d-EpOCs 3h | d-EpOCs 6h | d-EpOCs 24h |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    key_cols_5m = [
        ("EpOCs", "1h"), ("EpOCs", "3h"), ("EpOCs", "6h"), ("EpOCs", "24h"),
        ("d-EpOCs", "1h"), ("d-EpOCs", "3h"), ("d-EpOCs", "6h"), ("d-EpOCs", "24h"),
    ]
    s5 = sentinel_df[sentinel_df["conc"] == "5mM"]
    for g in ORGANOID_SENTINEL_GENES:
        sub_g = s5[s5["gene"] == g]
        if sub_g.empty:
            continue
        cells = []
        for st, tp in key_cols_5m:
            hit = sub_g[(sub_g["state"] == st) & (sub_g["timepoint"] == tp)]
            if hit.empty:
                cells.append("NA")
            else:
                row = hit.iloc[0]
                star = "*" if float(row["padj"]) < 0.05 else ""
                cells.append(f"{_fmt(row['log2FoldChange'], 2)} ({_fmt(row['stat'], 1)}){star}")
        lines.append(f"| `{g}` | " + " | ".join(cells) + " |")

    s05 = sentinel_df[sentinel_df["conc"] == "0.5mM"]
    if not s05.empty:
        lines += [
            "",
            "### 2-2. Physiological Low-Dose Butyrate (`0.5 mM`) Across Differentiation State & Time",
            "| Gene | EpOCs 1h | EpOCs 3h | EpOCs 6h | EpOCs 24h | d-EpOCs 1h | d-EpOCs 3h | d-EpOCs 6h | d-EpOCs 24h |",
            "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
        ]
        for g in ("SLC16A1", "ABCG2", "ACADS", "FFAR2", "H1-0", "CDKN1A", "MYC", "CCND1", "MKI67", "MUC2", "SLC26A3", "DHRS2"):
            sub_g = s05[s05["gene"] == g]
            if sub_g.empty:
                continue
            cells = []
            for st, tp in key_cols_5m:
                hit = sub_g[(sub_g["state"] == st) & (sub_g["timepoint"] == tp)]
                if hit.empty:
                    cells.append("NA")
                else:
                    row = hit.iloc[0]
                    star = "*" if float(row["padj"]) < 0.05 else ""
                    cells.append(f"{_fmt(row['log2FoldChange'], 2)} ({_fmt(row['stat'], 1)}){star}")
            lines.append(f"| `{g}` | " + " | ".join(cells) + " |")

    lines += [
        "",
        "## 3. Pathway Module NES Trajectories (`5 mM` Butyrate; `GUT_PATHWAY_MODULES`)",
        "| Pathway Module | EpOCs 1h | EpOCs 3h | EpOCs 6h | EpOCs 24h | d-EpOCs 1h | d-EpOCs 3h | d-EpOCs 6h | d-EpOCs 24h |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    p5 = pathway_df[pathway_df["conc"] == "5mM"]
    for mod in GUT_PATHWAY_MODULES:
        sub_m = p5[p5["module"] == mod]
        if sub_m.empty:
            continue
        cells = []
        for st, tp in key_cols_5m:
            hit = sub_m[(sub_m["state"] == st) & (sub_m["timepoint"] == tp)]
            cells.append("NA" if hit.empty else _fmt(hit.iloc[0]["nes"], 2))
        lines.append(f"| `{mod}` | " + " | ".join(cells) + " |")

    if not internal_time_corr.empty:
        lines += [
            "",
            "## 4. Acute (1h–6h) vs Late (24h) Internal Temporal Divergence & Differentiation Coupling (`5 mM`)",
            "| Contrast A | Contrast B | Shared Genes | Genome-Wide Spearman r | Top-200 SignAcc |",
            "|---|---|---:|---:|---:|",
        ]
        for _, r in internal_time_corr.iterrows():
            lines.append(
                f"| `{r['contrast_a']}` | `{r['contrast_b']}` | {int(r['n_shared'])} | "
                f"{_fmt(r['spearman_r'])} | {_fmt(r['top200_sign_acc'])} |"
            )

    lines += [
        "",
        "## 5. Directional Concordance with Frozen Gate 1 RNA-seq Benchmarks (`GSE200309`, `GSE298547`, `GSE198478`)",
        "| Primary Organoid Contrast (`GSE123553`) | Gate 1 RNA-seq Contrast | Shared Genes | All-Gene Spearman r | LFC Spearman r | Sig-DEG SignAcc (`n`) | Organoid Top-200 SignAcc | RNA-seq Top-200 SignAcc | Pathway NES r |",
        "|---|---|---:|---:|---:|---:|---:|---:|---:|",
    ]
    if not concordance_df.empty:
        # Show all 5mM contrasts vs key butyrate/entinostat RNA-seq benchmarks (plus 0.5mM 24h)
        focus_rna = {
            "GSE200309__butyrate_10mM",
            "GSE200309__butyrate_1mM",
            "GSE298547__Caco2_16h_butyrate",
            "GSE298547__HCT116_6h_butyrate",
            "GSE298547__HCT116_24h_butyrate",
            "GSE298547__HCT116_HPLM_24h_butyrate",
            "GSE298547__HCT116_HPLM_24h_entinostat",
            "GSE198478__T84_butyrate_5mM",
        }
        sub_c = concordance_df[
            concordance_df["rnaseq_contrast"].isin(focus_rna)
            & (
                concordance_df["organoid_contrast"].str.contains("_5mM_")
                | concordance_df["organoid_contrast"].str.endswith("_0.5mM_24h")
            )
        ].sort_values(["organoid_contrast", "rnaseq_contrast"])
        if sub_c.empty:
            sub_c = concordance_df.sort_values(["organoid_contrast", "rnaseq_contrast"])
        for _, r in sub_c.iterrows():
            lines.append(
                f"| `{r['organoid_contrast']}` | `{r['rnaseq_contrast']}` | {int(r['n_shared_genes'])} | "
                f"{_fmt(r['spearman_r_all'])} | {_fmt(r['spearman_r_lfc'])} | "
                f"{_fmt(r['sig_deg_sign_acc'])} ({int(r['n_org_sig_shared'])}) | "
                f"{_fmt(r['top200_sign_acc'])} | {_fmt(r['rnaseq_top200_sign_acc'])} | {_fmt(r['pathway_nes_spearman'])} |"
            )

    lines.append("")
    return "\n".join(lines)


def run_gse123553_audit(
    series_matrix_path: Path = DEFAULT_SERIES_MATRIX,
    metadata_path: Path = DEFAULT_METADATA,
    gpl_path: Path = DEFAULT_GPL_SOFT,
    hgnc_path: Path = DEFAULT_HGNC,
    gt_deg_dir: Path = DEFAULT_GT_DEG_DIR,
    output_dir: Path = DEFAULT_OUTPUT_DIR,
    markdown_report_path: Path | None = DEFAULT_REPORT_MD,
) -> dict[str, Any]:
    """Execute complete local CPU audit of GSE123553 and cross-benchmark RNA-seq concordance."""
    output_dir.mkdir(parents=True, exist_ok=True)
    deg_out_dir = output_dir / "degs"
    deg_out_dir.mkdir(parents=True, exist_ok=True)

    meta = parse_gse123553_metadata(metadata_path)
    probe_expr = parse_series_matrix_expression(series_matrix_path)
    gene_expr = map_gpl20650_to_hgnc(probe_expr, gpl_path, hgnc_path)

    organoid_degs: dict[str, pd.DataFrame] = {}
    contrast_rows: list[dict[str, Any]] = []
    sentinel_rows: list[dict[str, Any]] = []
    pathway_rows: list[dict[str, Any]] = []

    states = [s for s in STATE_ORDER if s in set(meta["state"])]
    times = [t for t in TIMEPOINT_ORDER if t in set(meta["timepoint"])]
    concs = [c for c in CONC_ORDER if c in set(meta["conc"])]

    for state in states:
        for conc in concs:
            for tp in times:
                sub = meta[(meta["state"] == state) & (meta["timepoint"] == tp)]
                ctrl_sub = sub[sub["conc"] == "c-"]
                trt_sub = sub[sub["conc"] == conc]
                ctrl_by_donor = {
                    str(r["donor"]): str(r["gsm_id"])
                    for _, r in ctrl_sub.iterrows()
                    if str(r["gsm_id"]) in gene_expr.columns
                }
                trt_by_donor = {
                    str(r["donor"]): str(r["gsm_id"])
                    for _, r in trt_sub.iterrows()
                    if str(r["gsm_id"]) in gene_expr.columns
                }
                shared_d = set(ctrl_by_donor.keys()) & set(trt_by_donor.keys())
                if len(shared_d) < 2:
                    continue

                cid = f"GSE123553__{state}_{conc}_{tp}"
                deg = compute_donor_paired_ebayes_deg(gene_expr, ctrl_by_donor, trt_by_donor)
                organoid_degs[cid] = deg
                deg.to_parquet(deg_out_dir / f"{cid}.parquet")

                sig_mask = (deg["padj"] < 0.05) & (deg["log2FoldChange"].abs() >= 0.5)
                up_sig = deg[sig_mask & (deg["log2FoldChange"] > 0)].sort_values("stat", ascending=False)
                dn_sig = deg[sig_mask & (deg["log2FoldChange"] < 0)].sort_values("stat", ascending=True)
                top_up = ",".join(up_sig.index[:5].tolist()) if len(up_sig) else ",".join(deg.sort_values("stat", ascending=False).index[:5].tolist())
                top_dn = ",".join(dn_sig.index[:5].tolist()) if len(dn_sig) else ",".join(deg.sort_values("stat", ascending=True).index[:5].tolist())

                contrast_rows.append(
                    {
                        "contrast_id": cid,
                        "state": state,
                        "conc": conc,
                        "timepoint": tp,
                        "n_donors": int(deg.attrs["n_donors"]),
                        "d0_prior": float(deg.attrs["d0_prior"]),
                        "s0_sq_prior": float(deg.attrs["s0_sq_prior"]),
                        "n_deg_sig": int(sig_mask.sum()),
                        "n_up_sig": int(len(up_sig)),
                        "n_down_sig": int(len(dn_sig)),
                        "top_up_genes": top_up,
                        "top_down_genes": top_dn,
                    }
                )

                for g in ORGANOID_SENTINEL_GENES:
                    if g in deg.index:
                        r = deg.loc[g]
                        sentinel_rows.append(
                            {
                                "contrast_id": cid,
                                "state": state,
                                "conc": conc,
                                "timepoint": tp,
                                "gene": g,
                                "baseMean": float(r["baseMean"]),
                                "log2FoldChange": float(r["log2FoldChange"]),
                                "stat": float(r["stat"]),
                                "pvalue": float(r["pvalue"]),
                                "padj": float(r["padj"]),
                            }
                        )

                nes_map = _pathway_nes_vector(deg)
                for mod, nes_val in nes_map.items():
                    pathway_rows.append(
                        {
                            "contrast_id": cid,
                            "state": state,
                            "conc": conc,
                            "timepoint": tp,
                            "module": mod,
                            "nes": float(nes_val),
                        }
                    )

    contrast_df = pd.DataFrame(contrast_rows)
    sentinel_df = pd.DataFrame(sentinel_rows)
    pathway_df = pd.DataFrame(pathway_rows)

    contrast_df.to_csv(output_dir / "gse123553_contrast_summary.csv", index=False)
    sentinel_df.to_csv(output_dir / "gse123553_sentinel_trajectories.csv", index=False)
    pathway_df.to_csv(output_dir / "gse123553_pathway_nes.csv", index=False)

    # Internal temporal & differentiation concordance pairs (5mM)
    internal_pairs = [
        ("GSE123553__EpOCs_5mM_1h", "GSE123553__EpOCs_5mM_24h"),
        ("GSE123553__EpOCs_5mM_3h", "GSE123553__EpOCs_5mM_24h"),
        ("GSE123553__EpOCs_5mM_6h", "GSE123553__EpOCs_5mM_24h"),
        ("GSE123553__d-EpOCs_5mM_1h", "GSE123553__d-EpOCs_5mM_24h"),
        ("GSE123553__d-EpOCs_5mM_3h", "GSE123553__d-EpOCs_5mM_24h"),
        ("GSE123553__d-EpOCs_5mM_6h", "GSE123553__d-EpOCs_5mM_24h"),
        ("GSE123553__EpOCs_5mM_6h", "GSE123553__d-EpOCs_5mM_6h"),
        ("GSE123553__EpOCs_5mM_24h", "GSE123553__d-EpOCs_5mM_24h"),
    ]
    internal_rows: list[dict[str, Any]] = []
    for ca, cb in internal_pairs:
        if ca in organoid_degs and cb in organoid_degs:
            da, db = organoid_degs[ca], organoid_degs[cb]
            shared = da.index.intersection(db.index)
            sa = da.loc[shared, "stat"].to_numpy(dtype=float)
            sb = db.loc[shared, "stat"].to_numpy(dtype=float)
            rho, _ = stats.spearmanr(sa, sb)
            top_idx = np.argsort(-np.abs(sb))[: min(200, len(shared))]
            sign_acc = float(np.mean(np.sign(sa[top_idx]) == np.sign(sb[top_idx])))
            internal_rows.append(
                {
                    "contrast_a": ca,
                    "contrast_b": cb,
                    "n_shared": int(len(shared)),
                    "spearman_r": float(rho),
                    "top200_sign_acc": sign_acc,
                }
            )
    internal_time_corr = pd.DataFrame(internal_rows)
    internal_time_corr.to_csv(output_dir / "gse123553_internal_temporal_concordance.csv", index=False)

    # Cross-benchmark concordance vs frozen Gate 1 RNA-seq GT DEGs
    rnaseq_benchmarks = _load_rnaseq_gt_benchmarks(gt_deg_dir) if gt_deg_dir.exists() else {}
    concordance_df = compute_cross_benchmark_concordance(organoid_degs, rnaseq_benchmarks)
    concordance_df.to_csv(output_dir / "gse123553_rnaseq_concordance.csv", index=False)

    summary = {
        "n_samples_metadata": int(len(meta)),
        "n_probes_raw": int(len(probe_expr)),
        "n_genes_mapped": int(len(gene_expr)),
        "n_contrasts": int(len(contrast_df)),
        "n_rnaseq_benchmarks": int(len(rnaseq_benchmarks)),
        "output_dir": str(output_dir),
    }
    (output_dir / "gse123553_audit_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False),
        encoding="utf-8",
    )

    if markdown_report_path is not None:
        md = _render_organoid_audit_markdown(
            summary=summary,
            contrast_df=contrast_df,
            sentinel_df=sentinel_df,
            pathway_df=pathway_df,
            concordance_df=concordance_df,
            internal_time_corr=internal_time_corr,
        )
        markdown_report_path.parent.mkdir(parents=True, exist_ok=True)
        markdown_report_path.write_text(md, encoding="utf-8")

    return summary


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Audit GSE123553 primary human colon organoids x butyrate time course.")
    parser.add_argument("--series-matrix", type=Path, default=DEFAULT_SERIES_MATRIX)
    parser.add_argument("--metadata", type=Path, default=DEFAULT_METADATA)
    parser.add_argument("--gpl", type=Path, default=DEFAULT_GPL_SOFT)
    parser.add_argument("--hgnc", type=Path, default=DEFAULT_HGNC)
    parser.add_argument("--gt-deg-dir", type=Path, default=DEFAULT_GT_DEG_DIR)
    parser.add_argument("--output-dir", type=Path, default=DEFAULT_OUTPUT_DIR)
    parser.add_argument("--markdown-report", type=Path, default=DEFAULT_REPORT_MD)
    args = parser.parse_args(argv)

    summary = run_gse123553_audit(
        series_matrix_path=args.series_matrix,
        metadata_path=args.metadata,
        gpl_path=args.gpl,
        hgnc_path=args.hgnc,
        gt_deg_dir=args.gt_deg_dir,
        output_dir=args.output_dir,
        markdown_report_path=args.markdown_report,
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
