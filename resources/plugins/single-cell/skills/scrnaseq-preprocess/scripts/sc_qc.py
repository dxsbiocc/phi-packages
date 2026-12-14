#!/usr/bin/env python3
"""sc_qc: Single-cell QC, Scrublet doublet detection, cell cycle scoring, and filtering.

Follows NBIS workshop-scRNAseq Lab 01 (scanpy_01_qc):
  1. Flag mitochondrial (MT-/mt-), ribosomal (RP[SL]), and hemoglobin (HB) genes.
  2. Calculate per-cell and per-gene QC metrics (`sc.pp.calculate_qc_metrics`).
  3. Optionally run Scrublet doublet detection (`sc.pp.scrublet`).
  4. Optionally score S / G2M cell cycle phases (Tirosh et al. 2015 gene lists).
  5. Filter low-quality cells and genes (explicit cutoffs and/or MAD outlier detection).
  6. Export before/after QC violin & scatter plots and a per-cell QC summary table.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

import click
import numpy as np
import pandas as pd

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_LIB_DIR = os.path.abspath(os.path.join(_SCRIPT_DIR, "..", "..", "..", "lib"))
sys.path.insert(0, _LIB_DIR if os.path.isfile(os.path.join(_LIB_DIR, "_common.py")) else _SCRIPT_DIR)
from _common import (
    configure_matplotlib,
    emit,
    handle_errors,
    infer_value_semantics,
    info,
    load_adata,
    parse_float_list,
    redirect_to_stderr,
    save_adata,
    save_fig,
)

# Standard Regev / Tirosh et al. (2015) cell cycle gene lists used in NBIS scanpy_01_qc
S_GENES = [
    "MCM5", "PCNA", "TYMS", "FEN1", "MCM2", "MCM4", "RRM1", "UNG", "GINS2", "MCM6",
    "CDCA7", "DTL", "PRIM1", "UHRF1", "MLF1IP", "HELLS", "RFC2", "RPA2", "NASP",
    "RAD51AP1", "GMNN", "WDR76", "SLBP", "CCNE2", "UBR7", "POLD3", "MSH2", "ATAD2",
    "RAD51", "RRM2", "CDC45", "CDC6", "EXO1", "TIPIN", "DSCC1", "BLM", "CASP8AP2",
    "USP1", "CLSPN", "POLA1", "CHAF1B", "BRIP1", "E2F8",
]
G2M_GENES = [
    "HMGB2", "CDK1", "NUSAP1", "UBE2C", "BIRC5", "TPX2", "TOP2A", "NDC80", "CKS2",
    "NUF2", "CKS1B", "MKI67", "TMPO", "CENPF", "TACC3", "FAM64A", "SMC4", "CCNB2",
    "CKAP2L", "CKAP2", "AURKB", "BUB1", "KIF11", "ANP32E", "TUBB4B", "GTSE1", "KIF20B",
    "HJURP", "CDCA3", "HN1", "CDC20", "TTK", "CDC25C", "KIF2C", "RANGAP1", "NCAPD2",
    "DLGAP5", "CDCA2", "CDCA8", "ECT2", "KIF23", "HMMR", "AURKA", "PSRC1", "ANLN",
    "LBR", "CKAP5", "CENPE", "CTCF", "NEK2", "G2E3", "GAS2L3", "CBX5", "CENPA",
]


def _quantiles_report(obs: pd.DataFrame, metrics: list[str], qs: list[float]) -> dict:
    report = {}
    for m in metrics:
        if m not in obs.columns:
            continue
        vals = obs[m].dropna().to_numpy(dtype=np.float64)
        if vals.size == 0:
            continue
        q_dict = {f"q{int(round(q * 100)):02d}": round(float(np.quantile(vals, q)), 4) for q in qs}
        q_dict["median"] = round(float(np.median(vals)), 4)
        q_dict["mean"] = round(float(np.mean(vals)), 4)
        report[m] = q_dict
    return report


def _mad_outlier_mask(values: np.ndarray, nmads: float, log_transform: bool = False) -> np.ndarray:
    arr = np.log1p(np.maximum(values, 0.0)) if log_transform else np.asarray(values, dtype=np.float64)
    med = np.median(arr)
    mad = np.median(np.abs(arr - med))
    if mad <= 1e-12:
        return np.zeros(arr.shape, dtype=bool)
    return (arr < med - nmads * mad) | (arr > med + nmads * mad)


def _plot_qc_panel(adata, out_path: Path, title_prefix: str, sample_col: str | None) -> str:
    import matplotlib.pyplot as plt
    import seaborn as sns

    metrics = [c for c in ("n_genes_by_counts", "total_counts", "pct_counts_mt", "pct_counts_ribo") if c in adata.obs.columns]
    n_panels = len(metrics) + 1
    fig, axes = plt.subplots(1, n_panels, figsize=(4.0 * n_panels, 4.0))
    if n_panels == 1:
        axes = [axes]

    groupby = sample_col if (sample_col and sample_col in adata.obs.columns and adata.obs[sample_col].nunique() <= 16) else None
    for ax, col in zip(axes[:-1], metrics):
        if groupby:
            sns.violinplot(data=adata.obs, x=groupby, y=col, ax=ax, inner="quartile", cut=0, linewidth=0.8)
            ax.tick_params(axis="x", rotation=45)
        else:
            sns.violinplot(y=adata.obs[col], ax=ax, inner="quartile", cut=0, color="#4C72B0", linewidth=0.8)
        ax.set_title(f"{title_prefix}: {col}")
        ax.set_xlabel("")

    sc_ax = axes[-1]
    c_vals = adata.obs["pct_counts_mt"] if "pct_counts_mt" in adata.obs.columns else None
    pts = sc_ax.scatter(
        adata.obs["total_counts"],
        adata.obs["n_genes_by_counts"],
        c=c_vals,
        cmap="viridis",
        s=6,
        alpha=0.6,
        edgecolors="none",
    )
    sc_ax.set_xlabel("total_counts")
    sc_ax.set_ylabel("n_genes_by_counts")
    sc_ax.set_title(f"{title_prefix}: counts vs genes")
    if c_vals is not None:
        fig.colorbar(pts, ax=sc_ax, label="% MT")

    fig.tight_layout()
    return save_fig(fig, out_path)


def _run_scrublet(adata, batch_key: str | None, expected_rate: float | None) -> dict:
    import scanpy as sc

    n_cells = adata.n_obs
    rate = expected_rate if expected_rate is not None else min(0.15, max(0.01, 0.008 * (n_cells / 1000.0)))
    if n_cells < 40:
        return {"ran": False, "reason": f"too few cells ({n_cells} < 40) for Scrublet"}

    use_batch = batch_key if (batch_key and batch_key in adata.obs.columns and adata.obs[batch_key].nunique() > 1) else None
    if use_batch:
        min_batch = int(adata.obs[use_batch].value_counts().min())
        if min_batch < 30:
            info(f"Smallest batch in '{use_batch}' has {min_batch} cells (<30); running Scrublet without batch_key.")
            use_batch = None
    n_pcs = max(2, min(30, adata.n_obs - 2, adata.n_vars - 2))
    with redirect_to_stderr():
        if hasattr(sc.pp, "scrublet"):
            kwargs = {"expected_doublet_rate": rate, "n_prin_comps": n_pcs}
            if use_batch:
                kwargs["batch_key"] = use_batch
            sc.pp.scrublet(adata, **kwargs)
        else:
            import scrublet as scr

            scrub = scr.Scrublet(adata.X, expected_doublet_rate=rate)
            scores, preds = scrub.scrub_doublets(min_counts=2, min_cells=3, n_prin_comps=n_pcs, verbose=False)
            adata.obs["doublet_score"] = scores
            adata.obs["predicted_doublet"] = preds.astype(bool)

    n_dbl = int(adata.obs["predicted_doublet"].fillna(False).astype(bool).sum())
    return {
        "ran": True,
        "expected_doublet_rate": round(float(rate), 4),
        "batch_key": use_batch,
        "predicted_doublets": n_dbl,
        "doublet_fraction": round(float(n_dbl / max(1, n_cells)), 4),
    }


def _score_cell_cycle(adata) -> dict:
    import scanpy as sc

    var_upper = {str(g).upper(): str(g) for g in adata.var_names}
    s_matched = [var_upper[g] for g in S_GENES if g in var_upper]
    g2m_matched = [var_upper[g] for g in G2M_GENES if g in var_upper]
    if len(s_matched) < 3 or len(g2m_matched) < 3:
        return {
            "ran": False,
            "reason": f"insufficient cell-cycle genes matched (S={len(s_matched)}, G2M={len(g2m_matched)})",
        }
    tmp = adata.copy()
    try:
        with redirect_to_stderr():
            sc.pp.normalize_total(tmp, target_sum=1e4)
            sc.pp.log1p(tmp)
            sc.tl.score_genes_cell_cycle(tmp, s_genes=s_matched, g2m_genes=g2m_matched)
    except Exception as exc:  # noqa: BLE001
        return {"ran": False, "reason": f"cell-cycle scoring failed: {exc}"}
    adata.obs["S_score"] = tmp.obs["S_score"].to_numpy()
    adata.obs["G2M_score"] = tmp.obs["G2M_score"].to_numpy()
    adata.obs["phase"] = tmp.obs["phase"].astype(str).to_numpy()
    phase_counts = {str(k): int(v) for k, v in adata.obs["phase"].value_counts().items()}
    return {
        "ran": True,
        "s_genes_matched": len(s_matched),
        "g2m_genes_matched": len(g2m_matched),
        "phase_counts": phase_counts,
    }


@click.command()
@click.option("--input", "input_path", required=True, help="Input .h5ad or 10x count matrix.")
@click.option("--output", "output_path", default=None, help="Output filtered .h5ad path.")
@click.option("--output_dir", default=None, help="Directory for QC figures and summary tables.")
@click.option("--min_genes", type=int, default=200, show_default=True, help="Minimum detected genes per cell.")
@click.option("--max_genes", type=int, default=None, help="Optional maximum detected genes per cell.")
@click.option("--min_counts", type=int, default=None, help="Optional minimum UMI counts per cell.")
@click.option("--max_counts", type=int, default=None, help="Optional maximum UMI counts per cell.")
@click.option("--mt_max", type=float, default=20.0, show_default=True, help="Maximum mitochondrial percentage per cell.")
@click.option("--hb_max", type=float, default=None, help="Optional maximum hemoglobin percentage per cell.")
@click.option("--min_cells", type=int, default=3, show_default=True, help="Minimum cells expressing a gene.")
@click.option("--mt_pattern", default="^MT-", show_default=True, help="Regex for mitochondrial genes (^MT- human, ^mt- mouse).")
@click.option("--ribo_pattern", default="^RP[SL]", show_default=True, help="Regex for ribosomal genes.")
@click.option("--hb_pattern", default="^HB[^(P)]", show_default=True, help="Regex for hemoglobin genes.")
@click.option("--mad_outliers", is_flag=True, default=False, help="Also flag & remove cells outside 5 MADs on log counts/genes and 3 MADs on MT%.")
@click.option("--detect_doublets", is_flag=True, default=False, help="Run Scrublet doublet detection and remove predicted doublets.")
@click.option("--doublet_expected_rate", type=float, default=None, help="Optional expected doublet rate for Scrublet.")
@click.option("--score_cell_cycle", is_flag=True, default=False, help="Score S and G2M cell cycle phases (Tirosh 2015).")
@click.option("--sample_col", default=None, help="Optional sample/batch column in obs for grouped violin plots & Scrublet.")
@click.option("--quantiles", multiple=True, help="Quantiles to report (default: 0.01,0.05,0.5,0.95,0.99).")
@handle_errors
def main(
    input_path: str,
    output_path: str | None,
    output_dir: str | None,
    min_genes: int,
    max_genes: int | None,
    min_counts: int | None,
    max_counts: int | None,
    mt_max: float,
    hb_max: float | None,
    min_cells: int,
    mt_pattern: str,
    ribo_pattern: str,
    hb_pattern: str,
    mad_outliers: bool,
    detect_doublets: bool,
    doublet_expected_rate: float | None,
    score_cell_cycle: bool,
    sample_col: str | None,
    quantiles: tuple[str, ...],
) -> None:
    """Compute QC metrics, detect doublets, score cell cycle, and filter cells/genes."""
    import scanpy as sc

    configure_matplotlib()
    qs = parse_float_list(quantiles, [0.01, 0.05, 0.5, 0.95, 0.99])

    # Parameter boundary checks
    if min_genes < 0 or min_cells < 0:
        raise ValueError("min_genes and min_cells must be >= 0.")
    if max_genes is not None and max_genes < min_genes:
        raise ValueError(f"max_genes ({max_genes}) must be >= min_genes ({min_genes}).")
    if min_counts is not None and min_counts < 0:
        raise ValueError("min_counts must be >= 0.")
    if max_counts is not None and min_counts is not None and max_counts < min_counts:
        raise ValueError(f"max_counts ({max_counts}) must be >= min_counts ({min_counts}).")
    if mt_max is not None and not (0.0 <= mt_max <= 100.0):
        raise ValueError(f"mt_max ({mt_max}) must be in [0, 100].")
    if hb_max is not None and not (0.0 <= hb_max <= 100.0):
        raise ValueError(f"hb_max ({hb_max}) must be in [0, 100].")

    info(f"Loading {input_path}")
    adata = load_adata(input_path)
    warnings: list[str] = []
    if "counts" in adata.layers:
        adata.X = adata.layers["counts"].copy()
    else:
        sem = infer_value_semantics(adata.X)
        if sem == "scaled_or_centered":
            raise ValueError("sc_qc requires raw counts, but input matrix has negative/scaled values and no layers['counts'].")
        if sem == "log_normalized":
            warnings.append("Input matrix appears log-normalized with no layers['counts']; QC metrics and Scrublet expect raw counts.")

    n_cells_before = int(adata.n_obs)
    n_genes_before = int(adata.n_vars)

    # 1. Flag MT, Ribo, HB genes (NBIS Lab 01)
    adata.var["mt"] = adata.var_names.str.contains(mt_pattern, regex=True)
    adata.var["ribo"] = adata.var_names.str.contains(ribo_pattern, regex=True)
    adata.var["hb"] = adata.var_names.str.contains(hb_pattern, regex=True)
    qc_vars = [name for name in ("mt", "ribo", "hb") if bool(adata.var[name].any())]
    pct_top = tuple(p for p in (20, 50, 100, 200) if p < adata.n_vars) or None

    with redirect_to_stderr():
        sc.pp.calculate_qc_metrics(
            adata,
            qc_vars=qc_vars,
            percent_top=pct_top,
            log1p=False,
            inplace=True,
        )

    for col in ("pct_counts_mt", "pct_counts_ribo", "pct_counts_hb"):
        if col not in adata.obs.columns:
            adata.obs[col] = 0.0

    metrics_before = _quantiles_report(
        adata.obs, ["n_genes_by_counts", "total_counts", "pct_counts_mt", "pct_counts_ribo", "pct_counts_hb"], qs
    )

    # 2. Optional Scrublet doublet detection before filtering
    doublet_info: dict = {"ran": False}
    if detect_doublets:
        info("Running Scrublet doublet detection")
        doublet_info = _run_scrublet(adata, sample_col, doublet_expected_rate)

    figures: list[str] = []
    tables: list[str] = []
    out_dir = Path(output_dir) if output_dir else (Path(output_path).parent if output_path else None)
    if out_dir:
        out_dir.mkdir(parents=True, exist_ok=True)
        figures.append(_plot_qc_panel(adata, out_dir / "qc_before.png", "Before QC", sample_col))

    # 3. Apply cell filters and track exact removal counts per criterion
    keep = np.ones(adata.n_obs, dtype=bool)
    removed_by: dict[str, int] = {}

    def _apply(name: str, fail_mask: np.ndarray) -> None:
        nonlocal keep
        n_fail = int(np.sum(fail_mask))
        removed_by[name] = n_fail
        keep &= ~fail_mask

    if min_genes is not None:
        _apply(f"min_genes<{min_genes}", adata.obs["n_genes_by_counts"].to_numpy() < min_genes)
    if max_genes is not None:
        _apply(f"max_genes>{max_genes}", adata.obs["n_genes_by_counts"].to_numpy() > max_genes)
    if min_counts is not None:
        _apply(f"min_counts<{min_counts}", adata.obs["total_counts"].to_numpy() < min_counts)
    if max_counts is not None:
        _apply(f"max_counts>{max_counts}", adata.obs["total_counts"].to_numpy() > max_counts)
    if mt_max is not None:
        _apply(f"mt_max>{mt_max}", adata.obs["pct_counts_mt"].to_numpy() > mt_max)
    if hb_max is not None:
        _apply(f"hb_max>{hb_max}", adata.obs["pct_counts_hb"].to_numpy() > hb_max)
    if mad_outliers:
        mad_fail = (
            _mad_outlier_mask(adata.obs["total_counts"].to_numpy(), 5.0, log_transform=True)
            | _mad_outlier_mask(adata.obs["n_genes_by_counts"].to_numpy(), 5.0, log_transform=True)
            | _mad_outlier_mask(adata.obs["pct_counts_mt"].to_numpy(), 3.0, log_transform=False)
        )
        _apply("mad_outliers", mad_fail)
    if detect_doublets and "predicted_doublet" in adata.obs.columns:
        _apply("predicted_doublets", adata.obs["predicted_doublet"].fillna(False).astype(bool).to_numpy())

    if int(keep.sum()) == 0:
        raise ValueError("All cells were filtered out; relax QC thresholds based on metrics_before.")

    adata = adata[keep, :].copy()
    if min_cells > 0:
        with redirect_to_stderr():
            sc.pp.filter_genes(adata, min_cells=min_cells)

    # Preserve clean raw counts layer
    adata.layers["counts"] = adata.X.copy()

    # 4. Optional cell cycle scoring
    cc_info: dict = {"ran": False}
    if score_cell_cycle:
        info("Scoring cell cycle phases (S / G2M)")
        cc_info = _score_cell_cycle(adata)

    metrics_after = _quantiles_report(
        adata.obs, ["n_genes_by_counts", "total_counts", "pct_counts_mt", "pct_counts_ribo", "pct_counts_hb"], qs
    )

    if out_dir:
        figures.append(_plot_qc_panel(adata, out_dir / "qc_after.png", "After QC", sample_col))
        summary_path = out_dir / "qc_cell_metrics.tsv"
        export_cols = [
            c
            for c in (
                sample_col,
                "n_genes_by_counts",
                "total_counts",
                "pct_counts_mt",
                "pct_counts_ribo",
                "pct_counts_hb",
                "doublet_score",
                "predicted_doublet",
                "S_score",
                "G2M_score",
                "phase",
            )
            if c and c in adata.obs.columns
        ]
        adata.obs[export_cols].to_csv(summary_path, sep="\t", encoding="utf-8")
        tables.append(str(summary_path))

    saved = save_adata(adata, output_path) if output_path else None
    kept_frac = float(adata.n_obs / max(1, n_cells_before))
    if kept_frac < 0.5:
        warnings.append(
            f"Only {kept_frac:.1%} of cells survived QC filtering ({adata.n_obs}/{n_cells_before}); review thresholds."
        )

    result = {
        "input": input_path,
        "output": saved,
        "cells_before": n_cells_before,
        "cells_after": int(adata.n_obs),
        "kept_fraction": round(kept_frac, 4),
        "genes_before": n_genes_before,
        "genes_after": int(adata.n_vars),
        "removed_by_criterion": removed_by,
        "metrics_before": metrics_before,
        "metrics_after": metrics_after,
        "doublets": doublet_info,
        "cell_cycle": cc_info,
        "warnings": warnings,
        "figures": figures,
        "tables": tables,
    }
    emit(result, tool="sc_qc", input_path=input_path)


if __name__ == "__main__":
    main()
