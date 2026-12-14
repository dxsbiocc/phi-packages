#!/usr/bin/env python3
"""sc_dge: Cluster marker discovery and pairwise condition differential expression.

Follows NBIS workshop-scRNAseq Lab 05 (scanpy_05_dge):
  1. Always tests on unscaled log-normalized expression (`layers["lognorm"]` or `raw.X`),
     never on Z-scored/scaled matrices.
  2. Supports `markers` mode (one-vs-rest via `sc.tl.rank_genes_groups` with Wilcoxon /
     t-test / t-test_overestim_var / logreg + detection fractions `pts=True`).
  3. Supports `condition` mode (pairwise `group1` vs `group2` across all cells or
     within a subset cluster).
  4. Exports `dge_all.tsv`, `dge_significant.tsv`, dotplot / heatmap, and volcano plot.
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
    redirect_to_stderr,
    save_adata,
    save_fig,
    sorted_levels,
)


def _prepare_unscaled_view(adata):
    """Return a lightweight copy whose `.X` is unscaled lognorm expression."""
    work = adata.copy()
    if "lognorm" in adata.layers:
        work.X = adata.layers["lognorm"].copy()
        source = "layers[lognorm]"
    elif adata.raw is not None and adata.raw.n_vars == adata.n_vars:
        work.X = adata.raw.X.copy()
        source = "raw.X"
    else:
        source = "X"
    return work, source


@click.command()
@click.option("--input", "input_path", required=True, help="Input clustered .h5ad path.")
@click.option("--output", "output_path", default=None, help="Optional output .h5ad path storing rank_genes_groups.")
@click.option("--output_dir", required=True, help="Output directory for DGE tables and plots.")
@click.option("--group_by", default="leiden", show_default=True, help="obs column defining clusters or conditions.")
@click.option(
    "--method",
    type=click.Choice(["wilcoxon", "t-test", "t-test_overestim_var", "logreg"]),
    default="wilcoxon",
    show_default=True,
    help="Statistical test for rank_genes_groups.",
)
@click.option("--group1", default=None, help="Optional target group for pairwise condition comparison.")
@click.option("--group2", default=None, help="Optional reference group for pairwise comparison (default: rest).")
@click.option("--subset_col", default=None, help="Optional obs column to subset before condition DGE (e.g. cell_type).")
@click.option("--subset_value", default=None, help="Value in subset_col to restrict condition DGE to.")
@click.option("--min_logfc", type=float, default=0.25, show_default=True, help="Minimum log2FC for significant genes.")
@click.option("--max_padj", type=float, default=0.05, show_default=True, help="Maximum BH-adjusted p-value.")
@click.option("--min_pct", type=float, default=0.1, show_default=True, help="Minimum fraction of cells expressing gene in target group.")
@click.option("--top_n", type=int, default=5, show_default=True, help="Top markers per group for dotplot/summary.")
@handle_errors
def main(
    input_path: str,
    output_path: str | None,
    output_dir: str,
    group_by: str,
    method: str,
    group1: str | None,
    group2: str | None,
    subset_col: str | None,
    subset_value: str | None,
    min_logfc: float,
    max_padj: float,
    min_pct: float,
    top_n: int,
) -> None:
    """Identify cluster marker genes or run pairwise condition DGE on unscaled lognorm data."""
    import matplotlib.pyplot as plt
    import scanpy as sc

    configure_matplotlib()
    info(f"Loading {input_path}")
    adata = load_adata(input_path)

    if group_by not in adata.obs.columns:
        raise ValueError(f"group_by '{group_by}' not in adata.obs. Available: {', '.join(adata.obs.columns)}")

    if bool(subset_col) != (subset_value is not None):
        raise ValueError("--subset_col and --subset_value must be provided together.")
    if group2 is not None and group1 is None:
        raise ValueError("--group2 requires --group1.")

    work, expr_source = _prepare_unscaled_view(adata)
    if expr_source == "X" and infer_value_semantics(work.X) == "scaled_or_centered":
        raise ValueError("sc_dge requires unscaled log-normalized expression (layers['lognorm'] or raw.X), but X is scaled/negative.")

    if subset_col and subset_value is not None:
        if subset_col not in work.obs.columns:
            raise ValueError(f"subset_col '{subset_col}' not in adata.obs.")
        mask = work.obs[subset_col].astype(str) == str(subset_value)
        if int(mask.sum()) < 4:
            raise ValueError(f"Subset {subset_col}=={subset_value} has fewer than 4 cells.")
        work = work[mask, :].copy()

    work.obs[group_by] = work.obs[group_by].astype(str).astype("category")
    levels = sorted_levels(work.obs[group_by])
    if len(levels) < 2:
        raise ValueError(f"group_by '{group_by}' has fewer than 2 groups ({levels}).")

    # Drop singleton groups (<2 cells) which break Wilcoxon/t-test variance
    vc = work.obs[group_by].value_counts()
    valid_groups = [g for g in levels if int(vc.get(g, 0)) >= 2]
    if len(valid_groups) < 2:
        raise ValueError(f"Need at least 2 groups with >=2 cells in '{group_by}'.")
    if len(valid_groups) < len(levels):
        work = work[work.obs[group_by].isin(valid_groups), :].copy()
        work.obs[group_by] = work.obs[group_by].astype(str).astype("category")

    is_pairwise = group1 is not None
    reference = str(group2) if (is_pairwise and group2) else "rest"
    groups_arg = [str(group1)] if is_pairwise else "all"
    if is_pairwise and str(group1) not in valid_groups:
        raise ValueError(f"group1 '{group1}' not found in '{group_by}' (available: {valid_groups}).")
    if is_pairwise and reference != "rest" and reference not in valid_groups:
        raise ValueError(f"group2 '{reference}' not found in '{group_by}' (available: {valid_groups}).")

    info(f"Running rank_genes_groups (method={method}, group_by={group_by}, source={expr_source})")
    with redirect_to_stderr():
        sc.tl.rank_genes_groups(
            work,
            groupby=group_by,
            groups=groups_arg,
            reference=reference,
            method=method,
            pts=True,
            use_raw=False,
        )

    tested_groups = [str(group1)] if is_pairwise else valid_groups
    frames = []
    for grp in tested_groups:
        df = sc.get.rank_genes_groups_df(work, group=grp)
        df.insert(0, "group", grp)
        frames.append(df)
    all_df = pd.concat(frames, ignore_index=True)

    # Filter significant markers / DEGs
    sig_mask = np.ones(len(all_df), dtype=bool)
    if "pvals_adj" in all_df.columns:
        sig_mask &= all_df["pvals_adj"].fillna(1.0).to_numpy() <= max_padj
    if "logfoldchanges" in all_df.columns:
        if is_pairwise:
            sig_mask &= np.abs(all_df["logfoldchanges"].fillna(0.0).to_numpy()) >= min_logfc
        else:
            sig_mask &= all_df["logfoldchanges"].fillna(0.0).to_numpy() >= min_logfc
    if "pct_nz_group" in all_df.columns:
        sig_mask &= all_df["pct_nz_group"].fillna(0.0).to_numpy() >= min_pct
    sig_df = all_df.loc[sig_mask].copy()

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    all_path = out_dir / "dge_all.tsv"
    sig_path = out_dir / "dge_significant.tsv"
    all_df.to_csv(all_path, sep="\t", index=False, encoding="utf-8")
    sig_df.to_csv(sig_path, sep="\t", index=False, encoding="utf-8")
    tables = [str(all_path), str(sig_path)]

    figures: list[str] = []
    if is_pairwise and "logfoldchanges" in all_df.columns and "pvals_adj" in all_df.columns:
        # Volcano plot
        fig, ax = plt.subplots(figsize=(7, 5.2))
        lfc = all_df["logfoldchanges"].fillna(0.0).to_numpy()
        padj = np.clip(all_df["pvals_adj"].fillna(1.0).to_numpy(), 1e-300, 1.0)
        neg_log_p = -np.log10(padj)
        up = (lfc >= min_logfc) & (padj <= max_padj)
        dn = (lfc <= -min_logfc) & (padj <= max_padj)
        ns = ~(up | dn)
        ax.scatter(lfc[ns], neg_log_p[ns], s=8, color="#A0AEC0", alpha=0.5, label="NS")
        ax.scatter(lfc[up], neg_log_p[up], s=12, color="#E53E3E", alpha=0.8, label=f"Up ({int(up.sum())})")
        ax.scatter(lfc[dn], neg_log_p[dn], s=12, color="#3182CE", alpha=0.8, label=f"Down ({int(dn.sum())})")
        ax.axvline(min_logfc, color="#718096", linestyle="--", linewidth=0.8)
        ax.axvline(-min_logfc, color="#718096", linestyle="--", linewidth=0.8)
        ax.axhline(-np.log10(max_padj), color="#718096", linestyle="--", linewidth=0.8)
        top_lbl = sig_df.reindex(sig_df["scores"].abs().sort_values(ascending=False).index).head(12)
        for _, row in top_lbl.iterrows():
            ax.text(
                float(row["logfoldchanges"]),
                float(-np.log10(max(float(row["pvals_adj"]), 1e-300))),
                str(row["names"]),
                fontsize=7.5,
            )
        ax.set_xlabel("log2 Fold Change")
        ax.set_ylabel("-log10(BH adjusted p-value)")
        ax.set_title(f"Volcano: {group1} vs {reference}")
        ax.legend(frameon=False)
        fig.tight_layout()
        figures.append(save_fig(fig, out_dir / "dge_volcano.png"))
    else:
        with redirect_to_stderr():
            try:
                sc.pl.rank_genes_groups_dotplot(
                    work,
                    n_genes=min(top_n, max(1, work.n_vars // max(1, len(tested_groups)))),
                    groupby=group_by,
                    use_raw=False,
                    show=False,
                )
                figures.append(save_fig(plt.gcf(), out_dir / "markers_dotplot.png"))
            except Exception as exc:  # noqa: BLE001
                info(f"Skipping dotplot: {exc}")

    # Top markers summary per group
    top_markers: dict[str, list[str]] = {}
    for grp in tested_groups:
        sub = sig_df[sig_df["group"] == grp]
        if sub.empty:
            sub = all_df[all_df["group"] == grp]
        top_markers[grp] = sub["names"].astype(str).head(top_n).tolist()

    saved = None
    if output_path:
        if not subset_col:
            adata.uns["rank_genes_groups"] = work.uns["rank_genes_groups"]
            saved = save_adata(adata, output_path)
        else:
            saved = save_adata(work, output_path)

    result = {
        "input": input_path,
        "output": saved,
        "mode": "condition" if is_pairwise else "markers",
        "group_by": group_by,
        "method": method,
        "expression_source": expr_source,
        "reference": reference,
        "n_groups_tested": len(tested_groups),
        "n_total_tests": int(len(all_df)),
        "n_significant": int(len(sig_df)),
        "top_markers": top_markers,
        "figures": figures,
        "tables": tables,
    }
    emit(result, tool="sc_dge", input_path=input_path)


if __name__ == "__main__":
    main()
