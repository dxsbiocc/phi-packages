#!/usr/bin/env python3
"""st_markers: Spatial cluster/domain marker discovery on unscaled lognorm expression."""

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
    load_spatial_adata,
    redirect_to_stderr,
    save_adata,
    save_fig,
    sorted_levels,
)


@click.command()
@click.option("--input", "input_path", required=True, help="Input clustered spatial .h5ad.")
@click.option("--output", "output_path", default=None, help="Optional output .h5ad storing rank_genes_groups.")
@click.option("--output_dir", required=True, help="Output directory for marker tables and dotplot.")
@click.option("--group_by", default="leiden", show_default=True, help="obs column defining spatial domains/clusters.")
@click.option(
    "--method",
    type=click.Choice(["wilcoxon", "t-test", "t-test_overestim_var", "logreg"]),
    default="wilcoxon",
    show_default=True,
    help="Statistical test.",
)
@click.option("--min_logfc", type=float, default=0.25, show_default=True, help="Minimum log2FC for significant markers.")
@click.option("--max_padj", type=float, default=0.05, show_default=True, help="Maximum BH adjusted p-value.")
@click.option("--top_n", type=int, default=5, show_default=True, help="Top markers per group.")
@handle_errors
def main(
    input_path: str,
    output_path: str | None,
    output_dir: str,
    group_by: str,
    method: str,
    min_logfc: float,
    max_padj: float,
    top_n: int,
) -> None:
    """Identify domain/cluster marker genes on unscaled lognorm spatial expression."""
    import matplotlib.pyplot as plt
    import scanpy as sc

    configure_matplotlib()
    adata, _ = load_spatial_adata(input_path)
    if group_by not in adata.obs.columns:
        raise ValueError(f"group_by '{group_by}' not in adata.obs.")

    work = adata.copy()
    if "lognorm" in adata.layers:
        work.X = adata.layers["lognorm"].copy()
    elif adata.raw is not None and adata.raw.n_vars == adata.n_vars:
        work.X = adata.raw.X.copy()
    elif infer_value_semantics(work.X) == "scaled_or_centered":
        raise ValueError("st_markers requires unscaled lognorm expression, not scaled X.")

    work.obs[group_by] = work.obs[group_by].astype(str).astype("category")
    vc = work.obs[group_by].value_counts()
    valid = [g for g in sorted_levels(work.obs[group_by]) if int(vc.get(g, 0)) >= 2]
    if len(valid) < 2:
        raise ValueError(f"Need >= 2 groups with >= 2 spots/cells in '{group_by}'.")
    work = work[work.obs[group_by].isin(valid), :].copy()
    work.obs[group_by] = work.obs[group_by].astype(str).astype("category")

    info(f"Running rank_genes_groups on '{group_by}' ({method})")
    with redirect_to_stderr():
        sc.tl.rank_genes_groups(work, groupby=group_by, method=method, pts=True, use_raw=False)

    frames = []
    for g in valid:
        df = sc.get.rank_genes_groups_df(work, group=g)
        df.insert(0, "group", g)
        frames.append(df)
    all_df = pd.concat(frames, ignore_index=True)

    mask = np.ones(len(all_df), dtype=bool)
    if "pvals_adj" in all_df.columns:
        mask &= all_df["pvals_adj"].fillna(1.0).to_numpy() <= max_padj
    if "logfoldchanges" in all_df.columns:
        mask &= all_df["logfoldchanges"].fillna(0.0).to_numpy() >= min_logfc
    sig_df = all_df.loc[mask].copy()

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    all_p = out_dir / "st_markers_all.tsv"
    sig_p = out_dir / "st_markers_significant.tsv"
    all_df.to_csv(all_p, sep="\t", index=False, encoding="utf-8")
    sig_df.to_csv(sig_p, sep="\t", index=False, encoding="utf-8")

    figures: list[str] = []
    with redirect_to_stderr():
        try:
            plt.close("all")
            sc.pl.rank_genes_groups_dotplot(work, n_genes=min(top_n, max(1, work.n_vars // len(valid))), groupby=group_by, use_raw=False, show=False)
            figures.append(save_fig(plt.gcf(), out_dir / "st_markers_dotplot.png"))
        except Exception as exc:  # noqa: BLE001
            info(f"Skipping dotplot: {exc}")

    saved = None
    if output_path:
        adata.uns["rank_genes_groups"] = work.uns["rank_genes_groups"]
        saved = save_adata(adata, output_path)

    top_markers = {g: sig_df[sig_df["group"] == g]["names"].astype(str).head(top_n).tolist() for g in valid}
    result = {
        "input": input_path,
        "output": saved,
        "group_by": group_by,
        "method": method,
        "n_groups": len(valid),
        "n_significant": int(len(sig_df)),
        "top_markers": top_markers,
        "figures": figures,
        "tables": [str(all_p), str(sig_p)],
    }
    emit(result, tool="st_markers", input_path=input_path)


if __name__ == "__main__":
    main()
