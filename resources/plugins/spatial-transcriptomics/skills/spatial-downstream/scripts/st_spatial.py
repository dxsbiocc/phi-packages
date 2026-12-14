#!/usr/bin/env python3
"""st_spatial: Spatially variable genes (Moran's I) and Squidpy neighborhood enrichment / co-occurrence."""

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
    info,
    load_spatial_adata,
    redirect_to_stderr,
    save_adata,
    save_fig,
)


@click.command()
@click.option("--input", "input_path", required=True, help="Input spatial .h5ad with obsm['spatial'].")
@click.option("--output", "output_path", default=None, help="Optional output .h5ad storing Moran's I and neighborhood stats.")
@click.option("--output_dir", required=True, help="Output directory for SVG table and neighborhood heatmap.")
@click.option("--group_by", default="leiden", show_default=True, help="Cluster/domain column for neighborhood enrichment.")
@click.option("--n_neighs", type=int, default=6, show_default=True, help="Spatial neighbors if spatial_connectivities missing.")
@click.option("--n_perms", type=int, default=100, show_default=True, help="Permutations for Moran's I and neighborhood enrichment.")
@click.option("--top_n", type=int, default=20, show_default=True, help="Top SVGs to include in JSON summary.")
@click.option("--seed", type=int, default=42, show_default=True, help="Random seed.")
@handle_errors
def main(
    input_path: str,
    output_path: str | None,
    output_dir: str,
    group_by: str,
    n_neighs: int,
    n_perms: int,
    top_n: int,
    seed: int,
) -> None:
    """Compute spatially variable genes (Moran's I) and Squidpy neighborhood enrichment."""
    import matplotlib.pyplot as plt
    import seaborn as sns
    import squidpy as sq

    if n_perms < 1 or n_neighs < 1:
        raise ValueError("n_perms and n_neighs must be >= 1.")
    configure_matplotlib()
    adata, _ = load_spatial_adata(input_path)
    if "spatial" not in adata.obsm:
        raise ValueError("obsm['spatial'] missing; spatial statistics require spatial coordinates.")
    if adata.n_obs < 5:
        raise ValueError(f"st_spatial requires >= 5 observations (got {adata.n_obs}).")

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    figures: list[str] = []
    tables: list[str] = []

    work = adata.copy()
    if "lognorm" in adata.layers:
        work.X = adata.layers["lognorm"].copy()
    elif adata.raw is not None and adata.raw.n_vars == adata.n_vars:
        work.X = adata.raw.X.copy()

    with redirect_to_stderr():
        if "spatial_connectivities" not in work.obsp:
            sq.gr.spatial_neighbors(work, n_neighs=min(n_neighs, work.n_obs - 1), coord_type="generic")

        genes = work.var_names[work.var["highly_variable"]].tolist() if "highly_variable" in work.var.columns else work.var_names[:500].tolist()
        info(f"Running Moran's I spatial autocorrelation on {len(genes)} genes")
        sq.gr.spatial_autocorr(work, mode="moran", genes=genes, n_perms=n_perms, seed=seed)
        moran_df = work.uns["moranI"].copy()
        if "I" in moran_df.columns:
            moran_df = moran_df.sort_values("I", ascending=False, na_position="last")
        moran_df.insert(0, "gene", moran_df.index.astype(str))
        moran_p = out_dir / "st_moran_svg.tsv"
        moran_df.to_csv(moran_p, sep="\t", index=False, encoding="utf-8")
        tables.append(str(moran_p))

        nhood_ran = False
        if group_by in work.obs.columns and work.obs[group_by].nunique() >= 2:
            work.obs[group_by] = work.obs[group_by].astype(str).astype("category")
            info(f"Running Squidpy neighborhood enrichment on '{group_by}'")
            sq.gr.nhood_enrichment(work, cluster_key=group_by, n_perms=n_perms, seed=seed)
            z_mat = work.uns[f"{group_by}_nhood_enrichment"]["zscore"]
            cats = work.obs[group_by].cat.categories.tolist()
            z_df = pd.DataFrame(z_mat, index=cats, columns=cats)
            nh_p = out_dir / "st_nhood_enrichment.tsv"
            z_df.to_csv(nh_p, sep="\t", encoding="utf-8")
            tables.append(str(nh_p))

            fig, ax = plt.subplots(figsize=(max(5.5, 0.7 * len(cats)), max(4.5, 0.6 * len(cats))))
            sns.heatmap(z_df, cmap="RdBu_r", center=0, annot=True, fmt=".1f", ax=ax)
            ax.set_title(f"Spatial Neighborhood Enrichment Z-score ({group_by})")
            fig.tight_layout()
            figures.append(save_fig(fig, out_dir / "st_nhood_enrichment.png"))
            nhood_ran = True

    saved = None
    if output_path:
        adata.obsp["spatial_connectivities"] = work.obsp["spatial_connectivities"]
        adata.obsp["spatial_distances"] = work.obsp["spatial_distances"]
        adata.uns["moranI"] = work.uns["moranI"]
        if nhood_ran:
            adata.uns[f"{group_by}_nhood_enrichment"] = work.uns[f"{group_by}_nhood_enrichment"]
        saved = save_adata(adata, output_path)

    n_sig = int((moran_df["pval_norm_fdr_bh"] <= 0.05).sum()) if "pval_norm_fdr_bh" in moran_df.columns else 0
    result = {
        "input": input_path,
        "output": saved,
        "group_by": group_by,
        "n_genes_tested": int(len(moran_df)),
        "n_significant_svg_fdr05": n_sig,
        "nhood_enrichment_ran": nhood_ran,
        "top_svgs": moran_df.head(top_n).to_dict(orient="records"),
        "figures": figures,
        "tables": tables,
    }
    emit(result, tool="st_spatial", input_path=input_path)


if __name__ == "__main__":
    main()
