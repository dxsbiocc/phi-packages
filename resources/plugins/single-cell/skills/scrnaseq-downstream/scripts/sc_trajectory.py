#!/usr/bin/env python3
"""sc_trajectory: PAGA coarse lineage graph, Diffusion Map, and Diffusion Pseudotime (DPT).

Follows NBIS workshop-scRNAseq Lab 07 (scanpy_07_trajectory):
  1. Computes PAGA (`sc.tl.paga`) cluster connectivity topology.
  2. Computes Diffusion Map (`sc.tl.diffmap`).
  3. Selects the root cell biologically via `--root_cluster` (medoid in diffusion space)
     or `--root_gene` (highest-expressing cell of a stem/progenitor marker).
  4. Computes Diffusion Pseudotime (`sc.tl.dpt`) and identifies pseudotime-correlated genes
     (Spearman rho + BH FDR on unscaled `lognorm` HVGs).
  5. Exports PAGA graph, UMAP colored by pseudotime, and `pseudotime_genes.tsv`.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

import click
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_LIB_DIR = os.path.abspath(os.path.join(_SCRIPT_DIR, "..", "..", "..", "lib"))
sys.path.insert(0, _LIB_DIR if os.path.isfile(os.path.join(_LIB_DIR, "_common.py")) else _SCRIPT_DIR)
from _common import (
    bh_fdr,
    configure_matplotlib,
    emit,
    get_expression_matrix,
    handle_errors,
    info,
    load_adata,
    redirect_to_stderr,
    save_adata,
    save_fig,
    sorted_levels,
)


def _select_root_cell(adata, group_by: str, root_cluster: str | None, root_gene: str | None) -> tuple[int, str]:
    """Choose root cell index from root_gene (max expression) or root_cluster (medoid in diffmap)."""
    if root_gene:
        var_upper = {str(g).upper(): str(g) for g in adata.var_names}
        if root_gene.upper() not in var_upper:
            raise ValueError(f"root_gene '{root_gene}' not found in adata.var_names.")
        g_name = var_upper[root_gene.upper()]
        mat, _ = get_expression_matrix(adata)
        col_idx = adata.var_names.get_loc(g_name)
        vals = mat[:, col_idx].toarray().ravel() if hasattr(mat, "toarray") else np.asarray(mat[:, col_idx]).ravel()
        if root_cluster is not None:
            mask = adata.obs[group_by].astype(str).to_numpy() == str(root_cluster)
            if not np.any(mask):
                raise ValueError(f"root_cluster '{root_cluster}' not found in '{group_by}'.")
            masked_vals = np.where(mask, vals, -np.inf)
            idx = int(np.argmax(masked_vals))
            return idx, f"max({g_name}) within {group_by}=={root_cluster}"
        idx = int(np.argmax(vals))
        return idx, f"max({g_name})"

    levels = sorted_levels(adata.obs[group_by])
    target_cl = str(root_cluster) if root_cluster is not None else levels[0]
    if target_cl not in levels:
        raise ValueError(f"root_cluster '{target_cl}' not in '{group_by}'. Available: {levels}")
    cl_idx = np.flatnonzero(adata.obs[group_by].astype(str).to_numpy() == target_cl)
    if "X_diffmap" in adata.obsm and len(cl_idx) > 1:
        coords = np.asarray(adata.obsm["X_diffmap"][cl_idx], dtype=np.float64)
        centroid = np.mean(coords, axis=0)
        dists = np.linalg.norm(coords - centroid, axis=1)
        medoid = int(cl_idx[int(np.argmin(dists))])
        return medoid, f"diffmap_medoid({group_by}=={target_cl})"
    return int(cl_idx[0]), f"first_cell({group_by}=={target_cl})"


@click.command()
@click.option("--input", "input_path", required=True, help="Input clustered .h5ad with neighbor graph.")
@click.option("--output", "output_path", default=None, help="Output .h5ad path with PAGA/diffmap/dpt_pseudotime.")
@click.option("--output_dir", required=True, help="Output directory for trajectory plots and pseudotime genes.")
@click.option("--group_by", default="leiden", show_default=True, help="Cluster or cell_type column in adata.obs.")
@click.option("--root_cluster", default=None, help="Biologically chosen starting cluster/cell_type.")
@click.option("--root_gene", default=None, help="Optional progenitor/stem marker gene to select highest-expressing root cell.")
@click.option("--n_dcs", type=int, default=10, show_default=True, help="Number of diffusion components for DPT.")
@click.option("--top_genes", type=int, default=30, show_default=True, help="Number of top pseudotime-correlated genes to report.")
@handle_errors
def main(
    input_path: str,
    output_path: str | None,
    output_dir: str,
    group_by: str,
    root_cluster: str | None,
    root_gene: str | None,
    n_dcs: int,
    top_genes: int,
) -> None:
    """Infer lineage connectivity (PAGA) and Diffusion Pseudotime (DPT)."""
    import matplotlib.pyplot as plt
    import scanpy as sc

    configure_matplotlib()
    info(f"Loading {input_path}")
    adata = load_adata(input_path)

    if group_by not in adata.obs.columns:
        raise ValueError(f"group_by '{group_by}' not in adata.obs. Available: {', '.join(adata.obs.columns)}")
    if "neighbors" not in adata.uns:
        raise ValueError("Neighbor graph missing; run sc_dimred/sc_cluster before sc_trajectory.")

    if adata.n_obs < 5:
        raise ValueError(f"sc_trajectory requires >= 5 cells (got {adata.n_obs}).")
    adata.obs[group_by] = adata.obs[group_by].astype(str).astype("category")
    if adata.obs[group_by].nunique() < 2:
        raise ValueError(f"sc_trajectory requires >= 2 groups in '{group_by}'.")
    n_comps = max(3, min(max(n_dcs, 15), adata.n_obs - 2))
    dcs_eff = max(2, min(n_dcs, n_comps - 1))

    with redirect_to_stderr():
        info(f"Running PAGA on '{group_by}'")
        sc.tl.paga(adata, groups=group_by)
        info(f"Computing Diffusion Map (n_comps={n_comps})")
        sc.tl.diffmap(adata, n_comps=n_comps)

        root_idx, root_desc = _select_root_cell(adata, group_by, root_cluster, root_gene)
        adata.uns["iroot"] = int(root_idx)
        info(f"Computing Diffusion Pseudotime (iroot={root_idx}: {root_desc})")
        sc.tl.dpt(adata, n_dcs=dcs_eff)

    pt = adata.obs["dpt_pseudotime"].to_numpy(dtype=np.float64)
    finite_mask = np.isfinite(pt)
    n_finite = int(finite_mask.sum())
    n_unreachable = int(adata.n_obs - n_finite)

    # Spearman correlation of candidate genes with pseudotime
    mat, expr_src = get_expression_matrix(adata)
    if "highly_variable" in adata.var.columns and int(adata.var["highly_variable"].sum()) >= 10:
        cand_idx = np.flatnonzero(adata.var["highly_variable"].to_numpy())
    else:
        cand_idx = np.arange(min(adata.n_vars, 1000))
    cand_idx = cand_idx[:1000]

    pt_valid = pt[finite_mask]
    rows = []
    if n_finite >= 5 and np.nanstd(pt_valid) > 1e-12:
        sub_mat = mat[finite_mask][:, cand_idx]
        arr = sub_mat.toarray() if hasattr(sub_mat, "toarray") else np.asarray(sub_mat, dtype=np.float64)
        for j, g_idx in enumerate(cand_idx):
            expr = arr[:, j]
            if np.nanstd(expr) <= 1e-12:
                continue
            rho, pval = spearmanr(pt_valid, expr)
            if np.isfinite(rho):
                rows.append(
                    {
                        "gene": str(adata.var_names[g_idx]),
                        "spearman_rho": round(float(rho), 4),
                        "abs_rho": round(float(abs(rho)), 4),
                        "pvalue": float(pval),
                    }
                )
    pt_df = pd.DataFrame(rows)
    if not pt_df.empty:
        pt_df["padj"] = bh_fdr(pt_df["pvalue"].to_numpy())
        pt_df = pt_df.sort_values("abs_rho", ascending=False).reset_index(drop=True)

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    figures: list[str] = []
    tables: list[str] = []

    genes_path = out_dir / "pseudotime_genes.tsv"
    pt_df.to_csv(genes_path, sep="\t", index=False, encoding="utf-8")
    tables.append(str(genes_path))

    with redirect_to_stderr():
        try:
            plt.close("all")
            sc.pl.paga(adata, threshold=0.05, show=False)
            figures.append(save_fig(plt.gcf(), out_dir / "trajectory_paga.png"))
        except Exception as exc:  # noqa: BLE001
            info(f"Skipping PAGA plot: {exc}")

        if "X_umap" in adata.obsm:
            plt.close("all")
            sc.pl.umap(adata, color=[group_by, "dpt_pseudotime"], ncols=2, show=False)
            figures.append(save_fig(plt.gcf(), out_dir / "trajectory_pseudotime_umap.png"))

    saved = save_adata(adata, output_path) if output_path else None
    result = {
        "input": input_path,
        "output": saved,
        "group_by": group_by,
        "root_cell_index": int(root_idx),
        "root_selection": root_desc,
        "n_dcs": int(dcs_eff),
        "expression_source": expr_src,
        "pseudotime": {
            "min": round(float(np.min(pt_valid)), 4) if n_finite else None,
            "max": round(float(np.max(pt_valid)), 4) if n_finite else None,
            "median": round(float(np.median(pt_valid)), 4) if n_finite else None,
            "unreachable_cells": n_unreachable,
        },
        "top_pseudotime_genes": pt_df.head(top_genes).to_dict(orient="records") if not pt_df.empty else [],
        "figures": figures,
        "tables": tables,
    }
    emit(result, tool="sc_trajectory", input_path=input_path)


if __name__ == "__main__":
    main()
