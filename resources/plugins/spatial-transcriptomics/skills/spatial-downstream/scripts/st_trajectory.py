#!/usr/bin/env python3
"""st_trajectory: Spatial PAGA lineage connectivity and Diffusion Pseudotime (DPT) projected onto tissue coordinates."""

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
    load_spatial_adata,
    plot_spatial_scatter,
    redirect_to_stderr,
    save_adata,
    save_fig,
    sorted_levels,
)


@click.command()
@click.option("--input", "input_path", required=True, help="Input clustered spatial .h5ad with neighbor graph.")
@click.option("--output", "output_path", default=None, help="Output .h5ad storing PAGA/diffmap/dpt_pseudotime.")
@click.option("--output_dir", required=True, help="Output directory for spatial pseudotime map and gene trends.")
@click.option("--group_by", default="leiden", show_default=True, help="Cluster/domain/niche column in adata.obs.")
@click.option("--root_cluster", default=None, help="Biologically chosen starting cluster/domain.")
@click.option("--n_dcs", type=int, default=10, show_default=True, help="Diffusion components for DPT.")
@handle_errors
def main(
    input_path: str,
    output_path: str | None,
    output_dir: str,
    group_by: str,
    root_cluster: str | None,
    n_dcs: int,
) -> None:
    """Compute PAGA + Diffusion Pseudotime and map pseudotime onto spatial tissue coordinates."""
    import matplotlib.pyplot as plt
    import scanpy as sc

    configure_matplotlib()
    adata, _ = load_spatial_adata(input_path)
    if group_by not in adata.obs.columns:
        raise ValueError(f"group_by '{group_by}' not in adata.obs.")
    if "neighbors" not in adata.uns:
        raise ValueError("Expression neighbor graph missing; run st_preprocess first.")
    if adata.n_obs < 5:
        raise ValueError("st_trajectory requires >= 5 spots/cells.")

    adata.obs[group_by] = adata.obs[group_by].astype(str).astype("category")
    levels = sorted_levels(adata.obs[group_by])
    if len(levels) < 2:
        raise ValueError(f"st_trajectory requires >= 2 groups in '{group_by}'.")
    target = str(root_cluster) if root_cluster is not None else levels[0]
    if target not in levels:
        raise ValueError(f"root_cluster '{target}' not in '{group_by}'. Available: {levels}")

    n_comps = max(3, min(max(n_dcs, 15), adata.n_obs - 2))
    dcs_eff = max(2, min(n_dcs, n_comps - 1))
    with redirect_to_stderr():
        sc.tl.paga(adata, groups=group_by)
        sc.tl.diffmap(adata, n_comps=n_comps)
        cl_idx = np.flatnonzero(adata.obs[group_by].astype(str).to_numpy() == target)
        coords = np.asarray(adata.obsm["X_diffmap"][cl_idx], dtype=np.float64)
        medoid = int(cl_idx[int(np.argmin(np.linalg.norm(coords - coords.mean(axis=0), axis=1)))])
        adata.uns["iroot"] = medoid
        sc.tl.dpt(adata, n_dcs=dcs_eff)

    pt = adata.obs["dpt_pseudotime"].to_numpy(dtype=np.float64)
    finite = np.isfinite(pt)
    mat, _ = get_expression_matrix(adata)
    cand = np.flatnonzero(adata.var["highly_variable"].to_numpy()) if "highly_variable" in adata.var.columns else np.arange(min(500, adata.n_vars))
    cand = cand[:500]
    rows = []
    if int(finite.sum()) >= 5 and np.nanstd(pt[finite]) > 1e-12:
        sub = mat[finite][:, cand]
        arr = sub.toarray() if hasattr(sub, "toarray") else np.asarray(sub, dtype=np.float64)
        for j, g_idx in enumerate(cand):
            if np.nanstd(arr[:, j]) <= 1e-12:
                continue
            rho, pval = spearmanr(pt[finite], arr[:, j])
            if np.isfinite(rho):
                rows.append({"gene": str(adata.var_names[g_idx]), "spearman_rho": round(float(rho), 4), "pvalue": float(pval)})
    pt_df = pd.DataFrame(rows)
    if not pt_df.empty:
        pt_df["padj"] = bh_fdr(pt_df["pvalue"].to_numpy())
        pt_df = pt_df.reindex(pt_df["spearman_rho"].abs().sort_values(ascending=False).index).reset_index(drop=True)

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    tbl_p = out_dir / "st_pseudotime_genes.tsv"
    pt_df.to_csv(tbl_p, sep="\t", index=False, encoding="utf-8")

    figures: list[str] = []
    if "spatial" in adata.obsm:
        figures.append(plot_spatial_scatter(adata, "dpt_pseudotime", out_dir / "spatial_pseudotime.png", f"Spatial DPT Pseudotime (root={target})"))
    with redirect_to_stderr():
        try:
            plt.close("all")
            sc.pl.paga(adata, threshold=0.05, show=False)
            figures.append(save_fig(plt.gcf(), out_dir / "spatial_paga.png"))
        except Exception as exc:  # noqa: BLE001
            info(f"Skipping PAGA plot: {exc}")

    saved = save_adata(adata, output_path) if output_path else None
    result = {
        "input": input_path,
        "output": saved,
        "group_by": group_by,
        "root_cluster": target,
        "root_index": medoid,
        "unreachable": int(adata.n_obs - int(finite.sum())),
        "top_genes": pt_df.head(20).to_dict(orient="records") if not pt_df.empty else [],
        "figures": figures,
        "tables": [str(tbl_p)],
    }
    emit(result, tool="st_trajectory", input_path=input_path)


if __name__ == "__main__":
    main()
