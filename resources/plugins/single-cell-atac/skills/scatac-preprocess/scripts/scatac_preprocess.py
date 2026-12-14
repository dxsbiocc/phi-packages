#!/usr/bin/env python3
"""scatac_preprocess: Tile matrix, ENCODE blacklist masking, feature selection, spectral embedding, UMAP & Leiden."""

from __future__ import annotations

import os
import shutil
import sys
from pathlib import Path

import click
import numpy as np
import pandas as pd

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_LIB_DIR = os.path.abspath(os.path.join(_SCRIPT_DIR, "..", "..", "..", "lib"))
sys.path.insert(0, _LIB_DIR if os.path.isfile(os.path.join(_LIB_DIR, "_common.py")) else _SCRIPT_DIR)
from _blacklist import resolve_blacklist
from _common import (
    configure_matplotlib,
    emit,
    handle_errors,
    info,
    obs_to_pandas,
    open_snap,
    parse_float_list,
    redirect_to_stderr,
    save_fig,
)


@click.command()
@click.option("--input", "input_path", required=True, help="Input QC-filtered SnapATAC2 .h5ad path.")
@click.option("--output", "output_path", required=True, help="Output processed .h5ad path.")
@click.option("--output_dir", default=None, help="Directory for UMAP and cluster summary outputs.")
@click.option("--bin_size", type=int, default=500, show_default=True, help="Genomic tile bin size in bp (default 500).")
@click.option("--n_features", type=int, default=50000, show_default=True, help="Number of top variable tiles/peaks to select.")
@click.option("--genome", default="hg38", show_default=True, help="Genome build for offline ENCODE blacklist (hg38/mm10).")
@click.option("--blacklist", default=None, help="Optional custom blacklist BED file.")
@click.option("--n_comps", type=int, default=30, show_default=True, help="Number of spectral embedding components.")
@click.option("--n_neighbors", type=int, default=15, show_default=True, help="k-NN neighbors for graph construction.")
@click.option("--resolutions", multiple=True, help="Leiden clustering resolution(s), e.g. 0.5,1.0 (default 0.5).")
@click.option("--seed", type=int, default=42, show_default=True, help="Random seed.")
@handle_errors
def main(
    input_path: str,
    output_path: str,
    output_dir: str | None,
    bin_size: int,
    n_features: int,
    genome: str,
    blacklist: str | None,
    n_comps: int,
    n_neighbors: int,
    resolutions: tuple[str, ...],
    seed: int,
) -> None:
    """Build tile matrix, select features, run spectral embedding, k-NN, UMAP, and Leiden clustering."""
    import matplotlib.pyplot as plt
    import snapatac2 as snap

    res_list = parse_float_list(resolutions, [0.5])
    if any(r <= 0 for r in res_list):
        raise ValueError(f"Resolutions must be > 0, got {res_list}.")

    configure_matplotlib()
    in_p = Path(input_path)
    out_p = Path(output_path)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    if in_p.resolve() != out_p.resolve():
        shutil.copy2(in_p, out_p)

    out_dir = Path(output_dir) if output_dir else out_p.parent
    out_dir.mkdir(parents=True, exist_ok=True)
    figures: list[str] = []
    tables: list[str] = []

    bl_path, bl_is_temp = resolve_blacklist(genome=genome, blacklist=blacklist)
    try:
        with open_snap(out_p, backed="r+") as adata:
            if adata.n_obs < 5:
                raise ValueError(f"scatac_preprocess requires >= 5 cells (got {adata.n_obs}).")
            with redirect_to_stderr():
                if adata.n_vars == 0:
                    info(f"Building {bin_size} bp tile matrix")
                    snap.pp.add_tile_matrix(adata, bin_size=bin_size)
                n_feat_eff = min(n_features, adata.n_vars)
                info(f"Selecting {n_feat_eff} variable features (blacklist={bl_path or 'none'})")
                snap.pp.select_features(adata, n_features=n_feat_eff, blacklist=bl_path)

                comps_eff = max(2, min(n_comps, adata.n_obs - 2, n_feat_eff - 1))
                info(f"Running spectral embedding (n_comps={comps_eff})")
                snap.tl.spectral(adata, n_comps=comps_eff, random_state=seed)
                snap.pp.knn(adata, n_neighbors=min(n_neighbors, adata.n_obs - 1), random_state=seed)
                snap.tl.umap(adata, random_state=seed)

                cluster_summary = []
                for r in res_list:
                    key = f"leiden_{str(r).replace('.', '_')}"
                    snap.tl.leiden(adata, resolution=r, key_added=key, random_state=seed)
                    obs_df = obs_to_pandas(adata)
                    vc = obs_df[key].astype(str).value_counts().sort_index()
                    cluster_summary.append({"resolution": float(r), "key": key, "n_clusters": int(len(vc)), "sizes": vc.to_dict()})

                prim_key = cluster_summary[0]["key"]
                obs_df = obs_to_pandas(adata)
                adata.obs["leiden"] = list(obs_df[prim_key].astype(str))

            umap_xy = np.asarray(adata.obsm["X_umap"], dtype=np.float64)
            labels = obs_df[prim_key].astype(str)
            cats = sorted(labels.unique())
            cmap = plt.get_cmap("tab20" if len(cats) > 10 else "tab10")
            fig, ax = plt.subplots(figsize=(6.5, 5.5))
            for idx_c, cat in enumerate(cats):
                m = (labels == cat).to_numpy()
                ax.scatter(umap_xy[m, 0], umap_xy[m, 1], s=8, alpha=0.75, color=cmap(idx_c % cmap.N), label=cat, edgecolors="none")
            ax.set_xlabel("UMAP1")
            ax.set_ylabel("UMAP2")
            ax.set_title(f"scATAC Spectral UMAP (leiden, n={len(cats)} clusters)")
            ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False, markerscale=2)
            fig.tight_layout()
            figures.append(save_fig(fig, out_dir / "scatac_umap_clusters.png"))

            tbl_path = out_dir / "scatac_cluster_summary.tsv"
            rows = [
                {"resolution": c["resolution"], "cluster": cl, "n_cells": cnt}
                for c in cluster_summary
                for cl, cnt in c["sizes"].items()
            ]
            pd.DataFrame(rows).to_csv(tbl_path, sep="\t", index=False, encoding="utf-8")
            tables.append(str(tbl_path))
            n_obs = int(adata.n_obs)
            n_vars = int(adata.n_vars)
    finally:
        if bl_is_temp and bl_path and os.path.exists(bl_path):
            try:
                os.remove(bl_path)
            except OSError:
                pass

    result = {
        "input": input_path,
        "output": str(out_p),
        "n_cells": n_obs,
        "n_features": n_vars,
        "n_selected_features": int(n_feat_eff),
        "n_comps": int(comps_eff),
        "resolutions": cluster_summary,
        "figures": figures,
        "tables": tables,
    }
    emit(result, tool="scatac_preprocess", input_path=input_path)


if __name__ == "__main__":
    main()
