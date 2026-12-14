#!/usr/bin/env python3
"""st_niche: Spatial niche/microenvironment discovery (neighborhood composition clustering) + optional replicate DA."""

from __future__ import annotations

import os
import sys
from pathlib import Path

import click
import numpy as np
import pandas as pd
from scipy import stats

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_LIB_DIR = os.path.abspath(os.path.join(_SCRIPT_DIR, "..", "..", "..", "lib"))
sys.path.insert(0, _LIB_DIR if os.path.isfile(os.path.join(_LIB_DIR, "_common.py")) else _SCRIPT_DIR)
from _common import (
    bh_fdr,
    configure_matplotlib,
    emit,
    handle_errors,
    info,
    load_spatial_adata,
    plot_spatial_scatter,
    redirect_to_stderr,
    save_adata,
    sorted_levels,
)


@click.command()
@click.option("--input", "input_path", required=True, help="Input spatial .h5ad with obsm['spatial'].")
@click.option("--output", "output_path", default=None, help="Output .h5ad storing obs['niche'].")
@click.option("--output_dir", required=True, help="Output directory for niche map and summary tables.")
@click.option("--group_by", default="leiden", show_default=True, help="Cell-type or cluster column used to build local neighborhood composition.")
@click.option("--n_niches", type=int, default=5, show_default=True, help="Number of spatial niches (k-means on neighborhood composition).")
@click.option("--n_neighs", type=int, default=12, show_default=True, help="Spatial neighbors defining each spot/cell's local niche.")
@click.option("--sample_col", default=None, help="Optional replicate sample column for cross-condition niche DA.")
@click.option("--condition_col", default=None, help="Optional condition column for cross-condition niche DA.")
@click.option("--seed", type=int, default=42, show_default=True, help="Random seed.")
@handle_errors
def main(
    input_path: str,
    output_path: str | None,
    output_dir: str,
    group_by: str,
    n_niches: int,
    n_neighs: int,
    sample_col: str | None,
    condition_col: str | None,
    seed: int,
) -> None:
    """Discover multicellular spatial niches via local neighborhood composition clustering."""
    import squidpy as sq
    from sklearn.cluster import KMeans

    if n_niches < 2 or n_neighs < 1:
        raise ValueError("n_niches must be >= 2 and n_neighs must be >= 1.")
    configure_matplotlib()
    adata, _ = load_spatial_adata(input_path)
    if "spatial" not in adata.obsm:
        raise ValueError("obsm['spatial'] missing; st_niche requires spatial coordinates.")
    if group_by not in adata.obs.columns:
        raise ValueError(f"group_by '{group_by}' not in adata.obs.")
    if bool(sample_col) != bool(condition_col):
        raise ValueError("--sample_col and --condition_col must be provided together.")

    with redirect_to_stderr():
        sq.gr.spatial_neighbors(adata, n_neighs=min(n_neighs, adata.n_obs - 1), coord_type="generic")

    adj = adata.obsp["spatial_connectivities"]
    labels = adata.obs[group_by].astype(str)
    cats = sorted_levels(labels)
    one_hot = np.zeros((adata.n_obs, len(cats)), dtype=np.float64)
    cat_to_i = {c: i for i, c in enumerate(cats)}
    for i, lbl in enumerate(labels):
        one_hot[i, cat_to_i[lbl]] = 1.0

    # Local neighborhood composition = normalized adjacency @ one_hot + self
    comp = np.asarray(adj @ one_hot, dtype=np.float64) + one_hot
    row_sum = np.maximum(comp.sum(axis=1, keepdims=True), 1e-12)
    comp = comp / row_sum

    k_eff = max(2, min(n_niches, adata.n_obs - 1))
    info(f"Clustering {adata.n_obs} spots/cells into {k_eff} spatial niches")
    km = KMeans(n_clusters=k_eff, n_init=10, random_state=seed).fit(comp)
    adata.obs["niche"] = pd.Categorical([f"Niche_{c}" for c in km.labels_])
    adata.obsm["niche_composition"] = comp.astype(np.float32)

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    comp_df = pd.DataFrame(comp, columns=cats)
    comp_df["niche"] = adata.obs["niche"].astype(str).values
    niche_profile = comp_df.groupby("niche").mean()
    prof_p = out_dir / "st_niche_composition.tsv"
    niche_profile.to_csv(prof_p, sep="\t", encoding="utf-8")
    tables = [str(prof_p)]

    da_sig = 0
    if sample_col and condition_col:
        for col in (sample_col, condition_col):
            if col not in adata.obs.columns:
                raise ValueError(f"Column '{col}' not in adata.obs.")
        df_s = adata.obs[["niche", sample_col, condition_col]].astype(str)
        ct = pd.crosstab(df_s[sample_col], df_s["niche"])
        props = ct.div(ct.sum(axis=1), axis=0)
        s_cond = df_s.groupby(sample_col)[condition_col].agg(lambda s: s.value_counts().index[0])
        conds = sorted_levels(s_cond)
        if len(conds) >= 2:
            da_rows = []
            for nc in props.columns:
                logit_p = np.log(np.clip(props[nc].to_numpy(), 1e-4, 1 - 1e-4) / (1 - np.clip(props[nc].to_numpy(), 1e-4, 1 - 1e-4)))
                grps = [logit_p[(s_cond == c).to_numpy()] for c in conds]
                if any(len(g) < 2 for g in grps) or all(np.nanstd(g) < 1e-12 for g in grps):
                    pval = np.nan
                elif len(conds) == 2:
                    pval = float(stats.ttest_ind(grps[1], grps[0], equal_var=False).pvalue)
                else:
                    pval = float(stats.f_oneway(*grps).pvalue)
                da_rows.append({"niche": str(nc), "pvalue": pval if np.isfinite(pval) else None})
            da_df = pd.DataFrame(da_rows)
            da_df["padj"] = bh_fdr(np.array([r if r is not None else np.nan for r in da_df["pvalue"]], dtype=np.float64))
            da_p = out_dir / "st_niche_da.tsv"
            da_df.to_csv(da_p, sep="\t", index=False, encoding="utf-8")
            tables.append(str(da_p))
            da_sig = int((da_df["padj"].fillna(1.0) <= 0.05).sum())

    fig_p = plot_spatial_scatter(adata, "niche", out_dir / "spatial_niches.png", f"Spatial Niches (k={k_eff})")
    saved = save_adata(adata, output_path) if output_path else None
    result = {
        "input": input_path,
        "output": saved,
        "group_by": group_by,
        "n_niches": k_eff,
        "niche_counts": adata.obs["niche"].astype(str).value_counts().to_dict(),
        "n_significant_niche_da": da_sig,
        "figures": [fig_p],
        "tables": tables,
    }
    emit(result, tool="st_niche", input_path=input_path)


if __name__ == "__main__":
    main()
