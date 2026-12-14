#!/usr/bin/env python3
"""sc_geneset: Single-cell gene-set module scoring (sc.tl.score_genes) and marker ORA.

Scores GMT / JSON gene sets on unscaled `lognorm` expression, runs per-group
Mann-Whitney U tests with BH FDR, and optionally performs hypergeometric ORA on
cluster marker tables against an explicit expressed-gene background universe.
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

import click
import numpy as np
import pandas as pd
from scipy.stats import hypergeom, mannwhitneyu

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_LIB_DIR = os.path.abspath(os.path.join(_SCRIPT_DIR, "..", "..", "..", "lib"))
sys.path.insert(0, _LIB_DIR if os.path.isfile(os.path.join(_LIB_DIR, "_common.py")) else _SCRIPT_DIR)
from _common import (
    bh_fdr,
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


def _load_genesets(path: str) -> dict[str, list[str]]:
    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(f"Gene set file not found: {p}")
    if p.suffix.lower() == ".json":
        data = json.loads(p.read_text(encoding="utf-8"))
        return {str(k): [str(g).strip() for g in v if str(g).strip()] for k, v in data.items()}
    sets: dict[str, list[str]] = {}
    with open(p, "r", encoding="utf-8") as fh:
        for line in fh:
            parts = [x.strip() for x in line.rstrip("\r\n").split("\t") if x.strip()]
            if len(parts) >= 3:
                sets[parts[0]] = parts[2:]
    if not sets:
        raise ValueError(f"No valid GMT/JSON gene sets parsed from {p}")
    return sets


@click.command()
@click.option("--input", "input_path", required=True, help="Input .h5ad path.")
@click.option("--genesets", "genesets_path", required=True, help="GMT or JSON gene sets file.")
@click.option("--output", "output_path", default=None, help="Optional output .h5ad with scores in obs.")
@click.option("--output_dir", required=True, help="Output directory for score tables, ORA, and heatmap.")
@click.option("--group_by", default="leiden", show_default=True, help="Cluster or cell_type column in adata.obs.")
@click.option("--min_genes", type=int, default=3, show_default=True, help="Minimum genes matched to score a gene set.")
@click.option("--max_sets", type=int, default=50, show_default=True, help="Maximum gene sets to score.")
@click.option("--markers_table", default=None, help="Optional DGE/markers TSV (group, names, pvals_adj) for hypergeometric ORA.")
@handle_errors
def main(
    input_path: str,
    genesets_path: str,
    output_path: str | None,
    output_dir: str,
    group_by: str,
    min_genes: int,
    max_sets: int,
    markers_table: str | None,
) -> None:
    """Score gene sets per cell on unscaled lognorm expression and optionally run marker ORA."""
    import matplotlib.pyplot as plt
    import scanpy as sc
    import seaborn as sns

    configure_matplotlib()
    info(f"Loading {input_path}")
    adata = load_adata(input_path)
    if group_by not in adata.obs.columns:
        raise ValueError(f"group_by '{group_by}' not in adata.obs.")

    raw_sets = _load_genesets(genesets_path)
    work = adata.copy()
    if "lognorm" in adata.layers:
        work.X = adata.layers["lognorm"].copy()
    elif adata.raw is not None and adata.raw.n_vars == adata.n_vars:
        work.X = adata.raw.X.copy()
    elif infer_value_semantics(work.X) == "scaled_or_centered":
        raise ValueError("sc_geneset requires unscaled log-normalized expression (layers['lognorm'] or raw.X), but X is scaled/negative.")

    var_upper = {str(g).upper(): str(g) for g in work.var_names}
    scored_sets: dict[str, list[str]] = {}
    ctrl_sz = min(50, max(5, work.n_vars // 4))
    n_bins = min(25, max(5, work.n_vars // 5))
    with redirect_to_stderr():
        for name, genes in list(raw_sets.items())[:max_sets]:
            present = list(dict.fromkeys(var_upper[g.upper()] for g in genes if g.upper() in var_upper))
            if len(present) < min_genes:
                continue
            col = f"gs_{name}"
            sc.tl.score_genes(work, gene_list=present, score_name=col, ctrl_size=ctrl_sz, n_bins=n_bins, use_raw=False)
            adata.obs[col] = work.obs[col].to_numpy()
            scored_sets[name] = present

    if not scored_sets:
        raise ValueError(f"No gene sets had >= {min_genes} genes matching adata.var_names.")

    levels = sorted_levels(work.obs[group_by])
    groups_arr = work.obs[group_by].astype(str).to_numpy()
    summary_rows = []
    mean_mat = pd.DataFrame(index=levels, columns=list(scored_sets.keys()), dtype=np.float64)

    for gs_name in scored_sets:
        vals = work.obs[f"gs_{gs_name}"].to_numpy(dtype=np.float64)
        for grp in levels:
            in_g = vals[groups_arr == grp]
            out_g = vals[groups_arr != grp]
            mean_in = float(np.nanmean(in_g))
            mean_out = float(np.nanmean(out_g)) if len(out_g) else np.nan
            mean_mat.loc[grp, gs_name] = mean_in
            if len(in_g) >= 2 and len(out_g) >= 2:
                _, pval = mannwhitneyu(in_g, out_g, alternative="two-sided")
            else:
                pval = np.nan
            summary_rows.append(
                {
                    "group": grp,
                    "geneset": gs_name,
                    "n_genes_matched": len(scored_sets[gs_name]),
                    "mean_score": round(mean_in, 4),
                    "delta_vs_rest": round(mean_in - mean_out, 4) if np.isfinite(mean_out) else None,
                    "pvalue": float(pval) if np.isfinite(pval) else None,
                }
            )

    summary_df = pd.DataFrame(summary_rows)
    pvals = np.array([r if r is not None else np.nan for r in summary_df["pvalue"]], dtype=np.float64)
    summary_df["padj"] = bh_fdr(pvals)
    summary_df = summary_df.sort_values(["group", "pvalue"], na_position="last").reset_index(drop=True)

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    score_path = out_dir / "geneset_scores_by_group.tsv"
    summary_df.to_csv(score_path, sep="\t", index=False, encoding="utf-8")
    tables = [str(score_path)]

    # Optional hypergeometric ORA on markers table
    ora_count = 0
    if markers_table:
        mp = Path(markers_table)
        if not mp.is_file():
            raise FileNotFoundError(f"markers_table not found: {mp}")
        sep = "," if mp.suffix.lower() == ".csv" else "\t"
        mdf = pd.read_csv(mp, sep=sep)
        bg = set(var_upper.values())
        N = len(bg)
        ora_rows = []
        if "group" in mdf.columns and "names" in mdf.columns:
            for grp, sub in mdf.groupby("group"):
                sig = sub[sub["pvals_adj"] <= 0.05] if "pvals_adj" in sub.columns else sub
                q_genes = {var_upper[g.upper()] for g in sig["names"].astype(str) if g.upper() in var_upper}
                if not q_genes:
                    continue
                for gs_name, gs_genes in scored_sets.items():
                    gs_set = set(gs_genes) & bg
                    ov = q_genes & gs_set
                    if not ov:
                        continue
                    pval = float(hypergeom.sf(len(ov) - 1, N, len(gs_set), len(q_genes)))
                    ora_rows.append(
                        {
                            "group": str(grp),
                            "geneset": gs_name,
                            "overlap": len(ov),
                            "set_size": len(gs_set),
                            "query_size": len(q_genes),
                            "background_size": N,
                            "pvalue": pval,
                            "genes": ",".join(sorted(ov)[:15]),
                        }
                    )
        if ora_rows:
            ora_df = pd.DataFrame(ora_rows)
            ora_df["padj"] = bh_fdr(ora_df["pvalue"].to_numpy())
            ora_df = ora_df.sort_values("pvalue").reset_index(drop=True)
            ora_path = out_dir / "geneset_ora.tsv"
            ora_df.to_csv(ora_path, sep="\t", index=False, encoding="utf-8")
            tables.append(str(ora_path))
            ora_count = int(len(ora_df))

    # Heatmap of top gene sets
    figures: list[str] = []
    plot_df = mean_mat.iloc[:, : min(25, mean_mat.shape[1])]
    fig, ax = plt.subplots(figsize=(max(6, 0.55 * plot_df.shape[1]), max(4, 0.45 * plot_df.shape[0])))
    sns.heatmap(plot_df, cmap="RdBu_r", center=0, ax=ax, linewidths=0.3)
    ax.set_title(f"Mean Gene-Set Module Scores by {group_by}")
    fig.tight_layout()
    figures.append(save_fig(fig, out_dir / "geneset_score_heatmap.png"))

    saved = save_adata(adata, output_path) if output_path else None
    result = {
        "input": input_path,
        "output": saved,
        "group_by": group_by,
        "n_genesets_scored": len(scored_sets),
        "n_ora_tests": ora_count,
        "top_scores": summary_df.sort_values("delta_vs_rest", ascending=False).head(15).to_dict(orient="records"),
        "figures": figures,
        "tables": tables,
    }
    emit(result, tool="sc_geneset", input_path=input_path)


if __name__ == "__main__":
    main()
