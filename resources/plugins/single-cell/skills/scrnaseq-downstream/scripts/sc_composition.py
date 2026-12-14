#!/usr/bin/env python3
"""sc_composition: Replicate-level differential cell-type abundance (propeller-inspired).

Transforms per-sample cell-type proportions via logit or arcsin-sqrt, runs Welch's t-test
(2 conditions) or one-way ANOVA (>=3 conditions) with Benjamini-Hochberg FDR, and exports
proportion tables, DA statistics, and a stacked barplot.
"""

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
    load_adata,
    save_fig,
    sorted_levels,
)


def _transform_prop(p: np.ndarray, transform: str) -> np.ndarray:
    eps = 1e-4
    clipped = np.clip(p, eps, 1.0 - eps)
    if transform == "arcsin":
        return np.arcsin(np.sqrt(np.clip(p, 0.0, 1.0)))
    return np.log(clipped / (1.0 - clipped))


@click.command()
@click.option("--input", "input_path", required=True, help="Input annotated/clustered .h5ad path.")
@click.option("--output_dir", required=True, help="Output directory for DA tables and plots.")
@click.option("--group_by", default="cell_type", show_default=True, help="Cell type or cluster column in adata.obs.")
@click.option("--sample_col", required=True, help="Biological replicate / sample column in adata.obs.")
@click.option("--condition_col", required=True, help="Experimental condition column in adata.obs.")
@click.option("--reference", default=None, help="Optional reference condition level (for 2-group log2 ratio).")
@click.option(
    "--transform",
    type=click.Choice(["logit", "arcsin"]),
    default="logit",
    show_default=True,
    help="Variance-stabilizing transformation (propeller default: logit).",
)
@click.option("--min_cells_per_sample", type=int, default=20, show_default=True, help="Drop samples with fewer total cells.")
@handle_errors
def main(
    input_path: str,
    output_dir: str,
    group_by: str,
    sample_col: str,
    condition_col: str,
    reference: str | None,
    transform: str,
    min_cells_per_sample: int,
) -> None:
    """Test differential cell-type proportions across conditions at the replicate level."""
    import matplotlib.pyplot as plt

    configure_matplotlib()
    info(f"Loading {input_path}")
    adata = load_adata(input_path)

    for col in (group_by, sample_col, condition_col):
        if col not in adata.obs.columns:
            raise ValueError(f"Column '{col}' not in adata.obs. Available: {', '.join(adata.obs.columns)}")

    df = adata.obs[[group_by, sample_col, condition_col]].astype(str).copy()
    sample_totals = df[sample_col].value_counts()
    keep_samples = sample_totals[sample_totals >= min_cells_per_sample].index.tolist()
    if len(keep_samples) < 2:
        raise ValueError(
            f"Fewer than 2 samples met min_cells_per_sample={min_cells_per_sample} (kept: {len(keep_samples)})."
        )
    df = df[df[sample_col].isin(keep_samples)]

    # Build sample x cell_type count & proportion matrices
    ct_counts = pd.crosstab(df[sample_col], df[group_by])
    props = ct_counts.div(ct_counts.sum(axis=1), axis=0)
    sample_cond = df.groupby(sample_col)[condition_col].agg(lambda s: s.value_counts().index[0])
    props = props.loc[sample_cond.index]

    conds = sorted_levels(sample_cond)
    if len(conds) < 2:
        raise ValueError(f"condition_col '{condition_col}' has fewer than 2 conditions ({conds}).")

    # Determine group order
    if reference and reference in conds:
        conds = [reference] + [c for c in conds if c != reference]

    # Compute per-cell-type stats (two-sample moderated t-test or one-way ANOVA for >=3 groups)
    t_mat = _transform_prop(props.to_numpy(dtype=np.float64), transform)
    t_df = pd.DataFrame(t_mat, index=props.index, columns=props.columns)

    rows = []
    warnings: list[str] = []
    rep_counts = {c: int((sample_cond == c).sum()) for c in conds}
    low_rep = [c for c, n in rep_counts.items() if n < 2]
    if low_rep:
        warnings.append(f"Condition(s) {low_rep} have <2 biological replicates; statistical tests will return NaN.")

    for ct in props.columns:
        groups_t = [t_df.loc[sample_cond == c, ct].to_numpy() for c in conds]
        groups_p = [props.loc[sample_cond == c, ct].to_numpy() for c in conds]
        if any(len(g) < 2 for g in groups_t) or all(np.nanstd(g) < 1e-12 for g in groups_t):
            stat_val, pval = np.nan, np.nan
        elif len(conds) == 2:
            res = stats.ttest_ind(groups_t[1], groups_t[0], equal_var=False)
            stat_val, pval = float(res.statistic), float(res.pvalue)
        else:
            res = stats.f_oneway(*groups_t)
            stat_val, pval = float(res.statistic), float(res.pvalue)

        row: dict = {
            "cell_type": str(ct),
            "test": "welch_t" if len(conds) == 2 else "oneway_anova",
            "statistic": round(stat_val, 4) if np.isfinite(stat_val) else None,
            "pvalue": float(pval) if np.isfinite(pval) else None,
        }
        for c, gp in zip(conds, groups_p):
            row[f"mean_prop_{c}"] = round(float(np.mean(gp)), 5)
        if len(conds) == 2:
            m0 = max(float(np.mean(groups_p[0])), 1e-6)
            m1 = max(float(np.mean(groups_p[1])), 1e-6)
            row["log2_prop_ratio"] = round(float(np.log2(m1 / m0)), 4)
        rows.append(row)

    da_df = pd.DataFrame(rows)
    pvals = np.array([r if r is not None else np.nan for r in da_df["pvalue"]], dtype=np.float64)
    da_df["padj"] = bh_fdr(pvals)
    da_df = da_df.sort_values("pvalue", na_position="last").reset_index(drop=True)

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    prop_path = out_dir / "composition_proportions.tsv"
    da_path = out_dir / "composition_da_results.tsv"

    prop_out = props.copy()
    prop_out.insert(0, condition_col, sample_cond.loc[props.index].values)
    prop_out.index.name = sample_col
    prop_out.to_csv(prop_path, sep="\t", encoding="utf-8")
    da_df.to_csv(da_path, sep="\t", index=False, encoding="utf-8")

    # Plots: stacked barplot by sample
    figures: list[str] = []
    fig, ax = plt.subplots(figsize=(max(7, 0.7 * len(props)), 4.8))
    order = sample_cond.sort_values().index
    props.loc[order].plot(kind="bar", stacked=True, ax=ax, colormap="tab20", width=0.8)
    ax.set_ylabel("Cell-Type Proportion")
    ax.set_xlabel(sample_col)
    ax.set_title(f"Cell-Type Composition by {sample_col} ({condition_col})")
    ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False, title=group_by)
    fig.tight_layout()
    figures.append(save_fig(fig, out_dir / "composition_stacked_bar.png"))

    n_sig = int((da_df["padj"].fillna(1.0) <= 0.05).sum())
    result = {
        "input": input_path,
        "group_by": group_by,
        "sample_col": sample_col,
        "condition_col": condition_col,
        "conditions": conds,
        "n_samples": int(len(props)),
        "n_cell_types": int(props.shape[1]),
        "transform": transform,
        "n_significant_fdr05": n_sig,
        "warnings": warnings,
        "top_results": da_df.head(15).to_dict(orient="records"),
        "figures": figures,
        "tables": [str(prop_path), str(da_path)],
    }
    emit(result, tool="sc_composition", input_path=input_path)


if __name__ == "__main__":
    main()
