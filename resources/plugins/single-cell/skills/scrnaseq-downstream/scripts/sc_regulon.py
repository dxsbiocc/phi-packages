#!/usr/bin/env python3
"""sc_regulon: Single-cell TF regulon activity scoring via weighted ULM or AUCell.

Computes per-cell transcription factor activity from a TF-target network TSV/CSV
(`source`, `target`, optional `weight` e.g. CollecTRI / DoRothEA) on unscaled `lognorm`
expression, stores activity in `adata.obsm["X_regulon"]`, tests per-group enrichment
via Mann-Whitney U + BH FDR, and exports `regulon_activity_by_group.tsv` and a heatmap.
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

import click
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_LIB_DIR = os.path.abspath(os.path.join(_SCRIPT_DIR, "..", "..", "..", "lib"))
sys.path.insert(0, _LIB_DIR if os.path.isfile(os.path.join(_LIB_DIR, "_common.py")) else _SCRIPT_DIR)
from _common import (
    bh_fdr,
    configure_matplotlib,
    emit,
    get_expression_matrix,
    handle_errors,
    infer_value_semantics,
    info,
    load_adata,
    save_adata,
    save_fig,
    sorted_levels,
)


def _load_network(path: str) -> pd.DataFrame:
    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(f"Regulon network file not found: {p}")
    sep = "," if p.suffix.lower() == ".csv" else "\t"
    df = pd.read_csv(p, sep=sep)
    cols = {c.strip().lower(): c for c in df.columns}
    src = cols.get("source_genesymbol") or cols.get("source") or cols.get("tf") or cols.get("regulator")
    tgt = cols.get("target_genesymbol") or cols.get("target") or cols.get("gene")
    if not src or not tgt:
        raise ValueError("Regulon network requires 'source_genesymbol'/'source'/'tf' and 'target_genesymbol'/'target'/'gene' columns.")
    w_col = cols.get("weight") or cols.get("mor")
    if w_col:
        weights = pd.to_numeric(df[w_col], errors="coerce").fillna(1.0)
    elif "is_stimulation" in cols and "is_inhibition" in cols:
        stim = pd.to_numeric(df[cols["is_stimulation"]], errors="coerce").fillna(0.0)
        inhib = pd.to_numeric(df[cols["is_inhibition"]], errors="coerce").fillna(0.0)
        weights = np.where((inhib > 0) & (stim == 0), -1.0, 1.0)
    else:
        weights = 1.0
    out = pd.DataFrame(
        {
            "source": df[src].astype(str).str.strip(),
            "target": df[tgt].astype(str).str.strip(),
            "weight": weights,
        }
    )
    return out.dropna(subset=["source", "target"])


def _score_ulm(X_dense: np.ndarray, W: np.ndarray) -> np.ndarray:
    """Fast vectorized weighted univariate linear model (t-statistic / weighted dot-product)."""
    # Center genes per cell and normalize weights per TF
    X_c = X_dense - X_dense.mean(axis=1, keepdims=True)
    X_std = X_c.std(axis=1, keepdims=True)
    X_std[X_std < 1e-12] = 1.0
    X_z = X_c / X_std
    W_c = W - W.mean(axis=0, keepdims=True)
    W_norm = np.linalg.norm(W_c, axis=0, keepdims=True)
    W_norm[W_norm < 1e-12] = 1.0
    W_u = W_c / W_norm
    return (X_z @ W_u) / np.sqrt(max(1, X_dense.shape[1]))


def _score_aucell(X_dense: np.ndarray, tf_targets: list[list[int]], top_frac: float = 0.05) -> np.ndarray:
    """Rank-based AUCell recovery curve AUC over top `top_frac` expressed genes per cell."""
    n_cells, n_genes = X_dense.shape
    k_top = max(5, min(n_genes, int(round(n_genes * top_frac))))
    ranks = np.argsort(np.argsort(-X_dense, axis=1), axis=1)  # 0 = highest expressed
    scores = np.zeros((n_cells, len(tf_targets)), dtype=np.float64)
    for j, t_idx in enumerate(tf_targets):
        r_sub = ranks[:, t_idx]
        # Recovery AUC approximation: mean of max(0, 1 - rank / k_top)
        contrib = np.maximum(0.0, 1.0 - r_sub / float(k_top))
        scores[:, j] = contrib.mean(axis=1)
    return scores


@click.command()
@click.option("--input", "input_path", required=True, help="Input clustered/annotated .h5ad path.")
@click.option("--network", "network_path", required=True, help="TF-target network TSV/CSV (source, target, weight).")
@click.option("--output", "output_path", default=None, help="Optional output .h5ad storing obsm['X_regulon'].")
@click.option("--output_dir", required=True, help="Output directory for regulon tables and heatmap.")
@click.option("--group_by", default="leiden", show_default=True, help="Cluster or cell_type column in adata.obs.")
@click.option(
    "--method",
    type=click.Choice(["ulm", "aucell"]),
    default="ulm",
    show_default=True,
    help="Scoring method (weighted ULM or rank-based AUCell).",
)
@click.option("--min_targets", type=int, default=5, show_default=True, help="Minimum matched targets per TF.")
@click.option("--top_n", type=int, default=20, show_default=True, help="Top variable TFs to plot in heatmap.")
@handle_errors
def main(
    input_path: str,
    network_path: str,
    output_path: str | None,
    output_dir: str,
    group_by: str,
    method: str,
    min_targets: int,
    top_n: int,
) -> None:
    """Infer single-cell TF regulon activity via ULM or AUCell."""
    import matplotlib.pyplot as plt
    import seaborn as sns

    configure_matplotlib()
    info(f"Loading {input_path}")
    adata = load_adata(input_path)
    if group_by not in adata.obs.columns:
        raise ValueError(f"group_by '{group_by}' not in adata.obs.")

    net = _load_network(network_path)
    var_upper = {str(g).upper(): i for i, g in enumerate(adata.var_names)}
    net["var_idx"] = net["target"].str.upper().map(var_upper)
    net = net.dropna(subset=["var_idx"]).copy()
    net["var_idx"] = net["var_idx"].astype(int)

    tf_groups = []
    for tf, sub in net.groupby("source"):
        sub_dedup = sub.drop_duplicates(subset=["var_idx"])
        if len(sub_dedup) >= min_targets:
            tf_groups.append((str(tf), sub_dedup["var_idx"].to_numpy(), sub_dedup["weight"].to_numpy(dtype=np.float64)))

    if not tf_groups:
        raise ValueError(f"No TFs had >= {min_targets} targets matching adata.var_names.")

    mat, expr_src = get_expression_matrix(adata)
    if expr_src == "X" and infer_value_semantics(mat) == "scaled_or_centered":
        raise ValueError("sc_regulon requires unscaled log-normalized expression (layers['lognorm'] or raw.X), not scaled X.")
    X_dense = mat.toarray().astype(np.float64) if hasattr(mat, "toarray") else np.asarray(mat, dtype=np.float64)
    tf_names = [t[0] for t in tf_groups]

    info(f"Scoring {len(tf_names)} TFs with {method} on {expr_src}")
    if method == "ulm":
        W = np.zeros((adata.n_vars, len(tf_groups)), dtype=np.float64)
        for j, (_, idxs, wts) in enumerate(tf_groups):
            W[idxs, j] = wts
        act = _score_ulm(X_dense, W)
    else:
        act = _score_aucell(X_dense, [idxs.tolist() for _, idxs, _ in tf_groups])

    adata.obsm["X_regulon"] = act.astype(np.float32)
    adata.uns["regulon_names"] = tf_names

    # Group enrichment
    levels = sorted_levels(adata.obs[group_by])
    grp_arr = adata.obs[group_by].astype(str).to_numpy()
    mean_mat = pd.DataFrame(index=levels, columns=tf_names, dtype=np.float64)
    rows = []
    for j, tf in enumerate(tf_names):
        vals = act[:, j]
        for grp in levels:
            in_g = vals[grp_arr == grp]
            out_g = vals[grp_arr != grp]
            m_in = float(np.mean(in_g))
            m_out = float(np.mean(out_g)) if len(out_g) else np.nan
            mean_mat.loc[grp, tf] = m_in
            if len(in_g) >= 2 and len(out_g) >= 2:
                _, pval = mannwhitneyu(in_g, out_g, alternative="two-sided")
            else:
                pval = np.nan
            rows.append(
                {
                    "group": grp,
                    "tf": tf,
                    "n_targets": int(len(tf_groups[j][1])),
                    "mean_activity": round(m_in, 4),
                    "delta_vs_rest": round(m_in - m_out, 4) if np.isfinite(m_out) else None,
                    "pvalue": float(pval) if np.isfinite(pval) else None,
                }
            )

    res_df = pd.DataFrame(rows)
    pvals = np.array([r if r is not None else np.nan for r in res_df["pvalue"]], dtype=np.float64)
    res_df["padj"] = bh_fdr(pvals)
    res_df = res_df.sort_values(["group", "pvalue"], na_position="last").reset_index(drop=True)

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    tbl_path = out_dir / "regulon_activity_by_group.tsv"
    res_df.to_csv(tbl_path, sep="\t", index=False, encoding="utf-8")

    # Heatmap of top variable TFs across groups
    tf_var = mean_mat.var(axis=0).sort_values(ascending=False)
    plot_tfs = tf_var.head(min(top_n, len(tf_names))).index.tolist()
    fig, ax = plt.subplots(figsize=(max(6, 0.55 * len(plot_tfs)), max(4, 0.45 * len(levels))))
    sns.heatmap(mean_mat[plot_tfs], cmap="RdBu_r", center=0, ax=ax, linewidths=0.3)
    ax.set_title(f"Top TF Regulon Activity ({method.upper()}) by {group_by}")
    fig.tight_layout()
    fig_path = save_fig(fig, out_dir / "regulon_heatmap.png")

    saved = save_adata(adata, output_path) if output_path else None
    result = {
        "input": input_path,
        "output": saved,
        "group_by": group_by,
        "method": method,
        "expression_source": expr_src,
        "n_tfs_scored": len(tf_names),
        "top_regulons": res_df.sort_values("delta_vs_rest", ascending=False).head(15).to_dict(orient="records"),
        "figures": [fig_path],
        "tables": [str(tbl_path)],
    }
    emit(result, tool="sc_regulon", input_path=input_path)


if __name__ == "__main__":
    main()
