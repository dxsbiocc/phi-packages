#!/usr/bin/env python3
"""sc_communication: Heteromeric ligand-receptor permutation screening (CellPhoneDB-style).

Tests directed sender -> receiver signaling capacity on unscaled `lognorm` expression using
the CellPhoneDB heteromeric subunit-minimum rule + label permutation p-values + BH FDR.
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
    bh_fdr,
    configure_matplotlib,
    emit,
    get_expression_matrix,
    handle_errors,
    infer_value_semantics,
    info,
    load_adata,
    save_fig,
    sorted_levels,
)

STARTER_LR_PAIRS: list[tuple[str, str]] = [
    ("TGFB1", "TGFBR1+TGFBR2"), ("TGFB2", "TGFBR1+TGFBR2"), ("BMP4", "BMPR1A+BMPR2"),
    ("VEGFA", "FLT1"), ("VEGFA", "KDR"), ("PDGFB", "PDGFRB"), ("EGF", "EGFR"),
    ("AREG", "EGFR"), ("HGF", "MET"), ("IGF1", "IGF1R"), ("FGF2", "FGFR1"),
    ("GAS6", "AXL"), ("MIF", "CD74+CXCR4"), ("MIF", "CD74+CD44"), ("APP", "CD74"),
    ("TNF", "TNFRSF1A"), ("TNF", "TNFRSF1B"), ("IL1B", "IL1R1+IL1RAP"),
    ("IL6", "IL6R+IL6ST"), ("IL10", "IL10RA+IL10RB"), ("IFNG", "IFNGR1+IFNGR2"),
    ("IL2", "IL2RA+IL2RB+IL2RG"), ("IL15", "IL15RA+IL2RB+IL2RG"), ("IL4", "IL4R"),
    ("IL7", "IL7R+IL2RG"), ("IL33", "IL1RL1"), ("CSF1", "CSF1R"), ("FLT3LG", "FLT3"),
    ("CCL2", "CCR2"), ("CCL3", "CCR1"), ("CCL4", "CCR5"), ("CCL5", "CCR5"),
    ("CXCL8", "CXCR1"), ("CXCL8", "CXCR2"), ("CXCL9", "CXCR3"), ("CXCL10", "CXCR3"),
    ("CXCL12", "CXCR4"), ("CXCL13", "CXCR5"), ("CCL19", "CCR7"), ("CCL21", "CCR7"),
    ("CX3CL1", "CX3CR1"), ("XCL1", "XCR1"),
    ("FN1", "ITGAV+ITGB1"), ("FN1", "ITGA5+ITGB1"), ("COL1A1", "ITGA1+ITGB1"),
    ("SPP1", "CD44"), ("SPP1", "ITGAV+ITGB1"), ("ICAM1", "ITGAL+ITGB2"),
    ("VCAM1", "ITGA4+ITGB1"), ("THBS1", "CD47"), ("LGALS9", "HAVCR2"),
    ("CD274", "PDCD1"), ("PDCD1LG2", "PDCD1"), ("CD80", "CD28"), ("CD86", "CD28"),
    ("CD80", "CTLA4"), ("CD86", "CTLA4"), ("CD40LG", "CD40"), ("FASLG", "FAS"),
    ("HLA-E", "KLRC1+KLRD1"), ("NECTIN2", "TIGIT"), ("PVR", "TIGIT"),
    ("DLL1", "NOTCH1"), ("JAG1", "NOTCH1"), ("WNT5A", "FZD5"), ("ANXA1", "FPR1"),
]


def _load_lr_pairs(path: str | None) -> tuple[list[tuple[str, str]], str]:
    if not path:
        return list(STARTER_LR_PAIRS), "curated_starter_v1"
    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(f"L-R interactions file not found: {p}")
    sep = "," if p.suffix.lower() == ".csv" else "\t"
    df = pd.read_csv(p, sep=sep)
    cols = {c.strip().lower(): c for c in df.columns}
    if "ligand" in cols and "receptor" in cols:
        pairs = list(zip(df[cols["ligand"]].astype(str), df[cols["receptor"]].astype(str)))
    elif "source_genesymbol" in cols and "target_genesymbol" in cols:
        pairs = list(zip(df[cols["source_genesymbol"]].astype(str), df[cols["target_genesymbol"]].astype(str)))
    elif "source" in cols and "target" in cols:
        pairs = list(zip(df[cols["source"]].astype(str), df[cols["target"]].astype(str)))
    else:
        raise ValueError("L-R table requires (ligand, receptor), (source_genesymbol, target_genesymbol), or (source, target) columns.")
    return pairs, p.name


@click.command()
@click.option("--input", "input_path", required=True, help="Input annotated/clustered .h5ad path.")
@click.option("--output_dir", required=True, help="Output directory for L-R interactions table and plots.")
@click.option("--group_by", default="cell_type", show_default=True, help="Cell type or cluster column in adata.obs.")
@click.option("--interactions", "interactions_path", default=None, help="Optional L-R pairs TSV/CSV (ligand, receptor).")
@click.option("--min_pct", type=float, default=0.1, show_default=True, help="Minimum fraction of cells expressing ligand/receptor.")
@click.option("--n_perms", type=int, default=200, show_default=True, help="Number of label permutations for empirical p-value.")
@click.option("--max_fdr", type=float, default=0.05, show_default=True, help="BH FDR cutoff for significant interactions.")
@click.option("--seed", type=int, default=42, show_default=True, help="Random seed for permutations.")
@handle_errors
def main(
    input_path: str,
    output_dir: str,
    group_by: str,
    interactions_path: str | None,
    min_pct: float,
    n_perms: int,
    max_fdr: float,
    seed: int,
) -> None:
    """Screen directed heteromeric ligand-receptor interactions across cell types."""
    import matplotlib.pyplot as plt
    import seaborn as sns

    configure_matplotlib()
    info(f"Loading {input_path}")
    adata = load_adata(input_path)
    if group_by not in adata.obs.columns:
        raise ValueError(f"group_by '{group_by}' not in adata.obs.")

    groups = adata.obs[group_by].astype(str).to_numpy()
    levels = sorted_levels(groups)
    if len(levels) < 2:
        raise ValueError(f"Need >=2 cell groups in '{group_by}' for communication analysis.")

    raw_pairs, res_name = _load_lr_pairs(interactions_path)
    var_upper = {str(g).upper(): str(g) for g in adata.var_names}
    resolved = []
    for lig_raw, rec_raw in raw_pairs:
        l_subs = [s.strip() for s in str(lig_raw).replace("_", "+").split("+") if s.strip()]
        r_subs = [s.strip() for s in str(rec_raw).replace("_", "+").split("+") if s.strip()]
        if not l_subs or not r_subs:
            continue
        if all(s.upper() in var_upper for s in l_subs) and all(s.upper() in var_upper for s in r_subs):
            lm = [var_upper[s.upper()] for s in l_subs]
            rm = [var_upper[s.upper()] for s in r_subs]
            resolved.append(("+".join(lm), "+".join(rm), lm, rm))

    if not resolved:
        raise ValueError("0 ligand-receptor pairs matched adata.var_names; check gene symbols or provide --interactions.")

    uniq_genes = sorted({g for _, _, ls, rs in resolved for g in (ls + rs)})
    g_to_col = {g: i for i, g in enumerate(uniq_genes)}
    mat, expr_src = get_expression_matrix(adata)
    if expr_src == "X" and infer_value_semantics(mat) == "scaled_or_centered":
        raise ValueError("sc_communication requires unscaled log-normalized expression (layers['lognorm'] or raw.X), not scaled X.")
    var_index_map = {str(v): i for i, v in enumerate(adata.var_names)}
    col_indices = [var_index_map[g] for g in uniq_genes]
    sub = mat[:, col_indices]
    X_lr = sub.toarray().astype(np.float64) if hasattr(sub, "toarray") else np.asarray(sub, dtype=np.float64)
    X_pos = (X_lr > 0).astype(np.float64)

    n_grp = len(levels)
    grp_to_id = {g: i for i, g in enumerate(levels)}
    g_ids = np.array([grp_to_id[g] for g in groups], dtype=np.int32)

    def _group_means(ids: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        means = np.zeros((n_grp, len(uniq_genes)), dtype=np.float64)
        pcts = np.zeros((n_grp, len(uniq_genes)), dtype=np.float64)
        for k in range(n_grp):
            mask = ids == k
            if np.any(mask):
                means[k] = X_lr[mask].mean(axis=0)
                pcts[k] = X_pos[mask].mean(axis=0)
        return means, pcts

    obs_means, obs_pcts = _group_means(g_ids)
    # Build observed candidate pairs
    cands = []
    for l_lbl, r_lbl, l_subs, r_subs in resolved:
        l_cols = [g_to_col[g] for g in l_subs]
        r_cols = [g_to_col[g] for g in r_subs]
        l_expr = obs_means[:, l_cols].min(axis=1)
        r_expr = obs_means[:, r_cols].min(axis=1)
        l_pct = obs_pcts[:, l_cols].min(axis=1)
        r_pct = obs_pcts[:, r_cols].min(axis=1)
        for si in range(n_grp):
            if l_pct[si] < min_pct or l_expr[si] <= 0:
                continue
            for ri in range(n_grp):
                if r_pct[ri] < min_pct or r_expr[ri] <= 0:
                    continue
                score = 0.5 * (l_expr[si] + r_expr[ri])
                cands.append((si, ri, l_lbl, r_lbl, l_cols, r_cols, score, float(l_expr[si]), float(r_expr[ri]), float(l_pct[si]), float(r_pct[ri])))

    # Permutation test
    rng = np.random.default_rng(seed)
    exceed = np.zeros(len(cands), dtype=np.int32)
    if cands and n_perms > 0:
        for _ in range(n_perms):
            perm_ids = rng.permutation(g_ids)
            p_means, _ = _group_means(perm_ids)
            for idx_c, (si, ri, _, _, l_cols, r_cols, score, *_rest) in enumerate(cands):
                pl = p_means[si, l_cols].min()
                pr = p_means[ri, r_cols].min()
                if 0.5 * (pl + pr) >= score:
                    exceed[idx_c] += 1

    rows = []
    for idx_c, (si, ri, l_lbl, r_lbl, _, _, score, le, re, lp, rp) in enumerate(cands):
        pval = float((exceed[idx_c] + 1) / (n_perms + 1)) if n_perms > 0 else np.nan
        rows.append(
            {
                "sender": levels[si],
                "receiver": levels[ri],
                "ligand": l_lbl,
                "receptor": r_lbl,
                "pair": f"{l_lbl} -> {r_lbl}",
                "mean_score": round(float(score), 4),
                "ligand_mean": round(le, 4),
                "receptor_mean": round(re, 4),
                "ligand_pct": round(lp, 4),
                "receptor_pct": round(rp, 4),
                "pvalue": pval,
            }
        )

    res_df = pd.DataFrame(rows)
    if not res_df.empty:
        res_df["padj"] = bh_fdr(res_df["pvalue"].to_numpy())
        res_df = res_df.sort_values(["padj", "mean_score"], ascending=[True, False]).reset_index(drop=True)
        sig_df = res_df[res_df["padj"] <= max_fdr].copy()
    else:
        sig_df = res_df

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    tbl_path = out_dir / "lr_interactions.tsv"
    res_df.to_csv(tbl_path, sep="\t", index=False, encoding="utf-8")

    figures: list[str] = []
    # Sender x receiver count hub heatmap
    hub = pd.DataFrame(0, index=levels, columns=levels, dtype=int)
    use_df = sig_df if not sig_df.empty else res_df.head(50)
    for _, r in use_df.iterrows():
        hub.loc[r["sender"], r["receiver"]] += 1
    fig, ax = plt.subplots(figsize=(max(5.5, 0.7 * n_grp), max(4.5, 0.6 * n_grp)))
    sns.heatmap(hub, annot=True, fmt="d", cmap="YlOrRd", ax=ax, linewidths=0.4)
    ax.set_xlabel("Receiver")
    ax.set_ylabel("Sender")
    ax.set_title(f"L-R Interaction Counts ({'FDR<=' + str(max_fdr) if not sig_df.empty else 'top tested'})")
    fig.tight_layout()
    figures.append(save_fig(fig, out_dir / "lr_hub_heatmap.png"))

    result = {
        "input": input_path,
        "group_by": group_by,
        "resource": res_name,
        "expression_source": expr_src,
        "n_pairs_matched": len(resolved),
        "n_interactions_tested": int(len(res_df)),
        "n_significant": int(len(sig_df)),
        "top_interactions": use_df.head(15).to_dict(orient="records"),
        "figures": figures,
        "tables": [str(tbl_path)],
    }
    emit(result, tool="sc_communication", input_path=input_path)


if __name__ == "__main__":
    main()
