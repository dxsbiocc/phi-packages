#!/usr/bin/env python3
"""st_communication: Spatial ligand-receptor screening (global or niche-stratified) on unscaled lognorm."""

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
    load_spatial_adata,
    save_fig,
    sorted_levels,
)

STARTER_LR: list[tuple[str, str]] = [
    ("TGFB1", "TGFBR1+TGFBR2"), ("VEGFA", "KDR"), ("VEGFA", "FLT1"), ("EGF", "EGFR"),
    ("HGF", "MET"), ("FGF2", "FGFR1"), ("MIF", "CD74+CXCR4"), ("TNF", "TNFRSF1A"),
    ("IL1B", "IL1R1+IL1RAP"), ("IL6", "IL6R+IL6ST"), ("IFNG", "IFNGR1+IFNGR2"),
    ("CCL2", "CCR2"), ("CCL5", "CCR5"), ("CXCL9", "CXCR3"), ("CXCL10", "CXCR3"),
    ("CXCL12", "CXCR4"), ("FN1", "ITGAV+ITGB1"), ("SPP1", "CD44"), ("COL1A1", "ITGA1+ITGB1"),
    ("CD274", "PDCD1"), ("CD80", "CD28"), ("CD86", "CTLA4"), ("LGALS9", "HAVCR2"),
    ("DLL1", "NOTCH1"), ("JAG1", "NOTCH1"), ("WNT5A", "FZD5"),
]


def _run_lr_block(adata, group_by: str, pairs: list[tuple[str, str]], min_pct: float, n_perms: int, seed: int, stratum: str) -> list[dict]:
    groups = adata.obs[group_by].astype(str).to_numpy()
    levels = sorted_levels(groups)
    if len(levels) < 2:
        return []
    var_upper = {str(g).upper(): str(g) for g in adata.var_names}
    resolved = []
    for lr_l, lr_r in pairs:
        ls = [s.strip() for s in str(lr_l).replace("_", "+").split("+") if s.strip()]
        rs = [s.strip() for s in str(lr_r).replace("_", "+").split("+") if s.strip()]
        if ls and rs and all(s.upper() in var_upper for s in ls + rs):
            lm = [var_upper[s.upper()] for s in ls]
            rm = [var_upper[s.upper()] for s in rs]
            resolved.append(("+".join(lm), "+".join(rm), lm, rm))
    if not resolved:
        return []

    uniq = sorted({g for _, _, ls, rs in resolved for g in ls + rs})
    g2c = {g: i for i, g in enumerate(uniq)}
    mat, expr_src = get_expression_matrix(adata)
    if expr_src == "X" and infer_value_semantics(mat) == "scaled_or_centered":
        raise ValueError("st_communication requires unscaled lognorm expression, not scaled X.")
    vmap = {str(v): i for i, v in enumerate(adata.var_names)}
    sub = mat[:, [vmap[g] for g in uniq]]
    X = sub.toarray().astype(np.float64) if hasattr(sub, "toarray") else np.asarray(sub, dtype=np.float64)
    X_pos = (X > 0).astype(np.float64)

    g2i = {g: i for i, g in enumerate(levels)}
    g_ids = np.array([g2i[g] for g in groups], dtype=np.int32)
    n_g = len(levels)

    def _means(ids: np.ndarray):
        m = np.zeros((n_g, len(uniq)), dtype=np.float64)
        p = np.zeros((n_g, len(uniq)), dtype=np.float64)
        for k in range(n_g):
            mask = ids == k
            if np.any(mask):
                m[k] = X[mask].mean(axis=0)
                p[k] = X_pos[mask].mean(axis=0)
        return m, p

    obs_m, obs_p = _means(g_ids)
    cands = []
    for ll, rl, ls, rs in resolved:
        lc = [g2c[g] for g in ls]
        rc = [g2c[g] for g in rs]
        le, re = obs_m[:, lc].min(axis=1), obs_m[:, rc].min(axis=1)
        lp, rp = obs_p[:, lc].min(axis=1), obs_p[:, rc].min(axis=1)
        for si in range(n_g):
            if lp[si] < min_pct or le[si] <= 0:
                continue
            for ri in range(n_g):
                if rp[ri] < min_pct or re[ri] <= 0:
                    continue
                cands.append((si, ri, ll, rl, lc, rc, 0.5 * (le[si] + re[ri])))

    rng = np.random.default_rng(seed)
    exc = np.zeros(len(cands), dtype=np.int32)
    for _ in range(n_perms):
        pm, _ = _means(rng.permutation(g_ids))
        for ic, (si, ri, _, _, lc, rc, sc_val) in enumerate(cands):
            if 0.5 * (pm[si, lc].min() + pm[ri, rc].min()) >= sc_val:
                exc[ic] += 1

    return [
        {
            "stratum": stratum,
            "sender": levels[si],
            "receiver": levels[ri],
            "ligand": ll,
            "receptor": rl,
            "mean_score": round(float(sc_val), 4),
            "pvalue": float((exc[ic] + 1) / (n_perms + 1)) if n_perms > 0 else np.nan,
        }
        for ic, (si, ri, ll, rl, _, _, sc_val) in enumerate(cands)
    ]


@click.command()
@click.option("--input", "input_path", required=True, help="Input annotated spatial .h5ad.")
@click.option("--output_dir", required=True, help="Output directory for spatial L-R interactions and hub heatmap.")
@click.option("--group_by", default="leiden", show_default=True, help="Cell-type/domain column for sender-receiver pairs.")
@click.option("--stratify_by", default=None, help="Optional spatial niche column to run niche-stratified L-R screening.")
@click.option("--interactions", default=None, help="Optional L-R table TSV/CSV (ligand/receptor or OmniPath source_genesymbol/target_genesymbol).")
@click.option("--min_pct", type=float, default=0.1, show_default=True, help="Minimum expressing fraction per subunit.")
@click.option("--n_perms", type=int, default=200, show_default=True, help="Permutations per stratum.")
@click.option("--max_fdr", type=float, default=0.05, show_default=True, help="BH FDR cutoff.")
@click.option("--seed", type=int, default=42, show_default=True, help="Random seed.")
@handle_errors
def main(
    input_path: str,
    output_dir: str,
    group_by: str,
    stratify_by: str | None,
    interactions: str | None,
    min_pct: float,
    n_perms: int,
    max_fdr: float,
    seed: int,
) -> None:
    """Screen spatial ligand-receptor interactions globally or stratified by spatial niche."""
    import matplotlib.pyplot as plt
    import seaborn as sns

    configure_matplotlib()
    adata, _ = load_spatial_adata(input_path)
    if group_by not in adata.obs.columns:
        raise ValueError(f"group_by '{group_by}' not in adata.obs.")
    if stratify_by and stratify_by not in adata.obs.columns:
        raise ValueError(f"stratify_by '{stratify_by}' not in adata.obs.")

    if interactions:
        p = Path(interactions)
        if not p.is_file():
            raise FileNotFoundError(f"L-R table not found: {p}")
        df_lr = pd.read_csv(p, sep="," if p.suffix.lower() == ".csv" else "\t")
        cols = {c.strip().lower(): c for c in df_lr.columns}
        if "ligand" in cols and "receptor" in cols:
            pairs = list(zip(df_lr[cols["ligand"]].astype(str), df_lr[cols["receptor"]].astype(str)))
        elif "source_genesymbol" in cols and "target_genesymbol" in cols:
            pairs = list(zip(df_lr[cols["source_genesymbol"]].astype(str), df_lr[cols["target_genesymbol"]].astype(str)))
        elif "source" in cols and "target" in cols:
            pairs = list(zip(df_lr[cols["source"]].astype(str), df_lr[cols["target"]].astype(str)))
        else:
            raise ValueError("L-R table requires (ligand, receptor), (source_genesymbol, target_genesymbol), or (source, target).")
    else:
        pairs = list(STARTER_LR)

    all_rows: list[dict] = []
    if stratify_by:
        for st_val in sorted_levels(adata.obs[stratify_by]):
            sub = adata[adata.obs[stratify_by].astype(str) == st_val, :].copy()
            all_rows.extend(_run_lr_block(sub, group_by, pairs, min_pct, n_perms, seed, stratum=st_val))
    else:
        all_rows.extend(_run_lr_block(adata, group_by, pairs, min_pct, n_perms, seed, stratum="global"))

    res_df = pd.DataFrame(
        all_rows,
        columns=["stratum", "sender", "receiver", "ligand", "receptor", "mean_score", "pvalue"],
    )
    if not res_df.empty:
        res_df["padj"] = bh_fdr(res_df["pvalue"].to_numpy())
        res_df = res_df.sort_values(["padj", "mean_score"], ascending=[True, False]).reset_index(drop=True)
        sig_df = res_df[res_df["padj"] <= max_fdr].copy()
    else:
        res_df["padj"] = pd.Series(dtype=np.float64)
        sig_df = res_df

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    tbl_p = out_dir / "st_lr_interactions.tsv"
    res_df.to_csv(tbl_p, sep="\t", index=False, encoding="utf-8")

    figures: list[str] = []
    levels = sorted_levels(adata.obs[group_by])
    hub = pd.DataFrame(0, index=levels, columns=levels, dtype=int)
    use_df = sig_df if not sig_df.empty else res_df.head(50)
    for _, r in use_df.iterrows():
        if r["sender"] in hub.index and r["receiver"] in hub.columns:
            hub.loc[r["sender"], r["receiver"]] += 1
    fig, ax = plt.subplots(figsize=(max(5.5, 0.7 * len(levels)), max(4.5, 0.6 * len(levels))))
    sns.heatmap(hub, annot=True, fmt="d", cmap="YlOrRd", ax=ax)
    ax.set_xlabel("Receiver")
    ax.set_ylabel("Sender")
    ax.set_title("Spatial L-R Interaction Counts")
    fig.tight_layout()
    figures.append(save_fig(fig, out_dir / "st_lr_hub_heatmap.png"))

    result = {
        "input": input_path,
        "group_by": group_by,
        "stratify_by": stratify_by,
        "n_interactions_tested": int(len(res_df)),
        "n_significant": int(len(sig_df)),
        "top_interactions": use_df.head(15).to_dict(orient="records"),
        "figures": figures,
        "tables": [str(tbl_p)],
    }
    emit(result, tool="st_communication", input_path=input_path)


if __name__ == "__main__":
    main()
