#!/usr/bin/env python3
"""st_annotate: Spatial domain/cell-type annotation via marker panels or explicit cluster mapping."""

from __future__ import annotations

import json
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
    infer_value_semantics,
    info,
    load_spatial_adata,
    plot_spatial_scatter,
    redirect_to_stderr,
    save_adata,
    save_fig,
    sorted_levels,
)


def _load_panel(path: str) -> dict[str, list[str]]:
    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(f"Marker panel not found: {p}")
    if p.suffix.lower() == ".json":
        return {str(k): [str(g).strip() for g in v if str(g).strip()] for k, v in json.loads(p.read_text(encoding="utf-8")).items()}
    sep = "," if p.suffix.lower() == ".csv" else "\t"
    df = pd.read_csv(p, sep=sep)
    panel: dict[str, list[str]] = {}
    for _, r in df.iterrows():
        ct = str(r.iloc[0]).strip()
        gs = [g.strip() for g in str(r.iloc[1]).replace(";", ",").split(",") if g.strip()]
        panel.setdefault(ct, []).extend(gs)
    return panel


@click.command()
@click.option("--input", "input_path", required=True, help="Input clustered spatial .h5ad.")
@click.option("--output", "output_path", default=None, help="Output annotated .h5ad path.")
@click.option("--output_dir", required=True, help="Output directory for annotation table and spatial map.")
@click.option("--group_by", default="leiden", show_default=True, help="Cluster column to annotate.")
@click.option("--label_col", default="domain", show_default=True, help="Target obs column for domain/cell-type labels.")
@click.option("--marker_panel", default=None, help="Marker panel JSON/TSV/CSV for score-based annotation.")
@click.option("--min_score", type=float, default=0.1, show_default=True, help="Minimum mean panel score (else Unassigned).")
@click.option("--mapping", default=None, help="Explicit cluster->label JSON path or '0=Tumor,1=Stroma'.")
@handle_errors
def main(
    input_path: str,
    output_path: str | None,
    output_dir: str,
    group_by: str,
    label_col: str,
    marker_panel: str | None,
    min_score: float,
    mapping: str | None,
) -> None:
    """Annotate spatial domains/clusters via marker-panel scoring or explicit mapping."""
    import matplotlib.pyplot as plt
    import scanpy as sc
    import seaborn as sns

    if not marker_panel and not mapping:
        raise ValueError("Provide either --marker_panel or --mapping.")

    configure_matplotlib()
    adata, _ = load_spatial_adata(input_path)
    if group_by not in adata.obs.columns:
        raise ValueError(f"group_by '{group_by}' not in adata.obs.")

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    figures: list[str] = []
    tables: list[str] = []
    cluster_map: dict[str, str] = {}

    if mapping:
        mp = Path(mapping)
        if mp.is_file():
            cluster_map = {str(k): str(v) for k, v in json.loads(mp.read_text(encoding="utf-8")).items()}
        else:
            for item in mapping.split(","):
                if "=" in item:
                    k, v = item.split("=", 1)
                    cluster_map[k.strip()] = v.strip()
        if not cluster_map:
            raise ValueError("Invalid --mapping specification.")
        adata.obs[label_col] = adata.obs[group_by].astype(str).map(lambda c: cluster_map.get(c, "Unassigned")).astype("category")
        method = "mapping"
    else:
        work = adata.copy()
        if "lognorm" in adata.layers:
            work.X = adata.layers["lognorm"].copy()
        elif adata.raw is not None and adata.raw.n_vars == adata.n_vars:
            work.X = adata.raw.X.copy()
        elif infer_value_semantics(work.X) == "scaled_or_centered":
            raise ValueError("st_annotate panel scoring requires unscaled lognorm expression.")

        panel = _load_panel(marker_panel or "")
        var_upper = {str(g).upper(): str(g) for g in work.var_names}
        ctrl_sz = min(50, max(5, work.n_vars // 4))
        n_bins = min(25, max(5, work.n_vars // 5))
        scored = []
        with redirect_to_stderr():
            for ct, gs in panel.items():
                present = list(dict.fromkeys(var_upper[g.upper()] for g in gs if g.upper() in var_upper))
                if not present:
                    continue
                sc.tl.score_genes(work, gene_list=present, score_name=f"_p_{ct}", ctrl_size=ctrl_sz, n_bins=n_bins, use_raw=False)
                scored.append(ct)
        if not scored:
            raise ValueError("None of the marker_panel genes matched adata.var_names.")

        levels = sorted_levels(work.obs[group_by])
        mat = pd.DataFrame(index=levels, columns=scored, dtype=np.float64)
        for cl in levels:
            m = work.obs[group_by].astype(str).to_numpy() == cl
            for ct in scored:
                mat.loc[cl, ct] = float(np.nanmean(work.obs.loc[m, f"_p_{ct}"].to_numpy()))
        for cl in levels:
            best = str(mat.loc[cl].idxmax())
            cluster_map[cl] = best if float(mat.loc[cl, best]) >= min_score else "Unassigned"
        adata.obs[label_col] = adata.obs[group_by].astype(str).map(lambda c: cluster_map.get(c, "Unassigned")).astype("category")
        scores_p = out_dir / "st_panel_scores.tsv"
        mat.to_csv(scores_p, sep="\t", encoding="utf-8")
        tables.append(str(scores_p))

        fig, ax = plt.subplots(figsize=(max(6, 0.8 * len(scored)), max(4, 0.45 * len(levels))))
        sns.heatmap(mat, cmap="RdBu_r", center=0, annot=True, fmt=".2f", ax=ax)
        ax.set_title("Spatial Cluster Marker-Panel Scores")
        fig.tight_layout()
        figures.append(save_fig(fig, out_dir / "st_annotation_scores.png"))
        method = "panel"

    ann_p = out_dir / "st_annotations.tsv"
    pd.DataFrame([{"cluster": k, label_col: v} for k, v in cluster_map.items()]).to_csv(ann_p, sep="\t", index=False, encoding="utf-8")
    tables.append(str(ann_p))

    if "spatial" in adata.obsm:
        figures.append(plot_spatial_scatter(adata, label_col, out_dir / "spatial_map_annotated.png", f"Spatial Map ({label_col})"))

    saved = save_adata(adata, output_path) if output_path else None
    result = {
        "input": input_path,
        "output": saved,
        "method": method,
        "group_by": group_by,
        "label_col": label_col,
        "cluster_mapping": cluster_map,
        "counts": adata.obs[label_col].astype(str).value_counts().to_dict(),
        "figures": figures,
        "tables": tables,
    }
    emit(result, tool="st_annotate", input_path=input_path)


if __name__ == "__main__":
    main()
