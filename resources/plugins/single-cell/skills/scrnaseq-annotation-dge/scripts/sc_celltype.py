#!/usr/bin/env python3
"""sc_celltype: Cell type annotation via marker panels, reference ingest, or explicit mapping.

Follows NBIS workshop-scRNAseq Lab 06 (scanpy_06_celltyping):
  1. `panel` mode: scores canonical cell-type marker panels on unscaled `lognorm`
     expression (`sc.tl.score_genes`) with built-in PBMC/immune markers or a custom
     JSON/TSV panel, assigns each cluster to its highest-scoring type above `min_score`
     (otherwise `Unassigned`).
  2. `ingest` mode: projects cells onto a labeled reference `.h5ad` using `sc.tl.ingest`
     on shared genes and transfers `ref_label_col`.
  3. `mapping` mode: applies an explicit cluster -> cell_type mapping (JSON file or
     `0=CD4_T,1=Monocyte` string) after biological review of markers.
  4. Exports annotated UMAP, marker dotplot, `cluster_annotations.tsv`, and scores table.
"""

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
    load_adata,
    redirect_to_stderr,
    save_adata,
    save_fig,
    sorted_levels,
)

# Built-in curated canonical PBMC / immune marker panel (human symbols; matched case-insensitively)
DEFAULT_PBMC_MARKERS: dict[str, list[str]] = {
    "CD4_T": ["CD3D", "CD3E", "IL7R", "CCR7", "LTB", "CD4"],
    "CD8_T": ["CD3D", "CD3E", "CD8A", "CD8B", "GZMK", "CCL5"],
    "NK": ["GNLY", "NKG7", "KLRD1", "KLRB1", "PRF1", "GZMB"],
    "B_cell": ["MS4A1", "CD79A", "CD79B", "CD19", "HLA-DRA", "BANK1"],
    "Plasma": ["MZB1", "SDC1", "JCHAIN", "XBP1", "IGHG1"],
    "CD14_Monocyte": ["CD14", "LYZ", "S100A8", "S100A9", "VCAN", "FCN1"],
    "FCGR3A_Monocyte": ["FCGR3A", "MS4A7", "LST1", "AIF1", "IFITM3"],
    "Dendritic": ["FCER1A", "CST3", "CLEC10A", "CD1C", "HLA-DQA1"],
    "pDC": ["LILRA4", "IL3RA", "CLEC4C", "IRF7", "TCF4"],
    "Platelet": ["PPBP", "PF4", "GP9", "ITGA2B"],
    "Erythroid": ["HBA1", "HBA2", "HBB", "GYPA"],
}


def _load_marker_panel(panel_path: str | None) -> dict[str, list[str]]:
    if not panel_path:
        return dict(DEFAULT_PBMC_MARKERS)
    p = Path(panel_path)
    if not p.is_file():
        raise FileNotFoundError(f"Marker panel file not found: {p}")
    if p.suffix.lower() == ".json":
        data = json.loads(p.read_text(encoding="utf-8"))
        if not isinstance(data, dict):
            raise ValueError("Marker panel JSON must be a dict of {cell_type: [gene, ...]}.")
        return {str(k): [str(g).strip() for g in v if str(g).strip()] for k, v in data.items()}
    sep = "," if p.suffix.lower() == ".csv" else "\t"
    df = pd.read_csv(p, sep=sep)
    cols = {c.lower(): c for c in df.columns}
    ct_col = cols.get("cell_type") or cols.get("celltype") or cols.get("type") or df.columns[0]
    g_col = cols.get("gene") or cols.get("marker") or cols.get("genes") or df.columns[1]
    panel: dict[str, list[str]] = {}
    for _, row in df.iterrows():
        ct = str(row[ct_col]).strip()
        genes = [g.strip() for g in str(row[g_col]).replace(";", ",").split(",") if g.strip()]
        panel.setdefault(ct, []).extend(genes)
    return panel


def _parse_mapping(mapping_arg: str) -> dict[str, str]:
    p = Path(mapping_arg)
    if p.is_file():
        data = json.loads(p.read_text(encoding="utf-8"))
        return {str(k): str(v) for k, v in data.items()}
    out: dict[str, str] = {}
    for item in mapping_arg.split(","):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k.strip()] = v.strip()
    if not out:
        raise ValueError("Invalid --mapping: provide a JSON file or '0=T_cell,1=B_cell' pairs.")
    return out


@click.command()
@click.option("--input", "input_path", required=True, help="Input clustered .h5ad path.")
@click.option("--output", "output_path", default=None, help="Output annotated .h5ad path.")
@click.option("--output_dir", required=True, help="Output directory for annotation tables and figures.")
@click.option("--group_by", default="leiden", show_default=True, help="Cluster column in adata.obs to annotate.")
@click.option("--label_col", default="cell_type", show_default=True, help="Target obs column name for cell types.")
@click.option(
    "--method",
    type=click.Choice(["panel", "ingest", "mapping"]),
    default="panel",
    show_default=True,
    help="Annotation strategy.",
)
@click.option("--marker_panel", default=None, help="Optional custom marker panel JSON/TSV/CSV (for panel mode).")
@click.option("--min_score", type=float, default=0.1, show_default=True, help="Minimum panel score to assign a cell type (else Unassigned).")
@click.option("--reference", "reference_path", default=None, help="Reference .h5ad path with PCA/neighbors/UMAP (for ingest mode).")
@click.option("--ref_label_col", default="cell_type", show_default=True, help="Label column in reference adata.obs (for ingest mode).")
@click.option("--mapping", "mapping_arg", default=None, help="Explicit cluster->cell_type JSON path or '0=T_cell,1=B_cell' (for mapping mode).")
@handle_errors
def main(
    input_path: str,
    output_path: str | None,
    output_dir: str,
    group_by: str,
    label_col: str,
    method: str,
    marker_panel: str | None,
    min_score: float,
    reference_path: str | None,
    ref_label_col: str,
    mapping_arg: str | None,
) -> None:
    """Annotate single-cell clusters using marker panels, reference ingest, or explicit mapping."""
    import matplotlib.pyplot as plt
    import scanpy as sc
    import seaborn as sns

    configure_matplotlib()
    info(f"Loading {input_path}")
    adata = load_adata(input_path)

    if group_by not in adata.obs.columns:
        raise ValueError(f"group_by '{group_by}' not in adata.obs. Available: {', '.join(adata.obs.columns)}")

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    figures: list[str] = []
    tables: list[str] = []
    cluster_map: dict[str, str] = {}
    matched_markers: dict[str, list[str]] = {}

    # Work on unscaled lognorm for scoring
    work = adata.copy()
    if "lognorm" in adata.layers:
        work.X = adata.layers["lognorm"].copy()
    elif adata.raw is not None and adata.raw.n_vars == adata.n_vars:
        work.X = adata.raw.X.copy()
    elif infer_value_semantics(work.X) == "scaled_or_centered":
        raise ValueError("sc_celltype requires unscaled log-normalized expression (layers['lognorm'] or raw.X), not scaled X.")

    if method == "mapping":
        if not mapping_arg:
            raise ValueError("--mapping is required when --method mapping.")
        cluster_map = _parse_mapping(mapping_arg)
        missing_cls = [c for c in sorted_levels(adata.obs[group_by]) if c not in cluster_map]
        if missing_cls:
            info(f"Warning: unmapped clusters assigned to 'Unassigned': {', '.join(missing_cls)}")
        adata.obs[label_col] = (
            adata.obs[group_by].astype(str).map(lambda c: cluster_map.get(c, "Unassigned")).astype("category")
        )

    elif method == "ingest":
        if not reference_path:
            raise ValueError("--reference is required when --method ingest.")
        info(f"Loading reference {reference_path}")
        ref = load_adata(reference_path)
        if ref_label_col not in ref.obs.columns:
            raise ValueError(f"ref_label_col '{ref_label_col}' not found in reference adata.obs.")
        shared = adata.var_names.intersection(ref.var_names)
        if len(shared) < 20:
            raise ValueError(f"Only {len(shared)} shared genes between query and reference (<20).")
        q_sub = work[:, shared].copy()
        r_sub = ref[:, shared].copy()
        if "lognorm" in ref.layers:
            r_sub.X = ref.layers["lognorm"][:, ref.var_names.get_indexer(shared)].copy()
        elif ref.raw is not None and ref.raw.n_vars == ref.n_vars:
            r_sub.X = ref.raw.X[:, ref.var_names.get_indexer(shared)].copy()
        # Always recompute PCA/neighbors/UMAP on the exact shared-gene subset so PC loadings match q_sub
        with redirect_to_stderr():
            n_pcs_ref = max(2, min(30, r_sub.n_obs - 2, r_sub.n_vars - 2))
            sc.tl.pca(r_sub, n_comps=n_pcs_ref)
            sc.pp.neighbors(r_sub, n_neighbors=min(15, r_sub.n_obs - 1))
            sc.tl.umap(r_sub)
            sc.tl.ingest(q_sub, r_sub, obs=ref_label_col)
        adata.obs[label_col] = q_sub.obs[ref_label_col].astype(str).astype("category")
        for cl in sorted_levels(adata.obs[group_by]):
            sub_labels = adata.obs.loc[adata.obs[group_by].astype(str) == cl, label_col]
            cluster_map[cl] = str(sub_labels.value_counts().index[0]) if len(sub_labels) else "Unassigned"

    else:  # panel mode
        panel = _load_marker_panel(marker_panel)
        var_upper = {str(g).upper(): str(g) for g in work.var_names}
        score_cols: list[str] = []
        ctrl_sz = min(50, max(5, work.n_vars // 4))
        n_bins = min(25, max(5, work.n_vars // 5))
        with redirect_to_stderr():
            for ct, genes in panel.items():
                present = [var_upper[g.upper()] for g in genes if g.upper() in var_upper]
                present = list(dict.fromkeys(present))
                if not present:
                    continue
                matched_markers[ct] = present
                sc_col = f"_panel_score_{ct}"
                sc.tl.score_genes(work, gene_list=present, score_name=sc_col, ctrl_size=ctrl_sz, n_bins=n_bins, use_raw=False)
                score_cols.append(ct)

        if not score_cols:
            raise ValueError("None of the marker panel genes matched adata.var_names.")

        levels = sorted_levels(work.obs[group_by])
        score_mat = pd.DataFrame(index=levels, columns=score_cols, dtype=np.float64)
        for cl in levels:
            mask = work.obs[group_by].astype(str).to_numpy() == cl
            for ct in score_cols:
                score_mat.loc[cl, ct] = float(np.nanmean(work.obs.loc[mask, f"_panel_score_{ct}"].to_numpy()))

        for cl in levels:
            best_ct = str(score_mat.loc[cl].idxmax())
            best_val = float(score_mat.loc[cl, best_ct])
            cluster_map[cl] = best_ct if best_val >= min_score else "Unassigned"

        adata.obs[label_col] = (
            adata.obs[group_by].astype(str).map(lambda c: cluster_map.get(c, "Unassigned")).astype("category")
        )

        scores_path = out_dir / "annotation_panel_scores.tsv"
        score_mat.index.name = group_by
        score_mat.to_csv(scores_path, sep="\t", encoding="utf-8")
        tables.append(str(scores_path))

        # Score heatmap
        fig, ax = plt.subplots(figsize=(max(6, 0.8 * len(score_cols)), max(4, 0.45 * len(levels))))
        sns.heatmap(score_mat, cmap="RdBu_r", center=0, annot=True, fmt=".2f", ax=ax, linewidths=0.4)
        ax.set_title("Cluster Mean Marker-Panel Scores")
        fig.tight_layout()
        figures.append(save_fig(fig, out_dir / "annotation_score_heatmap.png"))

    # Export cluster_annotations.tsv
    ann_rows = []
    for cl in sorted_levels(adata.obs[group_by]):
        mask = adata.obs[group_by].astype(str) == cl
        ann_rows.append(
            {
                "cluster": cl,
                "cell_type": cluster_map.get(cl, "Unassigned"),
                "n_cells": int(mask.sum()),
                "pct_cells": round(100.0 * int(mask.sum()) / max(1, adata.n_obs), 3),
            }
        )
    ann_path = out_dir / "cluster_annotations.tsv"
    pd.DataFrame(ann_rows).to_csv(ann_path, sep="\t", index=False, encoding="utf-8")
    tables.append(str(ann_path))

    # Plot annotated UMAP
    if "X_umap" in adata.obsm:
        with redirect_to_stderr():
            sc.pl.umap(adata, color=[group_by, label_col], ncols=2, show=False)
            figures.append(save_fig(plt.gcf(), out_dir / "umap_annotated.png"))

    # Dotplot of matched markers across annotated cell types
    if matched_markers:
        work.obs[label_col] = adata.obs[label_col].copy()
        plot_markers = {ct: gs[:4] for ct, gs in matched_markers.items() if gs}
        with redirect_to_stderr():
            try:
                sc.pl.dotplot(work, var_names=plot_markers, groupby=label_col, use_raw=False, show=False)
                figures.append(save_fig(plt.gcf(), out_dir / "annotation_marker_dotplot.png"))
            except Exception as exc:  # noqa: BLE001
                info(f"Skipping marker dotplot: {exc}")

    saved = save_adata(adata, output_path) if output_path else None
    ct_counts = {str(k): int(v) for k, v in adata.obs[label_col].value_counts().items()}

    result = {
        "input": input_path,
        "output": saved,
        "method": method,
        "group_by": group_by,
        "label_col": label_col,
        "cluster_mapping": cluster_map,
        "cell_type_counts": ct_counts,
        "n_unassigned": int(ct_counts.get("Unassigned", 0)),
        "figures": figures,
        "tables": tables,
    }
    emit(result, tool="sc_celltype", input_path=input_path)


if __name__ == "__main__":
    main()
