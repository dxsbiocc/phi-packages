#!/usr/bin/env python3
"""scatac_annotate: Gene activity matrix (SnapATAC2) + scRNA label transfer or marker-panel annotation."""

from __future__ import annotations

import json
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
from _common import (
    configure_matplotlib,
    emit,
    handle_errors,
    info,
    load_in_memory_adata,
    obs_to_pandas,
    open_snap,
    redirect_to_stderr,
    save_fig,
    sorted_levels,
)


@click.command()
@click.option("--input", "input_path", required=True, help="Input clustered SnapATAC2 .h5ad.")
@click.option("--output", "output_path", required=True, help="Output annotated .h5ad path.")
@click.option("--gene_activity_out", default=None, help="Optional .h5ad path to save the computed gene activity matrix.")
@click.option("--output_dir", required=True, help="Output directory for annotation tables and plots.")
@click.option("--gtf", default=None, help="GTF/GFF3 gene annotation for make_gene_matrix (uses genome preset if omitted).")
@click.option("--genome", default="hg38", show_default=True, help="Genome preset if --gtf is omitted.")
@click.option("--group_by", default="leiden", show_default=True, help="Cluster column to annotate.")
@click.option("--label_col", default="cell_type", show_default=True, help="Target obs column for assigned cell types.")
@click.option("--rna_reference", default=None, help="Optional labeled scRNA-seq .h5ad for sc.tl.ingest label transfer.")
@click.option("--ref_label_col", default="cell_type", show_default=True, help="Label column in scRNA reference obs.")
@click.option("--mapping", default=None, help="Optional explicit cluster->cell_type JSON path or '0=CD4_T,1=B_cell'.")
@handle_errors
def main(
    input_path: str,
    output_path: str,
    gene_activity_out: str | None,
    output_dir: str,
    gtf: str | None,
    genome: str,
    group_by: str,
    label_col: str,
    rna_reference: str | None,
    ref_label_col: str,
    mapping: str | None,
) -> None:
    """Compute gene activity scores and annotate scATAC clusters via scRNA transfer or explicit mapping."""
    import scanpy as sc
    import snapatac2 as snap

    configure_matplotlib()
    in_p = Path(input_path)
    out_p = Path(output_path)
    out_p.parent.mkdir(parents=True, exist_ok=True)
    if in_p.resolve() != out_p.resolve():
        shutil.copy2(in_p, out_p)

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    tables: list[str] = []
    figures: list[str] = []
    cluster_map: dict[str, str] = {}
    ga_saved = None

    with open_snap(out_p, backed="r+") as adata:
        obs_df = obs_to_pandas(adata)
        if group_by not in obs_df.columns:
            raise ValueError(f"group_by '{group_by}' not in adata.obs.")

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
            missing_cls = [c for c in sorted_levels(obs_df[group_by]) if c not in cluster_map]
            if missing_cls:
                info(f"Warning: unmapped clusters assigned to 'Unassigned': {', '.join(missing_cls)}")
            labels = obs_df[group_by].astype(str).map(lambda c: cluster_map.get(c, "Unassigned"))
            adata.obs[label_col] = list(labels)
            method_used = "mapping"
        else:
            gene_anno = gtf if (gtf and Path(gtf).is_file()) else getattr(snap.genome, genome, None)
            if gene_anno is None:
                raise ValueError("Gene annotation required: provide --gtf or a valid --genome preset.")
            info("Computing gene activity matrix via SnapATAC2")
            with redirect_to_stderr():
                ga = snap.pp.make_gene_matrix(adata, gene_anno)
                sc.pp.normalize_total(ga, target_sum=1e4)
                sc.pp.log1p(ga)
                if gene_activity_out:
                    gp = Path(gene_activity_out)
                    gp.parent.mkdir(parents=True, exist_ok=True)
                    ga.write_h5ad(str(gp))
                    ga_saved = str(gp)

                if rna_reference:
                    info(f"Transferring labels from scRNA reference {rna_reference}")
                    ref = load_in_memory_adata(rna_reference)
                    if ref_label_col not in list(obs_to_pandas(ref).columns):
                        raise ValueError(f"ref_label_col '{ref_label_col}' not in scRNA reference obs.")
                    shared = ga.var_names.intersection(ref.var_names)
                    if len(shared) < 20:
                        raise ValueError(f"Only {len(shared)} shared genes between gene activity and scRNA reference (<20).")
                    q_sub = ga[:, shared].copy()
                    r_sub = ref[:, shared].copy()
                    if "lognorm" in ref.layers:
                        r_sub.X = ref.layers["lognorm"][:, ref.var_names.get_indexer(shared)].copy()
                    n_pcs = max(2, min(30, r_sub.n_obs - 2, r_sub.n_vars - 2))
                    sc.tl.pca(r_sub, n_comps=n_pcs)
                    sc.pp.neighbors(r_sub, n_neighbors=min(15, r_sub.n_obs - 1))
                    sc.tl.umap(r_sub)
                    sc.tl.ingest(q_sub, r_sub, obs=ref_label_col)
                    adata.obs[label_col] = list(q_sub.obs[ref_label_col].astype(str))
                    obs_after = obs_to_pandas(adata)
                    for cl in sorted_levels(obs_after[group_by]):
                        m = obs_after[group_by].astype(str) == cl
                        vc = obs_after.loc[m, label_col].astype(str).value_counts()
                        cluster_map[cl] = str(vc.index[0]) if len(vc) else "Unassigned"
                    method_used = "rna_ingest"
                else:
                    method_used = "gene_activity_only"
                    adata.obs[label_col] = list(obs_df[group_by].astype(str))
                    for cl in sorted_levels(obs_df[group_by]):
                        cluster_map[cl] = cl

        obs_final = obs_to_pandas(adata)
        ct_counts = obs_final[label_col].astype(str).value_counts().to_dict()
        ann_rows = [
            {"cluster": cl, "cell_type": cluster_map.get(cl, "Unassigned")}
            for cl in sorted_levels(obs_final[group_by])
        ]
        ann_path = out_dir / "scatac_annotations.tsv"
        pd.DataFrame(ann_rows).to_csv(ann_path, sep="\t", index=False, encoding="utf-8")
        tables.append(str(ann_path))

        if "X_umap" in adata.obsm:
            import matplotlib.pyplot as plt

            xy = np.asarray(adata.obsm["X_umap"], dtype=np.float64)
            ser = obs_final[label_col].astype(str)
            cats = sorted(ser.unique())
            cmap = plt.get_cmap("tab20" if len(cats) > 10 else "tab10")
            fig, ax = plt.subplots(figsize=(6.5, 5.5))
            for i, c in enumerate(cats):
                m = (ser == c).to_numpy()
                ax.scatter(xy[m, 0], xy[m, 1], s=8, alpha=0.75, color=cmap(i % cmap.N), label=c, edgecolors="none")
            ax.set_title(f"scATAC Annotated UMAP ({label_col})")
            ax.set_xlabel("UMAP1")
            ax.set_ylabel("UMAP2")
            ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False, markerscale=2)
            fig.tight_layout()
            figures.append(save_fig(fig, out_dir / "scatac_umap_annotated.png"))

    result = {
        "input": input_path,
        "output": str(out_p),
        "gene_activity_matrix": ga_saved,
        "method": method_used,
        "group_by": group_by,
        "label_col": label_col,
        "cluster_mapping": cluster_map,
        "cell_type_counts": ct_counts,
        "figures": figures,
        "tables": tables,
    }
    emit(result, tool="scatac_annotate", input_path=input_path)


if __name__ == "__main__":
    main()
