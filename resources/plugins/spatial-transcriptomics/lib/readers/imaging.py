"""Single-cell / subcellular imaging spatial transcriptomics readers:
  - 10x Genomics Xenium (cell_feature_matrix.h5 or mtx dir + cells.csv/.parquet)
  - NanoString CosMx SMI (*exprMat*.csv* + *metadata*.csv*)
  - Vizgen MERSCOPE (cell_by_gene.csv* + cell_metadata.csv*)
"""

import glob
import os
import re

import numpy as np
import pandas as pd
import scipy.sparse as sp

from . import finalize

_XENIUM_CTRL_RE = re.compile(r"^(negcontrol|blank|unassigned|deprecatedcodeword)", re.IGNORECASE)
_COSMX_CTRL_RE = re.compile(r"^(negprb|systemcontrol|falsecode)", re.IGNORECASE)
_MERSCOPE_CTRL_RE = re.compile(r"^blank[-_]", re.IGNORECASE)


def find_imaging_files(directory):
    """Identify imaging platform files inside ``directory``, or return None."""
    if not os.path.isdir(directory):
        return None
    # 1) 10x Xenium
    x_cells = next(
        (os.path.join(directory, fn) for fn in ("cells.parquet", "cells.csv.gz", "cells.csv")
         if os.path.isfile(os.path.join(directory, fn))),
        None,
    )
    x_h5 = os.path.join(directory, "cell_feature_matrix.h5")
    x_mtx = os.path.join(directory, "cell_feature_matrix")
    if x_cells and (os.path.isfile(x_h5) or os.path.isdir(x_mtx)):
        return {"kind": "xenium-dir", "cells": x_cells, "h5": x_h5 if os.path.isfile(x_h5) else None, "mtx": x_mtx if os.path.isdir(x_mtx) else None}

    # 2) Vizgen MERSCOPE
    m_expr = next(
        (os.path.join(directory, fn) for fn in ("cell_by_gene.csv.gz", "cell_by_gene.csv")
         if os.path.isfile(os.path.join(directory, fn))),
        None,
    )
    m_meta = next(
        (os.path.join(directory, fn) for fn in ("cell_metadata.csv.gz", "cell_metadata.csv")
         if os.path.isfile(os.path.join(directory, fn))),
        None,
    )
    if m_expr and m_meta:
        return {"kind": "merscope-dir", "expr": m_expr, "meta": m_meta}

    # 3) NanoString CosMx
    entries = sorted(os.listdir(directory))
    c_expr = next(
        (os.path.join(directory, fn) for fn in entries
         if "exprmat" in fn.lower() and fn.lower().endswith((".csv", ".csv.gz"))),
        None,
    )
    c_meta = next(
        (os.path.join(directory, fn) for fn in entries
         if "metadata" in fn.lower() and fn.lower().endswith((".csv", ".csv.gz"))),
        None,
    )
    if c_expr and c_meta:
        return {"kind": "cosmx-dir", "expr": c_expr, "meta": c_meta}
    return None


def _separate_controls(adata, pattern, obs_key):
    ctrl_mask = np.array([bool(pattern.match(str(g))) for g in adata.var_names], dtype=bool)
    if ctrl_mask.any():
        ctrl_counts = np.asarray(adata.X[:, ctrl_mask].sum(axis=1)).ravel()
        adata.obs[obs_key] = ctrl_counts.astype(np.float64)
        adata = adata[:, ~ctrl_mask].copy()
    else:
        adata.obs[obs_key] = 0.0
    return adata, int(ctrl_mask.sum())


def _read_10x_any(mtx_dir, var_names="gene_symbols"):
    import anndata as ad
    import scanpy as sc
    from scipy.io import mmread

    if os.path.isfile(os.path.join(mtx_dir, "matrix.mtx.gz")):
        return sc.read_10x_mtx(mtx_dir, var_names=var_names)
    mtx_file = os.path.join(mtx_dir, "matrix.mtx")
    if not os.path.isfile(mtx_file):
        return sc.read_10x_mtx(mtx_dir, var_names=var_names)
    mat = sp.csr_matrix(mmread(mtx_file).T.astype(np.float32))
    bc_path = next(
        os.path.join(mtx_dir, fn) for fn in ("barcodes.tsv", "barcodes.tsv.gz")
        if os.path.isfile(os.path.join(mtx_dir, fn))
    )
    ft_path = next(
        os.path.join(mtx_dir, fn) for fn in ("features.tsv", "genes.tsv", "features.tsv.gz", "genes.tsv.gz")
        if os.path.isfile(os.path.join(mtx_dir, fn))
    )
    barcodes = pd.read_csv(bc_path, sep="\t", header=None, dtype=str).iloc[:, 0].tolist()
    ft_df = pd.read_csv(ft_path, sep="\t", header=None, dtype=str)
    col_idx = 1 if (var_names == "gene_symbols" and ft_df.shape[1] >= 2) else 0
    genes = ft_df.iloc[:, col_idx].tolist()
    return ad.AnnData(X=mat, obs=pd.DataFrame(index=pd.Index(barcodes)), var=pd.DataFrame(index=pd.Index(genes)))


def read_xenium_dir(path, var_names="gene_symbols"):
    import scanpy as sc

    info = find_imaging_files(path)
    if not info or info["kind"] != "xenium-dir":
        raise ValueError(f"not a 10x Xenium directory (expected cell_feature_matrix + cells.csv/.parquet): {path}")

    if info["h5"]:
        adata = sc.read_10x_h5(info["h5"])
    else:
        adata = _read_10x_any(info["mtx"], var_names=var_names)
    adata.var_names_make_unique()

    cells_path = info["cells"]
    if cells_path.endswith(".parquet"):
        try:
            cells_df = pd.read_parquet(cells_path)
        except Exception as exc:
            raise ValueError(f"cannot read Xenium cells.parquet (provide cells.csv.gz or install pyarrow): {exc}") from exc
    else:
        cells_df = pd.read_csv(cells_path)

    if "cell_id" in cells_df.columns:
        cells_df["cell_id"] = cells_df["cell_id"].astype(str)
        cells_df = cells_df.set_index("cell_id")
    else:
        cells_df.index = cells_df.index.astype(str)

    adata.obs_names = adata.obs_names.astype(str)
    shared = [cid for cid in adata.obs_names if cid in cells_df.index]
    if not shared:
        raise ValueError("0 cell_ids overlap between Xenium expression matrix and cells metadata")
    adata = adata[shared].copy()
    aligned = cells_df.loc[shared]

    x_col = next((c for c in ("x_centroid", "x", "center_x") if c in aligned.columns), None)
    y_col = next((c for c in ("y_centroid", "y", "center_y") if c in aligned.columns), None)
    if not x_col or not y_col:
        raise ValueError(f"Xenium cells table missing x_centroid/y_centroid coordinates: {list(aligned.columns)}")
    adata.obsm["spatial"] = aligned[[x_col, y_col]].to_numpy(dtype=np.float64)
    for col in ("cell_area", "nucleus_area", "transcript_counts", "control_probe_counts", "control_codeword_counts"):
        if col in aligned.columns:
            adata.obs[col] = pd.to_numeric(aligned[col], errors="coerce").to_numpy()

    adata, n_ctrl = _separate_controls(adata, _XENIUM_CTRL_RE, "control_probe_counts")
    return finalize(
        adata,
        {
            "platform": "xenium",
            "input_kind": "xenium-dir",
            "unit": "segmented_cell",
            "n_control_probes_separated": n_ctrl,
        },
    )


def _cosmx_index(df):
    cols = {c.lower(): c for c in df.columns}
    cid_col = cols.get("cell_id") or cols.get("cell") or df.columns[0]
    fov_col = cols.get("fov")
    if fov_col and fov_col != cid_col:
        idx = [f"fov{f}_cell{c}" for f, c in zip(df[fov_col].astype(str), df[cid_col].astype(str))]
    else:
        idx = df[cid_col].astype(str).tolist()
    return idx, {c for c in (fov_col, cid_col) if c}


def read_cosmx_dir(path):
    import anndata as ad

    info = find_imaging_files(path)
    if not info or info["kind"] != "cosmx-dir":
        raise ValueError(f"not a NanoString CosMx directory (*exprMat*.csv + *metadata*.csv): {path}")

    expr_df = pd.read_csv(info["expr"])
    meta_df = pd.read_csv(info["meta"])
    e_idx, e_drop = _cosmx_index(expr_df)
    m_idx, _ = _cosmx_index(meta_df)
    expr_df.index = e_idx
    meta_df.index = m_idx

    gene_cols = [c for c in expr_df.columns if c not in e_drop]
    shared = [cid for cid in expr_df.index if cid in meta_df.index]
    if not shared:
        raise ValueError("0 cell IDs overlap between CosMx exprMat and metadata CSVs")

    sub_expr = expr_df.loc[shared, gene_cols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    sub_meta = meta_df.loc[shared]
    x_col = next((c for c in ("CenterX_global_px", "CenterX_local_px", "x_centroid", "x") if c in sub_meta.columns), None)
    y_col = next((c for c in ("CenterY_global_px", "CenterY_local_px", "y_centroid", "y") if c in sub_meta.columns), None)
    if not x_col or not y_col:
        raise ValueError(f"CosMx metadata missing CenterX/CenterY columns: {list(sub_meta.columns)}")

    obs = pd.DataFrame(index=pd.Index(shared, name="cell_id"))
    for col in ("fov", "Area", "nCount_RNA", "nFeature_RNA", "cell_type"):
        if col in sub_meta.columns:
            obs[col] = sub_meta[col].to_numpy()
    adata = ad.AnnData(
        X=sp.csr_matrix(sub_expr.to_numpy(dtype=np.float32)),
        obs=obs,
        var=pd.DataFrame(index=pd.Index([str(g) for g in gene_cols])),
    )
    adata.obsm["spatial"] = sub_meta[[x_col, y_col]].to_numpy(dtype=np.float64)
    adata, n_ctrl = _separate_controls(adata, _COSMX_CTRL_RE, "negprobe_counts")
    return finalize(
        adata,
        {
            "platform": "cosmx",
            "input_kind": "cosmx-dir",
            "unit": "segmented_cell",
            "n_control_probes_separated": n_ctrl,
        },
    )


def read_merscope_dir(path):
    import anndata as ad

    info = find_imaging_files(path)
    if not info or info["kind"] != "merscope-dir":
        raise ValueError(f"not a Vizgen MERSCOPE directory (cell_by_gene.csv + cell_metadata.csv): {path}")

    expr_df = pd.read_csv(info["expr"], index_col=0)
    meta_df = pd.read_csv(info["meta"], index_col=0)
    expr_df.index = expr_df.index.astype(str)
    meta_df.index = meta_df.index.astype(str)

    shared = [cid for cid in expr_df.index if cid in meta_df.index]
    if not shared:
        raise ValueError("0 cell IDs overlap between MERSCOPE cell_by_gene and cell_metadata")

    sub_expr = expr_df.loc[shared].apply(pd.to_numeric, errors="coerce").fillna(0.0)
    sub_meta = meta_df.loc[shared]
    x_col = next((c for c in ("center_x", "x", "x_centroid") if c in sub_meta.columns), None)
    y_col = next((c for c in ("center_y", "y", "y_centroid") if c in sub_meta.columns), None)
    if not x_col or not y_col:
        raise ValueError(f"MERSCOPE cell_metadata missing center_x/center_y columns: {list(sub_meta.columns)}")

    obs = pd.DataFrame(index=pd.Index(shared, name="cell_id"))
    for col in ("fov", "volume", "min_x", "max_x", "min_y", "max_y"):
        if col in sub_meta.columns:
            obs[col] = pd.to_numeric(sub_meta[col], errors="coerce").to_numpy()
    adata = ad.AnnData(
        X=sp.csr_matrix(sub_expr.to_numpy(dtype=np.float32)),
        obs=obs,
        var=pd.DataFrame(index=pd.Index([str(g) for g in sub_expr.columns])),
    )
    adata.obsm["spatial"] = sub_meta[[x_col, y_col]].to_numpy(dtype=np.float64)
    adata, n_ctrl = _separate_controls(adata, _MERSCOPE_CTRL_RE, "blank_counts")
    return finalize(
        adata,
        {
            "platform": "merscope",
            "input_kind": "merscope-dir",
            "unit": "segmented_cell",
            "n_control_probes_separated": n_ctrl,
        },
    )
