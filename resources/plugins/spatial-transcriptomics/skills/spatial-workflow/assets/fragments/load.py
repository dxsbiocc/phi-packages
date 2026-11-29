# data_path, platform, bin_size and cellbin are set in the config cell above.
# Spatial coordinates land in adata.obsm['spatial']; every later spatial statistic
# reads them from there. Raw counts are kept in adata.layers['counts'].
import gzip

import h5py
from scipy import sparse


def _bin_xy(x, y, n):
    x = np.asarray(x, dtype=np.int64)
    y = np.asarray(y, dtype=np.int64)
    if n and n > 1:
        x = (x // n) * n
        y = (y // n) * n
    return x, y


def _bins_to_adata(bx, by, genes, gene_index, counts):
    bins, bin_index = np.unique(np.stack([bx, by], axis=1), axis=0, return_inverse=True)
    gene_names, gene_cols = np.unique(genes, return_inverse=True)
    matrix = sparse.coo_matrix(
        (counts, (bin_index, gene_cols)), shape=(bins.shape[0], gene_names.shape[0])
    ).tocsr()
    matrix.sum_duplicates()
    out = sc.AnnData(
        X=matrix,
        obs=pd.DataFrame(index=[f"{int(a)}_{int(b)}" for a, b in bins]),
        var=pd.DataFrame(index=pd.Index(gene_names)),
    )
    out.obsm["spatial"] = bins.astype(float)
    return out


def _read_gef_square(path, chosen):
    with h5py.File(path, "r") as handle:
        available = sorted(int(k[3:]) for k in handle["geneExp"] if k.startswith("bin"))
        auto = False
        if chosen is None:
            if len(available) == 1:
                chosen = available[0]
            else:
                chosen = next((b for b in (20, 50, 10, 100) if b in available), min(available))
                auto = True
        if chosen not in available:
            raise ValueError(f"bin {chosen} not in GEF; available: {available}")
        group = handle["geneExp"][f"bin{chosen}"]
        gene = np.asarray(group["gene"])
        expression = np.asarray(group["expression"])
        genes = np.array([g.decode() if isinstance(g, bytes) else str(g) for g in gene["gene"]])
        offsets = gene["offset"].astype(np.int64)
        per_gene = gene["count"].astype(np.int64)
        bx, by = _bin_xy(expression["x"], expression["y"], chosen)
        bins, bin_index = np.unique(np.stack([bx, by], axis=1), axis=0, return_inverse=True)
        rows = bin_index
        cols = np.repeat(np.arange(genes.shape[0], dtype=np.int64), per_gene)
        matrix = sparse.coo_matrix(
            (expression["count"].astype(np.float64), (rows, cols)),
            shape=(bins.shape[0], genes.shape[0]),
        ).tocsr()
        matrix.sum_duplicates()
        out = sc.AnnData(
            X=matrix,
            obs=pd.DataFrame(index=[f"{int(a)}_{int(b)}" for a, b in bins]),
            var=pd.DataFrame(index=pd.Index(genes)),
        )
        out.obsm["spatial"] = bins.astype(float)
        info(f"Stereo-seq GEF square bin {chosen} (auto={auto}); bins available: {available}")
        return out, {"platform": "stereoseq", "bin_size": chosen, "bin_auto": auto,
                     "available_bins": available, "input_kind": "stereoseq-gef"}


def _read_gem(path, chosen, as_cellbin):
    opener = gzip.open if path.lower().endswith(".gz") else open
    with opener(path, "rt") as handle:
        header = None
        for line in handle:
            if not line.startswith("#"):
                header = line.rstrip("\n").split("\t")
                break
        rows = [ln.rstrip("\n").split("\t") for ln in handle if ln.strip() and not ln.startswith("#")]
    frame = pd.DataFrame(rows, columns=header)
    if as_cellbin or "CellID" in frame.columns:
        cells, cell_index = np.unique(frame["CellID"].astype(np.int64), return_inverse=True)
        gene_names, gene_index = np.unique(frame["geneName"].astype(str), return_inverse=True)
        matrix = sparse.coo_matrix(
            (frame["MIDCount"].astype(np.float64), (cell_index, gene_index)),
            shape=(cells.shape[0], gene_names.shape[0]),
        ).tocsr()
        matrix.sum_duplicates()
        coords = frame.groupby(frame["CellID"].astype(np.int64))[["x", "y"]].first().reindex(cells)
        out = sc.AnnData(X=matrix, obs=pd.DataFrame(index=[str(int(c)) for c in cells]),
                         var=pd.DataFrame(index=pd.Index(gene_names)))
        out.obsm["spatial"] = coords.to_numpy(dtype=float)
        return out, {"platform": "stereoseq", "cellbin": True, "bin_size": None,
                     "input_kind": "stereoseq-gem-cellbin", "segmentation": "upstream SAW cellCut"}
    chosen = chosen or 1
    bx, by = _bin_xy(frame["x"], frame["y"], chosen)
    out = _bins_to_adata(bx, by, frame["geneName"].astype(str).to_numpy(),
                         None, frame["MIDCount"].astype(np.float64).to_numpy())
    return out, {"platform": "stereoseq", "bin_size": chosen, "input_kind": "stereoseq-gem"}


lower = data_path.lower()
if os.path.isdir(data_path):
    if os.path.isdir(os.path.join(data_path, "spatial")):
        loaded_kind = "visium-dir"
        info("reading Visium directory " + data_path)
        adata = sc.read_visium(data_path, var_names="gene_symbols")
        platform_info = {"platform": "visium", "input_kind": "visium-dir"}
    else:
        import re as _re
        import anndata as _ad

        _entries = sorted(os.listdir(data_path))
        _x_cells = next(
            (os.path.join(data_path, fn) for fn in ("cells.parquet", "cells.csv.gz", "cells.csv")
             if os.path.isfile(os.path.join(data_path, fn))),
            None,
        )
        _x_h5 = os.path.join(data_path, "cell_feature_matrix.h5")
        _x_mtx = os.path.join(data_path, "cell_feature_matrix")
        _m_expr = next(
            (os.path.join(data_path, fn) for fn in ("cell_by_gene.csv.gz", "cell_by_gene.csv")
             if os.path.isfile(os.path.join(data_path, fn))),
            None,
        )
        _m_meta = next(
            (os.path.join(data_path, fn) for fn in ("cell_metadata.csv.gz", "cell_metadata.csv")
             if os.path.isfile(os.path.join(data_path, fn))),
            None,
        )
        _c_expr = next(
            (os.path.join(data_path, fn) for fn in _entries
             if "exprmat" in fn.lower() and fn.lower().endswith((".csv", ".csv.gz"))),
            None,
        )
        _c_meta = next(
            (os.path.join(data_path, fn) for fn in _entries
             if "metadata" in fn.lower() and fn.lower().endswith((".csv", ".csv.gz"))),
            None,
        )
        if _x_cells and (os.path.isfile(_x_h5) or os.path.isdir(_x_mtx)):
            loaded_kind = "xenium-dir"
            if os.path.isfile(_x_h5):
                adata = sc.read_10x_h5(_x_h5)
            elif os.path.isfile(os.path.join(_x_mtx, "matrix.mtx.gz")):
                adata = sc.read_10x_mtx(_x_mtx, var_names="gene_symbols")
            else:
                from scipy.io import mmread as _mmread
                _mat = sparse.csr_matrix(_mmread(os.path.join(_x_mtx, "matrix.mtx")).T.astype(np.float32))
                _bc = pd.read_csv(os.path.join(_x_mtx, "barcodes.tsv"), sep="\t", header=None, dtype=str).iloc[:, 0].tolist()
                _ft = pd.read_csv(next(os.path.join(_x_mtx, fn) for fn in ("features.tsv", "genes.tsv") if os.path.isfile(os.path.join(_x_mtx, fn))), sep="\t", header=None, dtype=str)
                _genes = (_ft.iloc[:, 1] if _ft.shape[1] >= 2 else _ft.iloc[:, 0]).tolist()
                adata = _ad.AnnData(X=_mat, obs=pd.DataFrame(index=pd.Index(_bc)), var=pd.DataFrame(index=pd.Index(_genes)))
            adata.var_names_make_unique()
            _cdf = pd.read_parquet(_x_cells) if _x_cells.endswith(".parquet") else pd.read_csv(_x_cells)
            if "cell_id" in _cdf.columns:
                _cdf["cell_id"] = _cdf["cell_id"].astype(str)
                _cdf = _cdf.set_index("cell_id")
            else:
                _cdf.index = _cdf.index.astype(str)
            adata.obs_names = adata.obs_names.astype(str)
            _shared = [c for c in adata.obs_names if c in _cdf.index]
            adata = adata[_shared].copy()
            _al = _cdf.loc[_shared]
            _xc = next((c for c in ("x_centroid", "x", "center_x") if c in _al.columns), None)
            _yc = next((c for c in ("y_centroid", "y", "center_y") if c in _al.columns), None)
            adata.obsm["spatial"] = _al[[_xc, _yc]].to_numpy(dtype=np.float64)
            _cmask = np.array([bool(_re.match(r"^(negcontrol|blank|unassigned|deprecatedcodeword)", str(g), _re.I)) for g in adata.var_names])
            if _cmask.any():
                adata.obs["control_probe_counts"] = np.asarray(adata.X[:, _cmask].sum(axis=1)).ravel()
                adata = adata[:, ~_cmask].copy()
            platform_info = {"platform": "xenium", "input_kind": "xenium-dir", "unit": "segmented_cell"}
        elif _m_expr and _m_meta:
            loaded_kind = "merscope-dir"
            _edf = pd.read_csv(_m_expr, index_col=0)
            _mdf = pd.read_csv(_m_meta, index_col=0)
            _edf.index = _edf.index.astype(str)
            _mdf.index = _mdf.index.astype(str)
            _shared = [c for c in _edf.index if c in _mdf.index]
            _sub_e = _edf.loc[_shared].apply(pd.to_numeric, errors="coerce").fillna(0.0)
            _sub_m = _mdf.loc[_shared]
            _xc = next((c for c in ("center_x", "x", "x_centroid") if c in _sub_m.columns), None)
            _yc = next((c for c in ("center_y", "y", "y_centroid") if c in _sub_m.columns), None)
            adata = _ad.AnnData(X=sparse.csr_matrix(_sub_e.to_numpy(dtype=np.float32)), obs=pd.DataFrame(index=pd.Index(_shared)), var=pd.DataFrame(index=pd.Index([str(g) for g in _sub_e.columns])))
            adata.obsm["spatial"] = _sub_m[[_xc, _yc]].to_numpy(dtype=np.float64)
            _cmask = np.array([bool(_re.match(r"^blank[-_]", str(g), _re.I)) for g in adata.var_names])
            if _cmask.any():
                adata.obs["blank_counts"] = np.asarray(adata.X[:, _cmask].sum(axis=1)).ravel()
                adata = adata[:, ~_cmask].copy()
            platform_info = {"platform": "merscope", "input_kind": "merscope-dir", "unit": "segmented_cell"}
        elif _c_expr and _c_meta:
            loaded_kind = "cosmx-dir"
            _edf = pd.read_csv(_c_expr)
            _mdf = pd.read_csv(_c_meta)
            _ec = {c.lower(): c for c in _edf.columns}
            _mc = {c.lower(): c for c in _mdf.columns}
            _ecid = _ec.get("cell_id") or _ec.get("cell") or _edf.columns[0]
            _mcid = _mc.get("cell_id") or _mc.get("cell") or _mdf.columns[0]
            _efov, _mfov = _ec.get("fov"), _mc.get("fov")
            _edf.index = [f"fov{f}_cell{c}" for f, c in zip(_edf[_efov].astype(str), _edf[_ecid].astype(str))] if _efov else _edf[_ecid].astype(str).tolist()
            _mdf.index = [f"fov{f}_cell{c}" for f, c in zip(_mdf[_mfov].astype(str), _mdf[_mcid].astype(str))] if _mfov else _mdf[_mcid].astype(str).tolist()
            _gcols = [c for c in _edf.columns if c not in {_efov, _ecid}]
            _shared = [c for c in _edf.index if c in _mdf.index]
            _sub_e = _edf.loc[_shared, _gcols].apply(pd.to_numeric, errors="coerce").fillna(0.0)
            _sub_m = _mdf.loc[_shared]
            _xc = next((c for c in ("CenterX_global_px", "CenterX_local_px", "x_centroid", "x") if c in _sub_m.columns), None)
            _yc = next((c for c in ("CenterY_global_px", "CenterY_local_px", "y_centroid", "y") if c in _sub_m.columns), None)
            adata = _ad.AnnData(X=sparse.csr_matrix(_sub_e.to_numpy(dtype=np.float32)), obs=pd.DataFrame(index=pd.Index(_shared)), var=pd.DataFrame(index=pd.Index([str(g) for g in _gcols])))
            adata.obsm["spatial"] = _sub_m[[_xc, _yc]].to_numpy(dtype=np.float64)
            _cmask = np.array([bool(_re.match(r"^(negprb|systemcontrol|falsecode)", str(g), _re.I)) for g in adata.var_names])
            if _cmask.any():
                adata.obs["negprobe_counts"] = np.asarray(adata.X[:, _cmask].sum(axis=1)).ravel()
                adata = adata[:, ~_cmask].copy()
            platform_info = {"platform": "cosmx", "input_kind": "cosmx-dir", "unit": "segmented_cell"}
        else:
            raise ValueError(
                "--input is a directory with no spatial/, Xenium, CosMx, or MERSCOPE files"
            )
elif lower.endswith(".h5ad"):
    loaded_kind = "anndata"
    adata = sc.read_h5ad(data_path)
    if "spatial" not in adata.obsm and {"x", "y"} <= set(adata.obs):
        adata.obsm["spatial"] = adata.obs[["x", "y"]].to_numpy(dtype=float)
    platform_info = {"platform": "anndata", "input_kind": "anndata"}
elif lower.endswith(".gef"):
    loaded_kind = "stereoseq-gef"
    adata, platform_info = _read_gef_square(data_path, bin_size)
elif lower.endswith((".gem", ".gem.gz")):
    loaded_kind = "stereoseq-gem"
    adata, platform_info = _read_gem(data_path, bin_size, cellbin)
elif lower.endswith(".h5"):
    loaded_kind = "visium-h5"
    adata = sc.read_10x_h5(data_path, var_names="gene_symbols")
    adata.var_names_make_unique()
    platform_info = {"platform": "visium", "input_kind": "visium-h5"}
    info("read a .h5 matrix; if it has no tissue positions, pass the Space Ranger directory instead")
elif lower.endswith((".csv", ".tsv", ".csv.gz", ".tsv.gz")):
    loaded_kind = "spatial-table"
    sep = "," if lower.endswith((".csv", ".csv.gz")) else "\t"
    frame = pd.read_csv(data_path, sep=sep)
    bx, by = _bin_xy(frame["x"], frame["y"], bin_size)
    adata = _bins_to_adata(bx, by, frame["gene"].astype(str).to_numpy(),
                           None, frame["count"].astype(np.float64).to_numpy())
    platform_info = {"platform": "visium-hd", "input_kind": "spatial-table", "bin_size": bin_size}
else:
    raise ValueError(
        "unsupported --input; expected a Visium directory/.h5, a Stereo-seq .gef/.gem, "
        "a Visium HD bin table (.csv/.tsv with gene,x,y,count), or an .h5ad with spatial coordinates"
    )

adata.var_names_make_unique()
if "spatial" not in adata.obsm:
    raise ValueError(
        "loaded object has no obsm['spatial']; spatial statistics need coordinates. "
        "For Visium pass the Space Ranger directory (spatial/tissue_positions.csv)."
    )
if "counts" not in adata.layers:
    info("no counts layer; snapshotting X as counts")
    adata.layers["counts"] = adata.X.copy()
adata.uns["spatial_platform"] = platform_info
bin_info = {k: platform_info.get(k) for k in ("bin_size", "bin_auto", "available_bins", "cellbin")}

# HARD GATE: if min_genes would remove every spatial unit, say so here instead of
# failing later with an empty-object error.
gate = 0 if min_genes is None else min_genes
detected = np.asarray((adata.layers["counts"] > 0).sum(axis=1)).ravel()
print(f"genes detected per unit: min {detected.min()}, median {int(np.median(detected))}, max {detected.max()}")
if (detected > gate).sum() == 0:
    raise ValueError(
        f"No spatial unit has more than {gate} detected genes, so filtering would remove "
        "every unit. Lower min_genes in the config cell, check the bin size, or verify the "
        "matrix rows are genes."
    )
print(adata)