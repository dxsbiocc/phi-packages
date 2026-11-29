# Single-cell gene set module scoring (sc.tl.score_genes) and cluster marker
# hypergeometric over-representation on the unscaled lognorm snapshot.
import json
import matplotlib.pyplot as plt
from scipy import stats as scipy_stats


def _bh_adjust(pvals):
    arr = np.asarray(pvals, dtype=np.float64)
    n = len(arr)
    if n == 0:
        return arr
    order = np.argsort(arr)
    ranked = arr[order] * n / np.arange(1, n + 1, dtype=np.float64)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty_like(ranked)
    out[order] = np.clip(ranked, 0.0, 1.0)
    return out


def _load_genesets(path):
    if not path:
        return {
            "Interferon_Response": ["ISG15", "IFIT1", "IFIT3", "MX1", "OAS1", "STAT1", "IRF7", "GBP1", "CXCL10"],
            "Inflammatory_NFkB": ["NFKBIA", "TNFAIP3", "IL1B", "IL6", "CCL2", "CXCL8", "ICAM1", "TNF"],
            "Cell_Cycle_S_G2M": ["MKI67", "TOP2A", "PCNA", "MCM2", "MCM6", "CDK1", "CCNB1", "TYMS"],
            "Cytotoxicity_NK_CD8": ["GZMB", "PRF1", "IFNG", "NKG7", "GNLY", "KLRD1", "CCL5", "CTSW"],
            "T_Reg_Suppression": ["FOXP3", "IL2RA", "CTLA4", "TIGIT", "IKZF2", "TNFRSF18", "CCR8"],
            "Myeloid_Activation": ["LYZ", "CD68", "CD14", "TYROBP", "FCER1G", "CSF1R", "AIF1", "S100A8"],
            "Hypoxia_Glycolysis": ["VEGFA", "SLC2A1", "LDHA", "PDK1", "BNIP3", "ENO1", "HK2", "PGK1"],
            "P53_Stress_Arrest": ["TP53", "CDKN1A", "MDM2", "BAX", "GADD45A", "FAS", "BBC3"],
        }, "curated_starter_v1"

    if not os.path.exists(path):
        raise ValueError(f"genesets_path not found: {path}")
    low = path.lower()
    out = {}
    if low.endswith(".json"):
        with open(path, encoding="utf-8") as fh:
            raw = json.load(fh)
        for k, v in raw.items():
            if isinstance(v, list) and v:
                out[str(k)] = [str(g).strip() for g in v if str(g).strip()]
    elif low.endswith(".gmt"):
        with open(path, encoding="utf-8", errors="replace") as fh:
            for line in fh:
                parts = line.rstrip("\r\n").split("\t")
                if len(parts) >= 3 and parts[0].strip():
                    gs = [g.strip() for g in parts[2:] if g.strip()]
                    if gs:
                        out[parts[0].strip()] = gs
    else:
        sep = "," if low.endswith(".csv") else "\t"
        df = pd.read_csv(path, sep=sep, header=None, dtype=str).dropna(how="all")
        if df.shape[1] < 2:
            raise ValueError("gene set table needs at least 2 columns: geneset, gene")
        first = [str(v).strip().lower() for v in df.iloc[0, :2].tolist()]
        if first[0] in {"geneset", "gene_set", "pathway", "term", "set"}:
            df = df.iloc[1:]
        for k, sub in df.groupby(df.iloc[:, 0]):
            out[str(k).strip()] = [str(g).strip() for g in sub.iloc[:, 1] if pd.notna(g) and str(g).strip()]
    if not out:
        raise ValueError(f"no gene sets parsed from {path}")
    return out, os.path.basename(path)


_gs_dict, _gs_resource = _load_genesets(genesets_path)
if "lognorm" in adata.layers:
    _work = adata.copy()
    _work.X = adata.layers["lognorm"].copy()
else:
    _work = adata.copy()
    analysis_notes.append("lognorm layer missing; scoring gene sets on active adata.X")

_upper_map = {str(g).upper(): str(g) for g in _work.var_names}
_n_bins = max(2, min(int(geneset_n_bins), max(2, _work.n_vars // 5)))
_ctrl_sz = max(5, min(int(geneset_ctrl_size), max(5, _work.n_vars // 4)))

_scored_names = []
_score_cols = []
_matched_map = {}
_skipped_sets = []
for _gs_name, _genes in _gs_dict.items():
    _matched = list(dict.fromkeys(_upper_map[g.upper()] for g in _genes if g.upper() in _upper_map))
    if len(_matched) < 2:
        _skipped_sets.append(_gs_name)
        continue
    _col = f"score_{_gs_name}"
    sc.tl.score_genes(
        _work,
        gene_list=_matched,
        ctrl_as_ref=False,
        n_bins=_n_bins,
        ctrl_size=_ctrl_sz,
        score_name=_col,
        random_state=seed,
        use_raw=False,
    )
    adata.obs[_col] = _work.obs[_col].to_numpy(dtype=np.float64)
    _scored_names.append(_gs_name)
    _score_cols.append(_col)
    _matched_map[_gs_name] = set(_matched)

if not _scored_names:
    raise ValueError("0 gene sets had >=2 genes matching adata.var_names")

_gs_dir = os.path.dirname(os.path.abspath(geneset_output))
if _gs_dir:
    os.makedirs(_gs_dir, exist_ok=True)
_cell_scores_df = adata.obs[_score_cols].copy()
_cell_scores_df.index.name = "cell"
_cell_scores_df.columns = _scored_names
_cell_path = os.path.join(_gs_dir or ".", "cell_geneset_scores.tsv")
_cell_scores_df.round(5).to_csv(_cell_path, sep="\t")

_gcol = group_by if group_by in adata.obs.columns else None
_summary_path = geneset_output
_ora_path = None
_top_records = []

if _gcol:
    _gvals = adata.obs[_gcol].astype(str)
    _glevels = sorted_levels(_gvals)
    _sum_rows = []
    _raw_p = []
    for _lvl in _glevels:
        _in_m = (_gvals == _lvl).to_numpy()
        _out_m = ~_in_m
        for _gname in _scored_names:
            _v_in = _cell_scores_df.loc[_in_m, _gname].to_numpy(dtype=np.float64)
            _v_out = _cell_scores_df.loc[_out_m, _gname].to_numpy(dtype=np.float64)
            _m_in = float(_v_in.mean())
            _m_out = float(_v_out.mean()) if _out_m.any() else _m_in
            if len(_v_in) >= 2 and len(_v_out) >= 2:
                _, _pv = scipy_stats.mannwhitneyu(_v_in, _v_out, alternative="two-sided")
            else:
                _pv = 1.0
            _raw_p.append(float(_pv))
            _sum_rows.append({
                "group": _lvl,
                "geneset": _gname,
                "n_cells": int(_in_m.sum()),
                "n_genes_matched": len(_matched_map[_gname]),
                "mean_score": round(_m_in, 5),
                "diff_vs_rest": round(_m_in - _m_out, 5),
                "pvalue": float(_pv),
            })
    _fdrs = _bh_adjust(_raw_p)
    for _r, _q in zip(_sum_rows, _fdrs):
        _r["fdr"] = float(_q)
    _sum_df = pd.DataFrame(_sum_rows).sort_values(["fdr", "diff_vs_rest"], ascending=[True, False])
    _sum_df.to_csv(_summary_path, sep="\t", index=False)
    _top_records = _sum_df.head(15).to_dict(orient="records")

    _piv = _sum_df.pivot(index="geneset", columns="group", values="mean_score").reindex(_scored_names).fillna(0.0)
    _fig, _ax = plt.subplots(figsize=(max(5.5, 0.7 * _piv.shape[1] + 2.2), max(4.0, 0.38 * len(_scored_names) + 1.5)))
    _vmax = max(0.25, float(np.max(np.abs(_piv.to_numpy()))))
    _im = _ax.imshow(_piv.to_numpy(), aspect="auto", cmap="RdBu_r", vmin=-_vmax, vmax=_vmax)
    _ax.set_xticks(np.arange(_piv.shape[1]))
    _ax.set_xticklabels(_piv.columns.tolist(), rotation=30, ha="right", fontsize=8)
    _ax.set_yticks(np.arange(len(_scored_names)))
    _ax.set_yticklabels(_scored_names, fontsize=8)
    _ax.set_title(f"Gene set module scores ({_gcol})")
    _fig.colorbar(_im, ax=_ax, label="Mean module score")
    show_plot(_ax, "geneset-heatmap")

    # Optional cluster marker ORA when rank_genes_groups is already stored
    if "rank_genes_groups" in adata.uns and len(_glevels) >= 2:
        _rgg = adata.uns["rank_genes_groups"]
        _bg = set(_work.var_names)
        _N = len(_bg)
        _ora_rows = []
        _ora_p = []
        for _lvl in _glevels:
            try:
                _names_g = list(_rgg["names"][_lvl])[:50]
            except (KeyError, TypeError, ValueError):
                continue
            _fg = {str(g) for g in _names_g} & _bg
            _n = len(_fg)
            for _gname, _members in _matched_map.items():
                _K = len(_members)
                _k = len(_fg & _members)
                _pv = float(scipy_stats.hypergeom.sf(_k - 1, _N, _K, _n)) if (_n and _K) else 1.0
                _ora_p.append(_pv)
                _ora_rows.append({
                    "group": _lvl,
                    "geneset": _gname,
                    "marker_top_n": _n,
                    "set_size": _K,
                    "overlap": _k,
                    "overlap_genes": ";".join(sorted(_fg & _members)),
                    "pvalue": _pv,
                })
        if _ora_rows:
            for _r, _q in zip(_ora_rows, _bh_adjust(_ora_p)):
                _r["fdr"] = float(_q)
            _ora_df = pd.DataFrame(_ora_rows).sort_values(["pvalue", "overlap"], ascending=[True, False])
            _ora_path = os.path.join(_gs_dir or ".", "cluster_geneset_ora.tsv")
            _ora_df.to_csv(_ora_path, sep="\t", index=False)

analysis_steps.append("geneset")
gs_info = {
    "resource": _gs_resource,
    "n_genesets_scored": len(_scored_names),
    "n_genesets_skipped": len(_skipped_sets),
    "genesets_scored": _scored_names,
    "score_columns": _score_cols,
    "group_by": _gcol,
    "top_scores": _top_records,
    "tables": [p for p in (_summary_path, _cell_path, _ora_path) if p],
}
print(f"geneset (scored {len(_scored_names)} sets across {adata.n_obs} cells)")
