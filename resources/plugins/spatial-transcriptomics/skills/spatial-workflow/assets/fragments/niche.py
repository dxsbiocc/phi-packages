# Spatial niche (tissue domain) segmentation partitions tissue into recurring
# microenvironments by aggregating each unit's spatial neighbourhood — a
# lightweight, pure-conda formulation of UTAG (message passing over the spatial
# graph followed by Leiden clustering).
#
# Two modes are supported:
# - composition (default): aggregate the local cell-type/cluster composition
#   around each unit (or deconvolution proportions when niche_use_deconvolution
#   is true and obsm['deconvolution'] exists), then cluster units with similar
#   neighbourhood composition into niches.
# - expression: smooth the lognorm HVG expression over the spatial graph
#   (W @ X) and cluster the smoothed representation into spatial domains.
#
# When group_column names a condition/stage column with >= 2 conditions, we also
# compute per-condition niche proportions and cross-stage shifts.
import scipy.sparse as sp
import matplotlib.pyplot as plt
import seaborn as sns

if "spatial_connectivities" not in adata.obsp:
    raise ValueError("no spatial graph; run the spatial-neighbors step first")

_niche_col = niche_column or "niche"
_niche_mode = (niche_mode or "composition").lower()
if _niche_mode not in ("composition", "expression"):
    raise ValueError(f"unsupported niche_mode '{_niche_mode}'; use 'composition' or 'expression'")

# Build row-normalized (A + I)^hops spatial aggregation operator.
A = adata.obsp["spatial_connectivities"]
if not sp.issparse(A):
    A = sp.csr_matrix(A)
A = A.astype(float)
W = A + sp.eye(adata.n_obs, format="csr", dtype=float)
row_sums = np.asarray(W.sum(axis=1)).ravel()
row_sums[row_sums == 0] = 1.0
W = sp.diags(1.0 / row_sums) @ W
_hops = max(1, int(niche_hops))
if _hops > 1:
    W_hop = W.copy()
    for _ in range(_hops - 1):
        W_hop = W_hop @ W
    W = W_hop

feature_names = None
if _niche_mode == "composition":
    if niche_use_deconvolution and "deconvolution" in adata.obsm:
        deconv = adata.obsm["deconvolution"]
        if isinstance(deconv, pd.DataFrame):
            feat_mat = deconv.to_numpy(dtype=float)
            feature_names = [str(c) for c in deconv.columns]
        else:
            feat_mat = np.asarray(deconv, dtype=float)
            feature_names = [f"type_{i}" for i in range(feat_mat.shape[1])]
        comp_source = "deconvolution"
    else:
        if group_by not in adata.obs.columns:
            raise ValueError(f"group column '{group_by}' not in obs")
        dummies = pd.get_dummies(adata.obs[group_by].astype(str), dtype=float)
        feat_mat = dummies.to_numpy(dtype=float)
        feature_names = [str(c) for c in dummies.columns]
        comp_source = f"obs:{group_by}"
    agg_mat = np.asarray(W @ feat_mat, dtype=float)
    adata.obsm["X_niche"] = agg_mat
    niche_ad = sc.AnnData(X=agg_mat, obs=adata.obs.copy())
    n_pcs_niche = min(15, max(2, agg_mat.shape[1] - 1), max(2, adata.n_obs - 1))
    if agg_mat.shape[1] > 3 and adata.n_obs > n_pcs_niche + 1:
        sc.pp.pca(niche_ad, n_comps=n_pcs_niche, random_state=seed)
        sc.pp.neighbors(niche_ad, n_neighbors=min(15, max(3, adata.n_obs - 1)), use_rep="X_pca", random_state=seed)
    else:
        sc.pp.neighbors(niche_ad, n_neighbors=min(15, max(3, adata.n_obs - 1)), use_rep="X", random_state=seed)
else:
    expr = adata.layers["lognorm"] if "lognorm" in adata.layers else adata.X
    if "highly_variable" in adata.var.columns and int(adata.var["highly_variable"].sum()) >= 10:
        hvg_mask = adata.var["highly_variable"].to_numpy()
        expr_sub = expr[:, hvg_mask]
    else:
        expr_sub = expr
    agg_expr = W @ expr_sub
    if sp.issparse(agg_expr):
        agg_expr = agg_expr.toarray()
    agg_expr = np.asarray(agg_expr, dtype=float)
    niche_ad = sc.AnnData(X=agg_expr, obs=adata.obs.copy())
    n_pcs_niche = min(int(n_pcs), max(2, agg_expr.shape[1] - 1), max(2, adata.n_obs - 1))
    sc.pp.scale(niche_ad, max_value=10)
    sc.pp.pca(niche_ad, n_comps=n_pcs_niche, random_state=seed)
    adata.obsm["X_niche"] = niche_ad.obsm["X_pca"].copy()
    sc.pp.neighbors(niche_ad, n_neighbors=min(15, max(3, adata.n_obs - 1)), use_rep="X_pca", random_state=seed)
    comp_source = "lognorm_smoothed"

sc.tl.leiden(
    niche_ad,
    resolution=float(niche_resolution),
    key_added=_niche_col,
    random_state=seed,
    flavor="igraph",
    n_iterations=2,
    directed=False,
)
adata.obs[_niche_col] = pd.Categorical([f"niche_{c}" for c in niche_ad.obs[_niche_col].astype(str)])
analysis_steps.append("niche")

# Summarize niche sizes and constituent group_by composition.
niche_counts = adata.obs[_niche_col].value_counts().sort_index()
niche_composition = {}
if group_by in adata.obs.columns:
    ct = pd.crosstab(adata.obs[_niche_col], adata.obs[group_by].astype(str), normalize="index")
    for n_name, row in ct.iterrows():
        top_members = row.sort_values(ascending=False).head(5)
        niche_composition[str(n_name)] = {str(k): round(float(v), 4) for k, v in top_members.items() if v > 0}
else:
    ct = None

# Cross-condition / stage niche dynamics + replicate-aware propeller DA.
condition_dynamics = None
diff_abundance = None
if group_column and group_column in adata.obs.columns:
    conds = sorted_levels(adata.obs[group_column].astype(str))
    if len(conds) >= 2:
        dyn_ct = pd.crosstab(adata.obs[group_column].astype(str), adata.obs[_niche_col], normalize="index")
        dyn_ct = dyn_ct.loc[[c for c in conds if c in dyn_ct.index]]
        shifts = {}
        for col in dyn_ct.columns:
            vals = dyn_ct[col]
            shifts[str(col)] = {
                "by_condition": {str(c): round(float(vals.loc[c]), 4) for c in dyn_ct.index},
                "range": round(float(vals.max() - vals.min()), 4),
            }

        _samp_col = sample_column if ("sample_column" in globals() and sample_column and sample_column in adata.obs.columns) else None
        if _samp_col:
            from scipy import special as _sp_spec
            from scipy import stats as _sp_stats

            _df_rep = adata.obs[[_samp_col, group_column, _niche_col]].dropna().copy()
            _df_rep["_s"] = _df_rep[_samp_col].astype(str)
            _df_rep["_g"] = _df_rep[group_column].astype(str)
            _df_rep["_n"] = _df_rep[_niche_col].astype(str)
            _df_rep["_unit"] = _df_rep["_s"] + "|" + _df_rep["_g"]
            _u_grp = _df_rep.groupby("_unit")["_g"].first()
            _rep_per_cond = {str(c): int((_u_grp == c).sum()) for c in conds}
            if min(_rep_per_cond.values()) >= 2:
                _units = sorted(_u_grp.index.tolist(), key=lambda u: (conds.index(_u_grp.loc[u]), u))
                _niches = sorted_levels(adata.obs[_niche_col].astype(str))
                _cnt_tab = pd.crosstab(_df_rep["_unit"], _df_rep["_n"]).reindex(index=_units, columns=_niches, fill_value=0)
                _cnt_m = _cnt_tab.to_numpy(dtype=float)
                _tot = _cnt_m.sum(axis=1, keepdims=True)
                _prop_m = _cnt_m / np.maximum(_tot, 1.0)
                _Y = np.log((_cnt_m + 0.5) / np.maximum(_tot - _cnt_m + 0.5, 0.5))
                _ug = np.array([_u_grp.loc[u] for u in _units])
                _df_r = len(_units) - len(conds)
                _gmeans = np.zeros((len(conds), len(_niches)), dtype=float)
                _s2 = np.zeros(len(_niches), dtype=float)
                for _gi, _c in enumerate(conds):
                    _mk = _ug == _c
                    _gmeans[_gi] = _Y[_mk].mean(axis=0)
                    _s2 += np.sum((_Y[_mk] - _gmeans[_gi]) ** 2, axis=0)
                _s2 /= max(1, _df_r)
                _pos = np.isfinite(_s2) & (_s2 > 1e-12)
                if _pos.sum() >= 3 and _df_r > 0:
                    _z = np.log(_s2[_pos])
                    _ev = float(np.var(_z, ddof=1)) - float(_sp_spec.polygamma(1, 0.5 * _df_r))
                    if _ev <= 0.02:
                        _d0, _s0 = 1e6, float(np.exp(np.mean(_z) - _sp_spec.digamma(0.5 * _df_r) + np.log(0.5 * _df_r)))
                        _s2_mod = np.full_like(_s2, _s0)
                    else:
                        _lo, _hi = 0.05, 500.0
                        for _ in range(50):
                            _mid = 0.5 * (_lo + _hi)
                            if float(_sp_spec.polygamma(1, 0.5 * _mid)) > _ev:
                                _lo = _mid
                            else:
                                _hi = _mid
                        _d0 = 0.5 * (_lo + _hi)
                        _s0 = float(np.exp(np.mean(_z) - (_sp_spec.digamma(0.5 * _df_r) - np.log(0.5 * _df_r)) + (_sp_spec.digamma(0.5 * _d0) - np.log(0.5 * _d0))))
                        _s2_mod = (_d0 * _s0 + _df_r * _s2) / (_d0 + _df_r)
                else:
                    _d0, _s2_mod = 0.0, np.where(_s2 > 1e-12, _s2, 1e-6)
                _df_tot = _df_r + (_d0 if np.isfinite(_d0) and _d0 < 1e5 else 0.0)
                _da_rows, _da_p = [], []
                for _ni, _nm in enumerate(_niches):
                    if len(conds) == 2:
                        _n0, _n1 = int((_ug == conds[0]).sum()), int((_ug == conds[1]).sum())
                        _se = float(np.sqrt(_s2_mod[_ni] * (1.0 / _n0 + 1.0 / _n1)))
                        _tstat = float((_gmeans[1, _ni] - _gmeans[0, _ni]) / max(_se, 1e-12))
                        _pv = float(2.0 * _sp_stats.t.sf(abs(_tstat), df=max(1.0, _df_tot)))
                        _p0 = float(_prop_m[_ug == conds[0], _ni].mean())
                        _p1 = float(_prop_m[_ug == conds[1], _ni].mean())
                        _row = {"niche": _nm, f"mean_prop_{conds[0]}": round(_p0, 5), f"mean_prop_{conds[1]}": round(_p1, 5),
                                "log2_fold_prop": round(float(np.log2((_p1 + 1e-4) / (_p0 + 1e-4))), 4),
                                "t_moderated": round(_tstat, 4), "pvalue": _pv}
                    else:
                        _gm = float(_Y[:, _ni].mean())
                        _ssb = sum(int((_ug == _c).sum()) * (_gmeans[_gi, _ni] - _gm) ** 2 for _gi, _c in enumerate(conds))
                        _fstat = float((_ssb / max(1, len(conds) - 1)) / max(_s2_mod[_ni], 1e-12))
                        _pv = float(_sp_stats.f.sf(_fstat, dfn=len(conds) - 1, dfd=max(1.0, _df_tot)))
                        _row = {"niche": _nm, "f_moderated": round(_fstat, 4), "pvalue": _pv}
                        for _gi, _c in enumerate(conds):
                            _row[f"mean_prop_{_c}"] = round(float(_prop_m[_ug == _c, _ni].mean()), 5)
                    _da_p.append(_pv)
                    _da_rows.append(_row)
                _ord = np.argsort(_da_p)
                _rk = np.asarray(_da_p)[_ord] * len(_da_p) / np.arange(1, len(_da_p) + 1)
                _rk = np.minimum.accumulate(_rk[::-1])[::-1]
                _fdrs = np.empty(len(_da_p))
                _fdrs[_ord] = np.clip(_rk, 0.0, 1.0)
                for _r, _q in zip(_da_rows, _fdrs):
                    _r["fdr"] = float(_q)
                    _r["significant"] = bool(_q < 0.05)
                _da_df = pd.DataFrame(_da_rows).sort_values("pvalue").reset_index(drop=True)
                _da_out = niche_da_output if ("niche_da_output" in globals() and niche_da_output) else "niche/niche_differential_abundance.tsv"
                os.makedirs(os.path.dirname(os.path.abspath(_da_out)), exist_ok=True)
                _da_df.to_csv(_da_out, sep="\t", index=False)

                _fig_r, _ax_r = plt.subplots(figsize=(max(5.5, 0.9 * len(_niches) + 2.0), 4.2))
                _offs = np.linspace(-0.2, 0.2, len(conds))
                _cols_c = plt.cm.Set2(np.linspace(0, 1, max(3, len(conds))))
                for _gi, _c in enumerate(conds):
                    _mk = _ug == _c
                    for _ni, _nm in enumerate(_niches):
                        _vals_r = _prop_m[_mk, _ni]
                        _ax_r.scatter(np.full(len(_vals_r), _ni + _offs[_gi]), _vals_r, color=_cols_c[_gi],
                                      s=40, edgecolor="black", linewidth=0.4, label=_c if _ni == 0 else None)
                _ax_r.set_xticks(np.arange(len(_niches)))
                _ax_r.set_xticklabels(_niches, rotation=25, ha="right", fontsize=8)
                _ax_r.set_ylabel("Niche fraction per sample")
                _ax_r.set_title(f"Replicate niche proportions ({_samp_col} by {group_column})")
                _ax_r.legend(frameon=False, fontsize=8)
                show_plot(_fig_r, "niche-replicate-proportions")

                diff_abundance = {
                    "method": "propeller_logit_eb",
                    "sample_column": _samp_col,
                    "replicates_per_condition": _rep_per_cond,
                    "n_significant": int(_da_df["significant"].sum()),
                    "table": _da_out,
                    "top_niches": _da_df.head(10).to_dict(orient="records"),
                }
            else:
                diff_abundance = {"skipped": f"fewer than 2 biological replicates per condition ({_rep_per_cond})", "sample_column": _samp_col}
        else:
            diff_abundance = {"skipped": "sample_column missing or not in obs"}

        condition_dynamics = {
            "group_column": group_column,
            "conditions": [str(c) for c in dyn_ct.index],
            "niche_proportions": shifts,
            "differential_abundance": diff_abundance,
        }
        fig, ax = plt.subplots(figsize=(max(4.5, len(dyn_ct.index) * 1.4), 4.0))
        dyn_ct.plot(kind="bar", stacked=True, ax=ax, colormap="tab20")
        ax.set_ylabel("Niche proportion")
        ax.set_xlabel(group_column)
        ax.set_title(f"Tissue niche dynamics across {group_column}")
        ax.legend(title=_niche_col, bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False)
        show_plot(fig, "niche-condition-dynamics")

niche_results = {
    "niche_column": _niche_col,
    "mode": _niche_mode,
    "source": comp_source,
    "hops": _hops,
    "resolution": float(niche_resolution),
    "n_niches": int(len(niche_counts)),
    "niche_sizes": {str(k): int(v) for k, v in niche_counts.items()},
    "composition": niche_composition,
    "condition_dynamics": condition_dynamics,
    "differential_abundance": diff_abundance,
}
adata.uns["niche_summary"] = {
    "niche_column": _niche_col,
    "mode": _niche_mode,
    "hops": _hops,
    "resolution": float(niche_resolution),
}

print(f"niche ({_niche_mode}, hops={_hops}, res={niche_resolution}): {len(niche_counts)} niches")
for k, v in niche_counts.items():
    print(f"  {k}: {int(v)} units")

# Spatial niche map.
coords = np.asarray(adata.obsm[coord_key])
fig, ax = plt.subplots(figsize=(5.5, 5.0))
niche_cats = list(adata.obs[_niche_col].cat.categories)
palette = plt.cm.tab20(np.linspace(0, 1, max(1, len(niche_cats))))
for idx, cat in enumerate(niche_cats):
    mask = (adata.obs[_niche_col] == cat).to_numpy()
    ax.scatter(coords[mask, 0], coords[mask, 1], s=14, color=palette[idx], label=str(cat), alpha=0.9)
ax.invert_yaxis()
ax.set_aspect("equal", adjustable="datalim")
ax.set_title(f"Spatial niches ({_niche_col})")
ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False, markerscale=1.4)
show_plot(fig, "niche-spatial")

# Niche composition heatmap.
if ct is not None and ct.shape[0] >= 1 and ct.shape[1] >= 2:
    fig, ax = plt.subplots(figsize=(max(4.5, ct.shape[1] * 0.7), max(3.5, ct.shape[0] * 0.5)))
    sns.heatmap(ct, annot=True, fmt=".2f", cmap="YlGnBu", ax=ax, cbar_kws={"label": "Proportion"})
    ax.set_title(f"Niche composition by {group_by}")
    show_plot(fig, "niche-composition")
