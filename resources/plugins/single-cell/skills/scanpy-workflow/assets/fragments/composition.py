# Differential cell-type composition across biological replicates (propeller-style,
# Phipson et al. 2022). Never pool cells from one donor into a naive chi-squared /
# Fisher test across cells (pseudoreplication): replicate samples are the experimental
# unit. Proportions per sample undergo logit or arcsin-sqrt transformation followed by
# Empirical Bayes moderated variance squeezing and BH FDR across cell types.
import matplotlib.pyplot as plt
from scipy import special as scipy_special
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


def _squeeze_var(s2, df_res):
    """Empirical Bayes variance moderation (Smyth 2004 / limma squeezeVar)."""
    s2 = np.asarray(s2, dtype=np.float64)
    pos = np.isfinite(s2) & (s2 > 1e-12)
    if pos.sum() < 3 or df_res <= 0:
        return s2.copy(), 0.0, float(np.median(s2[pos])) if pos.any() else 1e-6
    z = np.log(s2[pos])
    e_var = float(np.var(z, ddof=1)) - float(scipy_special.polygamma(1, 0.5 * df_res))
    if e_var <= 0.02:
        d0 = 1e6
        s0_sq = float(np.exp(np.mean(z) - scipy_special.digamma(0.5 * df_res) + np.log(0.5 * df_res)))
        return np.full_like(s2, s0_sq), d0, s0_sq
    # Solve trigamma(d0/2) = e_var with simple bisection
    lo, hi = 0.05, 500.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if float(scipy_special.polygamma(1, 0.5 * mid)) > e_var:
            lo = mid
        else:
            hi = mid
    d0 = 0.5 * (lo + hi)
    s0_sq = float(
        np.exp(
            np.mean(z)
            - (scipy_special.digamma(0.5 * df_res) - np.log(0.5 * df_res))
            + (scipy_special.digamma(0.5 * d0) - np.log(0.5 * d0))
        )
    )
    s2_mod = (d0 * s0_sq + df_res * s2) / (d0 + df_res)
    return s2_mod, float(d0), float(s0_sq)


_cluster_col = cluster_column if ("cluster_column" in globals() and cluster_column) else group_by
_missing_cols = [c for c in (sample_column, group_column, _cluster_col) if not c or c not in adata.obs.columns]
if _missing_cols:
    _msg = f"composition skipped: missing obs column(s) {_missing_cols}; available: {list(adata.obs.columns)}"
    info(_msg)
    analysis_notes.append(_msg)
    comp_info = {"skipped": _msg, "cluster_column": _cluster_col}
else:
    _meta = adata.obs[[sample_column, group_column, _cluster_col]].dropna().copy()
    _meta[sample_column] = _meta[sample_column].astype(str)
    _meta[group_column] = _meta[group_column].astype(str)
    _meta[_cluster_col] = _meta[_cluster_col].astype(str)

    # One biological replicate unit per sample x group
    _meta["_unit"] = _meta[sample_column] + "|" + _meta[group_column]
    _unit_map = _meta.groupby("_unit")[group_column].first()
    _unit_sizes = _meta["_unit"].value_counts()
    _keep_units = _unit_sizes[_unit_sizes >= max(1, int(min_cells))].index.tolist()
    _meta = _meta[_meta["_unit"].isin(_keep_units)]

    _grp_series = _unit_map.loc[_keep_units]
    _grp_counts = _grp_series.value_counts().to_dict()
    if comp_case and comp_control:
        _levels = [comp_control, comp_case]
        if any(lv not in _grp_counts for lv in _levels):
            raise ValueError(f"comp_case/comp_control ({comp_case}/{comp_control}) missing in {group_column}: {list(_grp_counts)}")
        _keep_units = [u for u in _keep_units if _unit_map.loc[u] in set(_levels)]
        _meta = _meta[_meta["_unit"].isin(_keep_units)]
    else:
        _levels = sorted_levels(_grp_counts.keys())

    _rep_per_grp = {lv: sum(1 for u in _keep_units if _unit_map.loc[u] == lv) for lv in _levels}
    if len(_levels) < 2 or min(_rep_per_grp.values()) < 2:
        _msg = (
            f"composition requires >=2 biological replicates in >=2 conditions; "
            f"observed replicates per group: {_rep_per_grp}"
        )
        info(_msg)
        analysis_notes.append(_msg)
        comp_info = {"skipped": _msg, "replicates_per_group": _rep_per_grp}
    else:
        _clusters = sorted_levels(_meta[_cluster_col].unique())
        _units_sorted = sorted(_keep_units, key=lambda u: (_levels.index(_unit_map.loc[u]), u))
        _counts_tab = (
            pd.crosstab(_meta["_unit"], _meta[_cluster_col])
            .reindex(index=_units_sorted, columns=_clusters, fill_value=0)
        )
        _totals = _counts_tab.sum(axis=1).to_numpy(dtype=np.float64)[:, None]
        _props = _counts_tab.to_numpy(dtype=np.float64) / np.maximum(_totals, 1.0)
        _props_df = pd.DataFrame(_props, index=_units_sorted, columns=_clusters)
        _props_df.insert(0, "total_cells", _totals.ravel().astype(int))
        _props_df.insert(0, group_column, [_unit_map.loc[u] for u in _units_sorted])
        _props_df.insert(0, sample_column, [u.split("|", 1)[0] for u in _units_sorted])

        if comp_transform == "asin":
            _Y = np.arcsin(np.sqrt(np.clip(_props, 0.0, 1.0)))
        else:  # logit (propeller default with 0.5 continuity correction)
            _c = _counts_tab.to_numpy(dtype=np.float64)
            _Y = np.log((_c + 0.5) / np.maximum(_totals - _c + 0.5, 0.5))

        _u_groups = np.array([_unit_map.loc[u] for u in _units_sorted])
        _n_samp = len(_units_sorted)
        _k_grp = len(_levels)
        _df_res = _n_samp - _k_grp

        _s2_vec = np.zeros(len(_clusters), dtype=np.float64)
        _group_means = np.zeros((_k_grp, len(_clusters)), dtype=np.float64)
        for gi, lv in enumerate(_levels):
            _mk = _u_groups == lv
            _group_means[gi] = _Y[_mk].mean(axis=0)
            _s2_vec += np.sum((_Y[_mk] - _group_means[gi]) ** 2, axis=0)
        _s2_vec /= max(1, _df_res)
        _s2_mod, _d0, _s0_sq = _squeeze_var(_s2_vec, _df_res)
        _df_tot = _df_res + (_d0 if np.isfinite(_d0) and _d0 < 1e5 else 0.0)

        _rows = []
        _pvals = []
        for ci, cname in enumerate(_clusters):
            if _k_grp == 2:
                _n0 = int((_u_groups == _levels[0]).sum())
                _n1 = int((_u_groups == _levels[1]).sum())
                _se_mod = float(np.sqrt(_s2_mod[ci] * (1.0 / _n0 + 1.0 / _n1)))
                _t_stat = float((_group_means[1, ci] - _group_means[0, ci]) / max(_se_mod, 1e-12))
                _pval = float(2.0 * scipy_stats.t.sf(abs(_t_stat), df=max(1.0, _df_tot)))
                _p_ctrl = float(_props[_u_groups == _levels[0], ci].mean())
                _p_case = float(_props[_u_groups == _levels[1], ci].mean())
                _log2fc = float(np.log2((_p_case + 1e-4) / (_p_ctrl + 1e-4)))
                _row = {
                    "cell_type": cname,
                    f"mean_prop_{_levels[0]}": round(_p_ctrl, 5),
                    f"mean_prop_{_levels[1]}": round(_p_case, 5),
                    "log2_fold_prop": round(_log2fc, 4),
                    "t_moderated": round(_t_stat, 4),
                    "pvalue": _pval,
                }
            else:
                _grand_m = float(_Y[:, ci].mean())
                _ss_between = sum(
                    int((_u_groups == lv).sum()) * (_group_means[gi, ci] - _grand_m) ** 2
                    for gi, lv in enumerate(_levels)
                )
                _ms_between = _ss_between / max(1, _k_grp - 1)
                _f_stat = float(_ms_between / max(_s2_mod[ci], 1e-12))
                _pval = float(scipy_stats.f.sf(_f_stat, dfn=_k_grp - 1, dfd=max(1.0, _df_tot)))
                _row = {"cell_type": cname, "f_moderated": round(_f_stat, 4), "pvalue": _pval}
                for gi, lv in enumerate(_levels):
                    _row[f"mean_prop_{lv}"] = round(float(_props[_u_groups == lv, ci].mean()), 5)
            _pvals.append(_pval)
            _rows.append(_row)

        _fdrs = _bh_adjust(_pvals)
        for _r, _q in zip(_rows, _fdrs):
            _r["fdr"] = float(_q)
            _r["significant"] = bool(_q < 0.05)

        _stats_df = pd.DataFrame(_rows).sort_values("pvalue").reset_index(drop=True)
        _comp_dir = os.path.dirname(os.path.abspath(comp_output))
        if _comp_dir:
            os.makedirs(_comp_dir, exist_ok=True)
        _props_path = os.path.join(_comp_dir or ".", "composition_proportions.tsv")
        _props_df.round(5).to_csv(_props_path, sep="\t", index=False)
        _stats_df.to_csv(comp_output, sep="\t", index=False)

        # Stacked composition barplot per replicate
        _fig, _ax = plt.subplots(figsize=(max(6.0, 0.55 * len(_units_sorted) + 2.5), 4.6))
        _cmap = plt.cm.tab20(np.linspace(0, 1, max(2, len(_clusters))))
        _bottom = np.zeros(len(_units_sorted))
        _x = np.arange(len(_units_sorted))
        for ci, cname in enumerate(_clusters):
            _ax.bar(_x, _props[:, ci], bottom=_bottom, color=_cmap[ci], label=cname, edgecolor="white", linewidth=0.4)
            _bottom += _props[:, ci]
        _ax.set_xticks(_x)
        _ax.set_xticklabels([f"{_props_df.iloc[i][sample_column]} ({_u_groups[i]})" for i in range(len(_units_sorted))],
                            rotation=35, ha="right", fontsize=8)
        _ax.set_ylabel("Cell fraction")
        _ax.set_title(f"Cell-type composition by {sample_column} ({comp_transform})")
        _ax.legend(bbox_to_anchor=(1.02, 1.0), loc="upper left", fontsize=8, frameon=False)
        _fig.tight_layout()
        show_plot(_ax, "composition-stacked-bar")

        # Replicate boxplot for top clusters
        _show_c = _stats_df["cell_type"].head(min(8, len(_clusters))).tolist()
        _fig2, _ax2 = plt.subplots(figsize=(max(6.5, 1.0 * len(_show_c) + 2.0), 4.4))
        _offsets = np.linspace(-0.22, 0.22, len(_levels))
        _gcols = plt.cm.Set2(np.linspace(0, 1, max(3, len(_levels))))
        for gi, lv in enumerate(_levels):
            _mk = _u_groups == lv
            for xi, cname in enumerate(_show_c):
                _ci = _clusters.index(cname)
                _vals = _props[_mk, _ci]
                _jitter = xi + _offsets[gi] + np.linspace(-0.04, 0.04, len(_vals))
                _ax2.scatter(_jitter, _vals, color=_gcols[gi], s=36, edgecolor="black", linewidth=0.4,
                             label=lv if xi == 0 else None)
                _ax2.hlines(float(np.mean(_vals)), xi + _offsets[gi] - 0.1, xi + _offsets[gi] + 0.1,
                            color="black", linewidth=1.5)
        _ax2.set_xticks(np.arange(len(_show_c)))
        _ax2.set_xticklabels(_show_c, rotation=25, ha="right", fontsize=8)
        _ax2.set_ylabel("Proportion per sample")
        _ax2.set_title("Replicate cell-type proportions (top contrasts)")
        _ax2.legend(frameon=False, fontsize=8)
        _fig2.tight_layout()
        show_plot(_ax2, "composition-replicates")

        analysis_steps.append("composition")
        comp_info = {
            "transform": comp_transform,
            "sample_column": sample_column,
            "group_column": group_column,
            "cluster_column": _cluster_col,
            "groups": _levels,
            "replicates_per_group": _rep_per_grp,
            "n_cell_types": len(_clusters),
            "n_significant": int(_stats_df["significant"].sum()),
            "top_results": _stats_df.head(10).to_dict(orient="records"),
            "tables": [_props_path, comp_output],
        }
        print(f"composition ({comp_transform}, {len(_clusters)} cell types across {len(_units_sorted)} samples)")
