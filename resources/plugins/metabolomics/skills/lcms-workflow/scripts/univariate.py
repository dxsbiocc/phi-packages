#!/usr/bin/env python3
"""mb_univariate: per-feature group, paired, and covariate-adjusted tests + BH FDR + volcano plot."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

from _common import emit, fail, read_matrix, read_tsv, setup_matplotlib, write_artifact

SKILL = "lcms-workflow"


def parse_covariates(raw):
    if not raw:
        return []
    items = raw if isinstance(raw, list) else [raw]
    out = []
    for item in items:
        for tok in str(item).split(","):
            t = tok.strip()
            if t and t not in out:
                out.append(t)
    return out


def build_ols_design(md_sub, group_col, case, control, covariates, paired_col):
    is_case = (md_sub[group_col].astype(str) == case).to_numpy(dtype=float)
    parts = [np.ones(len(md_sub), dtype=float), is_case]
    names = ["intercept", f"{group_col}[{case}]"]
    for cov in covariates:
        if cov not in md_sub.columns:
            fail(f"covariate not in metadata: {cov}")
        s = md_sub[cov]
        num = pd.to_numeric(s, errors="coerce")
        if num.notna().all():
            vals = num.to_numpy(dtype=float)
            if np.std(vals) > 1e-12:
                parts.append(vals - np.mean(vals))
                names.append(cov)
            continue
        if s.isna().any():
            fail(f"covariate '{cov}' contains missing values")
        cats = s.astype(str).str.strip()
        lvls = sorted(cats.unique())
        for lvl in lvls[1:]:
            parts.append((cats == lvl).to_numpy(dtype=float))
            names.append(f"{cov}[{lvl}]")
    if paired_col:
        subjs = md_sub[paired_col].astype(str).str.strip()
        for subj in sorted(subjs.unique())[1:]:
            parts.append((subjs == subj).to_numpy(dtype=float))
            names.append(f"{paired_col}[{subj}]")
    D = np.column_stack(parts)
    if np.linalg.matrix_rank(D) < D.shape[1]:
        fail(f"OLS design matrix is rank-deficient (collinear covariates/pairs): {names}")
    if D.shape[0] <= D.shape[1]:
        fail(f"insufficient samples ({D.shape[0]}) for {D.shape[1]} OLS parameters")
    return D, names


def bh_fdr(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(ranked, 0, 1)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--group_col", default="group")
    ap.add_argument("--case")
    ap.add_argument("--control")
    ap.add_argument("--test", choices=["welch", "wilcoxon", "kruskal", "ols"],
                    default="wilcoxon")
    ap.add_argument("--paired_col", default=None)
    ap.add_argument("--covariates", action="append", default=None)
    ap.add_argument("--logged", action="store_true")
    ap.add_argument("--output_dir", required=True)
    ap.add_argument("--fdr", type=float, default=0.05)
    ap.add_argument("--fc_threshold", type=float, default=1.0)
    args = ap.parse_args()

    meta, X = read_matrix(args.input)
    md = read_tsv(args.metadata)
    md = md.set_index(md.columns[0])
    md.index = md.index.astype(str)
    if args.group_col not in md.columns:
        fail(f"group column not in metadata: {args.group_col}")
    missing = [c for c in X.columns if str(c) not in md.index]
    if missing:
        fail(f"samples missing from metadata: {missing}")
    labels = pd.Series([str(md.loc[str(c), args.group_col]) for c in X.columns],
                       index=X.columns)
    covariates = parse_covariates(args.covariates)
    eff_test = args.test
    if covariates:
        if eff_test == "kruskal":
            fail("--covariates cannot be combined with --test kruskal")
        eff_test = "ols"

    two_group = eff_test in ("welch", "wilcoxon", "ols")
    if two_group:
        if not args.case or not args.control:
            fail(f"test={eff_test} requires --case and --control")
        if args.case == args.control:
            fail("case and control must differ")
        keep = labels.isin([args.case, args.control])
        if not keep.any():
            fail("no samples belong to the case/control groups")
        X = X.loc[:, keep]
        labels = labels[keep]
    levels = sorted(labels.unique())
    if len(levels) < 2:
        fail("need at least two groups")

    n_pairs = 0
    paired_case_cols, paired_ctrl_cols = [], []
    if args.paired_col:
        if not two_group:
            fail("--paired_col requires a two-group test (welch, wilcoxon, or ols)")
        if args.paired_col not in md.columns:
            fail(f"paired_col not in metadata: {args.paired_col}")
        md_sub = md.loc[[str(c) for c in X.columns]].copy()
        md_sub["_sample_col"] = list(X.columns)
        md_sub["_subj"] = md_sub[args.paired_col].astype(str).str.strip()
        keep_samples = []
        for _, grp in md_sub.groupby("_subj"):
            c_rows = grp[grp[args.group_col].astype(str) == args.case]
            t_rows = grp[grp[args.group_col].astype(str) == args.control]
            if not c_rows.empty and not t_rows.empty:
                paired_case_cols.append(c_rows["_sample_col"].iloc[0])
                paired_ctrl_cols.append(t_rows["_sample_col"].iloc[0])
                keep_samples.extend(list(grp["_sample_col"]))
        if len(paired_case_cols) < 2:
            fail(f"paired_col '{args.paired_col}' has fewer than 2 complete {args.case}/{args.control} pairs")
        n_pairs = len(paired_case_cols)
        if eff_test == "ols":
            X = X.loc[:, keep_samples]
            labels = labels.loc[keep_samples]

    ols_design = None
    if eff_test == "ols":
        md_aligned = md.loc[[str(c) for c in X.columns]].copy()
        ols_design, _ = build_ols_design(md_aligned, args.group_col, args.case, args.control, covariates, args.paired_col)

    rows = []
    for feat in X.index:
        vals = X.loc[feat]
        groups = [vals[labels == lev].dropna().to_numpy(dtype=float) for lev in levels]
        if any(len(g) < 2 for g in groups):
            rows.append({"feature": feat, "statistic": np.nan, "pvalue": np.nan,
                         "note": "fewer than 2 observed values in a group"})
            continue
        if eff_test == "ols":
            y_all = vals.to_numpy(dtype=float)
            obs = np.isfinite(y_all)
            if int(obs.sum()) <= ols_design.shape[1]:
                rows.append({"feature": feat, "statistic": np.nan, "pvalue": np.nan,
                             "note": "insufficient observed samples for OLS design"})
                continue
            Di = ols_design[obs]
            if np.linalg.matrix_rank(Di) < Di.shape[1]:
                rows.append({"feature": feat, "statistic": np.nan, "pvalue": np.nan,
                             "note": "rank-deficient design after dropping missing values"})
                continue
            yi = y_all[obs]
            XtX_inv = np.linalg.inv(Di.T @ Di)
            beta = XtX_inv @ (Di.T @ yi)
            resid = yi - Di @ beta
            df_res = float(obs.sum() - Di.shape[1])
            s2 = float(np.sum(resid ** 2) / df_res)
            se = float(np.sqrt(max(s2 * XtX_inv[1, 1], 0.0)))
            if se <= 1e-12:
                stat, p = 0.0, 1.0
            else:
                stat = float(beta[1] / se)
                p = float(2.0 * stats.t.sf(abs(stat), df=df_res))
            case = vals[labels == args.case].dropna().to_numpy(dtype=float)
            control = vals[labels == args.control].dropna().to_numpy(dtype=float)
            mc, m0 = float(np.mean(case)), float(np.mean(control))
            if args.logged:
                log2fc = float(beta[1])
                fc = 2.0 ** log2fc
            elif m0 > 0:
                fc = mc / m0
                log2fc = float(np.log2(fc)) if fc > 0 else np.nan
            else:
                fc, log2fc = 1.0, 0.0
            rows.append({"feature": feat, "statistic": float(stat),
                         "pvalue": float(p), "mean_case": mc, "mean_control": m0,
                         "fold_change": float(fc), "log2_fold_change": float(log2fc)})
        elif two_group and args.paired_col:
            ca = vals.loc[paired_case_cols].to_numpy(dtype=float)
            co = vals.loc[paired_ctrl_cols].to_numpy(dtype=float)
            ok_p = np.isfinite(ca) & np.isfinite(co)
            if int(ok_p.sum()) < 2:
                rows.append({"feature": feat, "statistic": np.nan, "pvalue": np.nan,
                             "note": "fewer than 2 complete pairs"})
                continue
            ca, co = ca[ok_p], co[ok_p]
            if np.allclose(ca - co, 0.0):
                stat, p = 0.0, 1.0
            elif eff_test == "welch":
                stat, p = stats.ttest_rel(ca, co)
            else:
                stat, p = stats.wilcoxon(ca, co, alternative="two-sided")
            mc, m0 = float(np.mean(ca)), float(np.mean(co))
            if args.logged:
                log2fc = float(np.mean(ca - co))
                fc = 2.0 ** log2fc
            elif m0 > 0:
                fc = mc / m0
                log2fc = float(np.log2(fc)) if fc > 0 else np.nan
            elif mc > 0:
                fc, log2fc = np.inf, np.inf
            else:
                fc, log2fc = 1.0, 0.0
            rows.append({"feature": feat, "statistic": float(stat),
                         "pvalue": float(p), "mean_case": mc, "mean_control": m0,
                         "fold_change": float(fc), "log2_fold_change": float(log2fc)})
        elif two_group:
            case = vals[labels == args.case].dropna().to_numpy(dtype=float)
            control = vals[labels == args.control].dropna().to_numpy(dtype=float)
            if np.all(case == case[0]) and np.all(control == control[0]):
                stat, p = 0.0, 1.0
            elif eff_test == "welch":
                stat, p = stats.ttest_ind(case, control, equal_var=False)
            else:
                stat, p = stats.mannwhitneyu(case, control, alternative="two-sided")
            mc, m0 = float(np.mean(case)), float(np.mean(control))
            if args.logged:
                log2fc = mc - m0
                fc = 2.0 ** log2fc
            elif m0 > 0:
                fc = mc / m0
                log2fc = float(np.log2(fc)) if fc > 0 else np.nan
            elif mc > 0:
                fc, log2fc = np.inf, np.inf
            else:
                fc, log2fc = 1.0, 0.0
            rows.append({"feature": feat, "statistic": float(stat),
                         "pvalue": float(p), "mean_case": mc, "mean_control": m0,
                         "fold_change": float(fc), "log2_fold_change": float(log2fc)})
        else:
            if all(np.all(g == g[0]) for g in groups):
                stat, p = 0.0, 1.0
            else:
                stat, p = stats.kruskal(*groups)
            row = {"feature": feat, "statistic": float(stat), "pvalue": float(p)}
            for lev, g in zip(levels, groups):
                row[f"mean_{lev}"] = float(np.mean(g))
            rows.append(row)

    table = pd.DataFrame(rows).set_index("feature")
    tested = table["pvalue"].notna()
    table["fdr"] = np.nan
    if tested.any():
        table.loc[tested, "fdr"] = bh_fdr(table.loc[tested, "pvalue"].to_numpy())
    if two_group:
        table["significant"] = (
            (table["fdr"] < args.fdr)
            & (table["log2_fold_change"].abs() >= args.fc_threshold))
    else:
        table["significant"] = table["fdr"] < args.fdr
    table = table.sort_values("pvalue", na_position="last")

    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    table_path = out / "univariate-table.tsv"
    table.to_csv(table_path, sep="\t")

    artifacts = [
        write_artifact(table_path, "mb_univariate", "Univariate test table",
                       skill=SKILL, inputs=[args.input, args.metadata],
                       parameters={"test": eff_test, "logged": args.logged,
                                   "paired_col": args.paired_col, "covariates": covariates,
                                   "fdr": args.fdr, "fc_threshold": args.fc_threshold},
                       shape=table.shape),
    ]
    fig_path = None
    if two_group:
        plt = setup_matplotlib()
        fig, ax = plt.subplots(figsize=(6, 5))
        x = table["log2_fold_change"].to_numpy(dtype=float)
        pv = table["pvalue"].to_numpy(dtype=float)
        with np.errstate(divide="ignore"):
            y = -np.log10(np.where(pv > 0, pv, np.nan))
        sig = table["significant"].to_numpy()
        ok = np.isfinite(x) & np.isfinite(y)
        ax.scatter(x[ok & ~sig], y[ok & ~sig], s=12, color="#9aa0a6", label="ns")
        ax.scatter(x[ok & sig], y[ok & sig], s=16, color="#d62728", label="significant")
        ax.axvline(args.fc_threshold, color="grey", ls="--", lw=0.8)
        ax.axvline(-args.fc_threshold, color="grey", ls="--", lw=0.8)
        ax.axhline(-np.log10(args.fdr), color="grey", ls=":", lw=0.8)
        ax.set_xlabel("log2 fold change")
        ax.set_ylabel("-log10 p")
        ax.set_title(f"{args.case} vs {args.control} ({eff_test})")
        ax.legend()
        fig.tight_layout()
        fig_path = out / "volcano.png"
        fig.savefig(fig_path, dpi=150)
        plt.close(fig)
        artifacts.append(
            write_artifact(fig_path, "mb_univariate", "Volcano plot",
                           skill=SKILL, inputs=[args.input, args.metadata],
                           parameters={"test": eff_test, "fdr": args.fdr,
                                       "fc_threshold": args.fc_threshold}))

    top = table.head(10)
    emit({
        "input": args.input,
        "test": eff_test,
        "case": args.case,
        "control": args.control,
        "paired_col": args.paired_col,
        "covariates": covariates,
        "n_pairs": n_pairs,
        "groups": {lev: int((labels == lev).sum()) for lev in levels},
        "logged": args.logged,
        "n_features": int(table.shape[0]),
        "n_tested": int(tested.sum()),
        "n_significant": int(table["significant"].sum()),
        "fdr_threshold": args.fdr,
        "fc_threshold": args.fc_threshold,
        "top": [{"feature": str(i),
                 "pvalue": None if pd.isna(r["pvalue"]) else float(r["pvalue"]),
                 "fdr": None if pd.isna(r["fdr"]) else float(r["fdr"]),
                 "log2_fold_change": (None if "log2_fold_change" not in r
                                      or pd.isna(r["log2_fold_change"])
                                      else float(r["log2_fold_change"]))}
                for i, r in top.iterrows()],
        "output_dir": str(out),
        "scientificContext": {
            str(table_path): {
                "valueSemantics": "de_stats",
            }
        },
        "artifacts": artifacts,
    })


if __name__ == "__main__":
    main()