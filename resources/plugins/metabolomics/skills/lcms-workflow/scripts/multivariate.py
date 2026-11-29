#!/usr/bin/env python3
"""mb_multivariate: PCA (SVD), PLS-DA (NIPALS), and OPLS-DA (2-group) with S-plot, VIP, and permutation Q2."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from _common import emit, fail, read_matrix, read_tsv, setup_matplotlib, write_artifact

SKILL = "lcms-workflow"


def opls_fit(X, y_centered, n_ortho=1):
    """Trygg & Wold (2002) NIPALS OPLS-DA for a single centered binary target."""
    Xw = X.copy()
    x_ss0 = float((X ** 2).sum())
    y_ss0 = float((y_centered ** 2).sum())
    ortho_weights = []
    ortho_loads = []
    ortho_scores = []

    wp = Xw.T @ y_centered
    nw = float(np.linalg.norm(wp))
    if nw < 1e-14:
        return None
    wp = wp / nw

    for _ in range(max(0, int(n_ortho))):
        t = Xw @ wp
        tt = float(t @ t)
        if tt < 1e-14:
            break
        p_load = Xw.T @ t / tt
        wo = p_load - float(wp @ p_load) * wp
        nwo = float(np.linalg.norm(wo))
        if nwo < 1e-12:
            break
        wo = wo / nwo
        to = Xw @ wo
        toto = float(to @ to)
        if toto < 1e-14:
            break
        po = Xw.T @ to / toto
        Xw = Xw - np.outer(to, po)
        ortho_weights.append(wo)
        ortho_loads.append(po)
        ortho_scores.append(to)
        wp = Xw.T @ y_centered
        nw = float(np.linalg.norm(wp))
        if nw < 1e-14:
            break
        wp = wp / nw

    tp = Xw @ wp
    tptp = float(tp @ tp)
    if tptp < 1e-14:
        return None
    pp = Xw.T @ tp / tptp
    qp = float(y_centered @ tp) / tptp
    x_pred_ss = float((np.outer(tp, pp) ** 2).sum())
    x_orth_ss = max(0.0, x_ss0 - float((Xw ** 2).sum()))
    y_res = y_centered - tp * qp
    r2x_pred = x_pred_ss / x_ss0 if x_ss0 > 0 else 0.0
    r2x_orth = x_orth_ss / x_ss0 if x_ss0 > 0 else 0.0
    r2y = 1.0 - float((y_res ** 2).sum()) / y_ss0 if y_ss0 > 0 else 0.0
    To = np.column_stack(ortho_scores) if ortho_scores else np.zeros((X.shape[0], 0))
    return {
        "tp": tp,
        "pp": pp,
        "wp": wp,
        "qp": qp,
        "To": To,
        "Wo": ortho_weights,
        "Po": ortho_loads,
        "r2x_pred": r2x_pred,
        "r2x_orth": r2x_orth,
        "r2y": r2y,
        "n_ortho_extracted": len(ortho_weights),
    }


def opls_predict(fit, X_new, y_mean):
    Xd = X_new.copy()
    for wo, po in zip(fit["Wo"], fit["Po"]):
        to = Xd @ wo
        Xd = Xd - np.outer(to, po)
    return (Xd @ fit["wp"]) * fit["qp"] + y_mean


def opls_q2_cv(A, y_bin, n_ortho, scaling, folds):
    y_mean_global = float(y_bin.mean())
    tss = float(((y_bin - y_mean_global) ** 2).sum())
    if tss <= 0:
        return None
    press = 0.0
    for fold in folds:
        te = np.array(fold)
        tr = np.array([i for i in range(len(y_bin)) if i not in set(fold)])
        if len(tr) < 3:
            continue
        Xtr, mean, s = scale_matrix(A[tr], scaling)
        ytr_mean = float(y_bin[tr].mean())
        fit = opls_fit(Xtr, y_bin[tr] - ytr_mean, n_ortho=n_ortho)
        if fit is None:
            return None
        Xte = (A[te] - mean) / s
        yhat = opls_predict(fit, Xte, ytr_mean)
        press += float(((y_bin[te] - yhat) ** 2).sum())
    return 1.0 - press / tss


def scale_matrix(A, how):
    mean = A.mean(axis=0)
    Ac = A - mean
    std = Ac.std(axis=0, ddof=1)
    if how == "uv":
        s = std
    elif how == "pareto":
        s = np.sqrt(std)
    else:
        s = np.ones_like(std)
    s = np.where(s > 0, s, 1.0)
    return Ac / s, mean, s


def nipals_pls(X, Y, a, tol=1e-10, max_iter=500):
    Xr = X.copy()
    Yr = Y.copy()
    n, p = Xr.shape
    g = Yr.shape[1]
    W = np.zeros((p, a))
    P = np.zeros((p, a))
    Q = np.zeros((g, a))
    T = np.zeros((n, a))
    k = 0
    for k in range(a):
        u = Yr[:, int(np.argmax(Yr.var(axis=0)))].copy()
        t_prev = None
        t = np.zeros(n)
        for _ in range(max_iter):
            w = Xr.T @ u
            nw = np.linalg.norm(w)
            if nw < 1e-14:
                break
            w = w / nw
            t = Xr @ w
            q = Yr.T @ t
            nq = np.linalg.norm(q)
            if nq < 1e-14:
                break
            q = q / nq
            u = Yr @ q
            if t_prev is not None and np.linalg.norm(t - t_prev) <= tol * max(np.linalg.norm(t), 1e-14):
                break
            t_prev = t.copy()
        tt = float(t @ t)
        if tt < 1e-14:
            break
        p_load = Xr.T @ t / tt
        q_load = Yr.T @ t / tt
        Xr = Xr - np.outer(t, p_load)
        Yr = Yr - np.outer(t, q_load)
        W[:, k] = w
        P[:, k] = p_load
        Q[:, k] = q_load
        T[:, k] = t
    else:
        k = a
    return W[:, :k], P[:, :k], Q[:, :k], T[:, :k]


def pls_fit(X, Y, a):
    W, P, Q, T = nipals_pls(X, Y, a)
    k = W.shape[1]
    y0 = Y
    yres = y0 - T @ Q.T
    ss_tot = float((y0 ** 2).sum())
    r2y = 1.0 - float((yres ** 2).sum()) / ss_tot if ss_tot > 0 else 0.0
    B = None
    if k:
        PtW = P.T @ W
        B = W @ np.linalg.solve(PtW, Q.T)
    return {"W": W, "P": P, "Q": Q, "T": T, "B": B, "r2y": r2y, "k": k}


def vip_scores(fit, p):
    W, Q, T = fit["W"], fit["Q"], fit["T"]
    k = W.shape[1]
    if k == 0:
        return np.zeros(p)
    s = (Q ** 2).sum(axis=0) * (T ** 2).sum(axis=0)
    wn = W / np.linalg.norm(W, axis=0)
    total = s.sum()
    if total <= 0:
        return np.zeros(p)
    return np.sqrt(p * ((wn ** 2) @ s) / total)


def one_hot(labels):
    levels = sorted(set(labels))
    Y = np.zeros((len(labels), len(levels)))
    for i, lab in enumerate(labels):
        Y[i, levels.index(lab)] = 1.0
    return Y, levels


def cv_folds(n, seed):
    rng = np.random.default_rng(seed)
    if n <= 50:
        return [[i] for i in range(n)]
    order = rng.permutation(n)
    return [order[j::7].tolist() for j in range(7)]


def q2_cv(A, labels, a, scaling, folds):
    Y, _ = one_hot(labels)
    y_mean_global = Y.mean(axis=0)
    tss = float(((Y - y_mean_global) ** 2).sum())
    press = 0.0
    for fold in folds:
        te = np.array(fold)
        tr = np.array([i for i in range(len(labels)) if i not in set(fold)])
        if len(tr) < 3:
            continue
        Xtr, mean, s = scale_matrix(A[tr], scaling)
        ytr_mean = Y[tr].mean(axis=0)
        fit = pls_fit(Xtr, Y[tr] - ytr_mean, a)
        if fit["B"] is None:
            return None
        Xte = (A[te] - mean) / s
        yhat = Xte @ fit["B"] + ytr_mean
        press += float(((Y[te] - yhat) ** 2).sum())
    if tss <= 0:
        return None
    return 1.0 - press / tss


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--group_col", default="group")
    ap.add_argument("--output_dir", required=True)
    ap.add_argument("--scaling", choices=["none", "uv", "pareto"], default="uv")
    ap.add_argument("--method", choices=["auto", "plsda", "oplsda", "both"], default="auto")
    ap.add_argument("--n_ortho", type=int, default=1)
    ap.add_argument("--n_components", type=int, default=2)
    ap.add_argument("--n_perm", type=int, default=99)
    ap.add_argument("--seed", type=int, default=12345)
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
    labels = [str(md.loc[str(c), args.group_col]) for c in X.columns]
    levels = sorted(set(labels))
    if len(levels) < 2:
        fail("need at least two groups for PLS-DA")
    A = X.T.to_numpy(dtype=float)
    if np.isnan(A).any():
        fail("matrix has missing values; run mb_preprocess first")
    n, p = A.shape
    a = max(1, min(args.n_components, n - 2, p))
    clamped = a != args.n_components

    As, mean, s = scale_matrix(A, args.scaling)
    U, sv, Vt = np.linalg.svd(As, full_matrices=False)
    pca_scores = U[:, :a] * sv[:a]
    evr = (sv ** 2) / (sv ** 2).sum()
    loadings = Vt[:a].T

    Y, _ = one_hot(labels)
    y_mean = Y.mean(axis=0)
    fit = pls_fit(As, Y - y_mean, a)
    pls_scores = fit["T"]
    vip = vip_scores(fit, p)
    r2y_cum = []
    for k in range(1, fit["k"] + 1):
        sub = pls_fit(As, Y - y_mean, k)
        r2y_cum.append(sub["r2y"])
    folds = cv_folds(n, args.seed)
    q2_cum = [q2_cv(A, labels, k, args.scaling, folds)
              for k in range(1, a + 1)]
    q2_obs = q2_cum[-1] if q2_cum else None

    perm = {"n_perm": 0}
    if args.n_perm > 0 and q2_obs is not None:
        rng = np.random.default_rng(args.seed)
        q2_null = []
        r2_null = []
        for _ in range(args.n_perm):
            yp = labels.copy()
            rng.shuffle(yp)
            Yp, _ = one_hot(yp)
            fp = pls_fit(As, Yp - Yp.mean(axis=0), a)
            r2_null.append(fp["r2y"])
            q2p = q2_cv(A, yp, a, args.scaling, folds)
            if q2p is not None:
                q2_null.append(q2p)
        perm = {
            "n_perm": args.n_perm,
            "q2_null_mean": float(np.mean(q2_null)) if q2_null else None,
            "r2y_null_mean": float(np.mean(r2_null)),
            "q2_p": (1 + sum(1 for v in q2_null if v >= q2_obs)) / (1 + len(q2_null)),
            "r2y_p": (1 + sum(1 for v in r2_null if v >= fit["r2y"])) / (1 + len(r2_null)),
        }

    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    samples = [str(c) for c in X.columns]
    group_series = pd.Series(labels, index=samples)

    eff_method = args.method
    if eff_method == "auto":
        eff_method = "both" if len(levels) == 2 else "plsda"
    if eff_method in ("oplsda", "both") and len(levels) != 2:
        fail(f"OPLS-DA requires exactly 2 groups; found {len(levels)} ({', '.join(levels)})")

    opls_summary = None
    opls_artifacts = []
    if eff_method in ("oplsda", "both"):
        y_bin = np.array([1.0 if lab == levels[1] else -1.0 for lab in labels], dtype=float)
        y_bin_mean = float(y_bin.mean())
        ofit = opls_fit(As, y_bin - y_bin_mean, n_ortho=args.n_ortho)
        if ofit is not None:
            oq2 = opls_q2_cv(A, y_bin, args.n_ortho, args.scaling, folds)
            operm = {"n_perm": 0}
            if args.n_perm > 0 and oq2 is not None:
                orng = np.random.default_rng(args.seed + 101)
                oq2_null = []
                or2_null = []
                for _ in range(args.n_perm):
                    yb_p = y_bin.copy()
                    orng.shuffle(yb_p)
                    f_p = opls_fit(As, yb_p - float(yb_p.mean()), n_ortho=args.n_ortho)
                    if f_p is not None:
                        or2_null.append(f_p["r2y"])
                    q_p = opls_q2_cv(A, yb_p, args.n_ortho, args.scaling, folds)
                    if q_p is not None:
                        oq2_null.append(q_p)
                operm = {
                    "n_perm": args.n_perm,
                    "q2_null_mean": float(np.mean(oq2_null)) if oq2_null else None,
                    "r2y_null_mean": float(np.mean(or2_null)) if or2_null else None,
                    "q2_p": (1 + sum(1 for v in oq2_null if v >= oq2)) / (1 + len(oq2_null)) if oq2_null else None,
                    "r2y_p": (1 + sum(1 for v in or2_null if v >= ofit["r2y"])) / (1 + len(or2_null)) if or2_null else None,
                }
            tp = ofit["tp"]
            tp_std = float(np.std(tp, ddof=1)) if len(tp) > 1 else 1.0
            tp_c = tp - tp.mean()
            As_c = As - As.mean(axis=0, keepdims=True)
            cov_p1 = (tp_c @ As_c) / max(1, n - 1) / max(tp_std, 1e-12)
            as_std = np.std(As_c, axis=0, ddof=1)
            p_corr = (tp_c @ As_c) / np.maximum(max(1, n - 1) * max(tp_std, 1e-12) * np.where(as_std > 0, as_std, 1.0), 1e-12)
            p_corr = np.clip(p_corr, -1.0, 1.0)
            vip_pred = np.sqrt(float(p)) * np.abs(ofit["wp"])

            oscore_cols = {"group": group_series, "t_pred": tp}
            if ofit["To"].shape[1] > 0:
                for oi in range(ofit["To"].shape[1]):
                    oscore_cols[f"t_orth{oi + 1}"] = ofit["To"][:, oi]
            else:
                oscore_cols["t_orth1"] = np.zeros(n)
            opls_df = pd.DataFrame(oscore_cols, index=samples)
            opls_df.index.name = "sample"
            opls_scores_path = out / "oplsda-scores.tsv"
            opls_df.to_csv(opls_scores_path, sep="\t")

            splot_df = pd.DataFrame({
                "p_cov": cov_p1,
                "p_corr": p_corr,
                "vip_pred": vip_pred,
            }, index=X.index).sort_values("vip_pred", ascending=False)
            splot_df.index.name = "feature"
            splot_path = out / "oplsda-splot.tsv"
            splot_df.to_csv(splot_path, sep="\t")

            plt_o = setup_matplotlib()
            ocolors = plt_o.cm.tab10(np.linspace(0, 1, 2))
            fig_o, ax_o = plt_o.subplots(figsize=(6, 5))
            for i, lev in enumerate(levels):
                sub = opls_df[opls_df["group"] == lev]
                ax_o.scatter(sub["t_pred"], sub["t_orth1"], color=ocolors[i], label=lev, s=45, edgecolor="white")
            ax_o.axhline(0, color="grey", lw=0.5)
            ax_o.axvline(0, color="grey", lw=0.5)
            ax_o.set_xlabel(f"t_pred ({ofit['r2x_pred']*100:.1f}% X)")
            ax_o.set_ylabel(f"t_orth1 ({ofit['r2x_orth']*100:.1f}% X)")
            ax_o.set_title(f"OPLS-DA scores (R2Y={ofit['r2y']:.3f}, Q2={oq2:.3f})" if oq2 is not None else "OPLS-DA scores")
            ax_o.legend()
            fig_o.tight_layout()
            opls_fig_path = out / "oplsda-scores.png"
            fig_o.savefig(opls_fig_path, dpi=150)
            plt_o.close(fig_o)

            fig_s, ax_s = plt_o.subplots(figsize=(6, 5))
            hi = (splot_df["p_corr"].abs() >= 0.5) & (splot_df["vip_pred"] >= 1.0)
            ax_s.scatter(splot_df.loc[~hi, "p_cov"], splot_df.loc[~hi, "p_corr"], s=14, color="#94A3B8", alpha=0.6, label="other")
            ax_s.scatter(splot_df.loc[hi, "p_cov"], splot_df.loc[hi, "p_corr"], s=22, color="#DC2626", alpha=0.85, label="|p(corr)|>=0.5 & VIP>=1")
            for fname, r in splot_df[hi].head(10).iterrows():
                ax_s.annotate(str(fname), (float(r["p_cov"]), float(r["p_corr"])), fontsize=7)
            ax_s.axhline(0, color="grey", lw=0.5)
            ax_s.axvline(0, color="grey", lw=0.5)
            ax_s.set_xlabel("Predictive covariance p[1]")
            ax_s.set_ylabel("Predictive correlation p(corr)[1]")
            ax_s.set_title("OPLS-DA S-plot")
            ax_s.legend(frameon=False, fontsize=8)
            fig_s.tight_layout()
            splot_fig_path = out / "oplsda-splot.png"
            fig_s.savefig(splot_fig_path, dpi=150)
            plt_o.close(fig_s)

            op_params = {"scaling": args.scaling, "n_ortho": ofit["n_ortho_extracted"], "n_perm": args.n_perm, "seed": args.seed, "group_col": args.group_col}
            opls_artifacts = [
                write_artifact(opls_scores_path, "mb_multivariate", "OPLS-DA scores", skill=SKILL, inputs=[args.input, args.metadata], parameters=op_params, shape=opls_df.shape),
                write_artifact(splot_path, "mb_multivariate", "OPLS-DA S-plot loadings", skill=SKILL, inputs=[args.input, args.metadata], parameters=op_params, shape=splot_df.shape),
                write_artifact(opls_fig_path, "mb_multivariate", "OPLS-DA scores plot", skill=SKILL, inputs=[args.input, args.metadata], parameters=op_params),
                write_artifact(splot_fig_path, "mb_multivariate", "OPLS-DA S-plot", skill=SKILL, inputs=[args.input, args.metadata], parameters=op_params),
            ]
            opls_summary = {
                "groups": [levels[0], levels[1]],
                "n_ortho": int(ofit["n_ortho_extracted"]),
                "r2x_pred": float(ofit["r2x_pred"]),
                "r2x_orth": float(ofit["r2x_orth"]),
                "r2y": float(ofit["r2y"]),
                "q2": None if oq2 is None else float(oq2),
                "permutation": operm,
                "splot_top": [
                    {"feature": str(i), "p_cov": float(r["p_cov"]), "p_corr": float(r["p_corr"]), "vip_pred": float(r["vip_pred"])}
                    for i, r in splot_df.head(10).iterrows()
                ],
            }

    def scores_df(scores, prefix):
        df = pd.DataFrame(scores, index=samples,
                          columns=[f"{prefix}{i+1}" for i in range(scores.shape[1])])
        df.insert(0, "group", group_series)
        df.index.name = "sample"
        return df

    pca_df = scores_df(pca_scores, "PC")
    pls_df = scores_df(pls_scores, "LV")
    vip_df = pd.DataFrame({"vip": vip}, index=X.index).sort_values("vip", ascending=False)
    vip_df.index.name = "feature"
    load_df = pd.DataFrame(loadings, index=X.index,
                           columns=[f"PC{i+1}" for i in range(loadings.shape[1])])
    load_df.index.name = "feature"

    paths = {}
    for name, df in [("pca-scores.tsv", pca_df), ("plsda-scores.tsv", pls_df),
                     ("vip.tsv", vip_df), ("pca-loadings.tsv", load_df)]:
        df.to_csv(out / name, sep="\t")
        paths[name] = out / name

    plt = setup_matplotlib()
    colors = plt.cm.tab10(np.linspace(0, 1, max(len(levels), 2)))
    figs = []
    for name, df, prefix, title in [
            ("pca-scores.png", pca_df, "PC", "PCA scores"),
            ("plsda-scores.png", pls_df, "LV", "PLS-DA scores")]:
        fig, ax = plt.subplots(figsize=(6, 5))
        for i, lev in enumerate(levels):
            sub = df[df["group"] == lev]
            ax.scatter(sub[f"{prefix}1"], sub[f"{prefix}2"],
                       color=colors[i % len(colors)], label=lev, s=40, edgecolor="white")
        if prefix == "PC":
            ax.set_xlabel(f"PC1 ({evr[0]*100:.1f}%)")
            ax.set_ylabel(f"PC2 ({evr[1]*100:.1f}%)" if len(evr) > 1 else "PC2")
        else:
            ax.set_xlabel("LV1")
            ax.set_ylabel("LV2")
        ax.set_title(title)
        ax.legend()
        ax.axhline(0, color="grey", lw=0.5)
        ax.axvline(0, color="grey", lw=0.5)
        fig.tight_layout()
        fig.savefig(out / name, dpi=150)
        plt.close(fig)
        figs.append(out / name)

    params = {"scaling": args.scaling, "n_components": a,
              "n_perm": args.n_perm, "seed": args.seed,
              "group_col": args.group_col}
    artifacts = [
        write_artifact(paths["pca-scores.tsv"], "mb_multivariate", "PCA scores",
                       skill=SKILL, inputs=[args.input, args.metadata],
                       parameters=params, shape=pca_df.shape),
        write_artifact(paths["plsda-scores.tsv"], "mb_multivariate", "PLS-DA scores",
                       skill=SKILL, inputs=[args.input, args.metadata],
                       parameters=params, shape=pls_df.shape),
        write_artifact(paths["vip.tsv"], "mb_multivariate", "PLS-DA VIP scores",
                       skill=SKILL, inputs=[args.input, args.metadata],
                       parameters=params, shape=vip_df.shape),
        write_artifact(paths["pca-loadings.tsv"], "mb_multivariate", "PCA loadings",
                       skill=SKILL, inputs=[args.input, args.metadata],
                       parameters=params, shape=load_df.shape),
    ] + [
        write_artifact(f, "mb_multivariate", f.stem.replace("-", " ").title(),
                       skill=SKILL, inputs=[args.input, args.metadata],
                       parameters=params)
        for f in figs
    ]
    emit({
        "input": args.input,
        "n_samples": n,
        "n_features": p,
        "groups": {lev: labels.count(lev) for lev in levels},
        "scaling": args.scaling,
        "n_components": a,
        "n_components_clamped": clamped,
        "cv_scheme": "loo" if n <= 50 else "7-fold",
        "pca": {"explained_variance_ratio": [float(v) for v in evr[:a]]},
        "plsda": {
            "r2y_cum": [float(v) for v in r2y_cum],
            "q2_cum": [None if v is None else float(v) for v in q2_cum],
            "permutation": perm,
        },
        "vip_top": [{"feature": str(i), "vip": float(v)}
                    for i, v in vip_df["vip"].head(10).items()],
        **({"oplsda": opls_summary} if opls_summary is not None else {}),
        "output_dir": str(out),
        "artifacts": artifacts + opls_artifacts,
    })


if __name__ == "__main__":
    main()