#!/usr/bin/env python3
"""Cohort Rare-Variant Gene-Based Burden & Synonymous-Calibrated Collapsing Test.

Methodological references:
  - Li B & Leal SM (2008) Am. J. Hum. Genet. 83(3):311-321
    (Combined Multivariate and Collapsing [CMC] rare-variant burden test).
  - Lee S, Abecasis GR, Boehnke M & Lin X (2014) Am. J. Hum. Genet. 95(1):5-23
    (Rare-variant association study design and synonymous negative-control calibration).
  - Firth D (1993) Biometrika 80(1):27-38
    (Bias-reduced penalized maximum likelihood logistic regression for rare-event separation).
  - Benjamini Y & Hochberg Y (1995) J. R. Stat. Soc. B 57(1):289-300
    (Benjamini-Hochberg FDR multiple testing control).
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

SCRIPT_DIR = Path(__file__).resolve().parent
PLUGIN_LIB = SCRIPT_DIR.parent.parent.parent / "lib"
if PLUGIN_LIB.exists():
    sys.path.insert(0, str(PLUGIN_LIB))
sys.path.insert(0, str(SCRIPT_DIR))

from _common import (  # noqa: E402
    classify_consequence_group,
    emit,
    fail,
    norm_gene,
    parse_str_list,
    read_table,
    resolve_column,
    safe_float,
    setup_matplotlib,
    write_artifact,
    write_tsv,
)


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    arr = np.asarray(pvals, dtype=float)
    n = arr.size
    if n == 0:
        return np.array([], dtype=float)
    valid = np.isfinite(arr)
    out = np.full(n, np.nan, dtype=float)
    m = int(np.sum(valid))
    if m == 0:
        return out
    pv = np.clip(arr[valid], 0.0, 1.0)
    order = np.argsort(pv)
    ranked = pv[order] * m / np.arange(1, m + 1, dtype=float)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    res = np.empty(m, dtype=float)
    res[order] = np.clip(ranked, 0.0, 1.0)
    out[valid] = res
    return out


def haldane_or_ci(a: int, b: int, c: int, d: int) -> tuple[float, float, float]:
    """Odds ratio and 95% Wald CI with Haldane-Anscombe 0.5 continuity correction on zero cells."""
    if min(a, b, c, d) == 0:
        a_c, b_c, c_c, d_c = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    else:
        a_c, b_c, c_c, d_c = float(a), float(b), float(c), float(d)
    or_val = (a_c * d_c) / max(b_c * c_c, 1e-15)
    se_log = math.sqrt(1.0 / a_c + 1.0 / b_c + 1.0 / c_c + 1.0 / d_c)
    log_or = math.log(max(or_val, 1e-15))
    return or_val, math.exp(log_or - 1.96 * se_log), math.exp(log_or + 1.96 * se_log)


def fit_firth_logistic(X: np.ndarray, y: np.ndarray, max_iter: int = 50, tol: float = 1e-6) -> dict[str, Any]:
    """Firth (1993) bias-reduced penalized logistic regression with exact Heinze & Schemper (2002) PLRT.

    Column 0 of X is intercept; column 1 is the binary gene-carrier indicator.
    The null model fixes beta[1] = 0 while evaluating the Jeffreys penalty 0.5 * log|I_full(beta)|
    on the full k x k Fisher information matrix so 2*(ll_full - ll_null) is dimensionally exact.
    """
    k = X.shape[1]

    def _pen_loglik_full(b: np.ndarray) -> tuple[float, np.ndarray, np.ndarray, np.ndarray]:
        eta = np.clip(X @ b, -30.0, 30.0)
        pi = 1.0 / (1.0 + np.exp(-eta))
        w = np.maximum(pi * (1.0 - pi), 1e-12)
        Xw = X * np.sqrt(w)[:, None]
        info = Xw.T @ Xw
        sign, logdet = np.linalg.slogdet(info + 1e-10 * np.eye(k))
        ll = float(np.sum(y * eta - np.logaddexp(0.0, eta))) + 0.5 * (logdet if sign > 0 else -1e6)
        return ll, pi, w, info

    def _solve(free_idx: list[int]) -> tuple[np.ndarray, float, np.ndarray]:
        beta = np.zeros(k, dtype=float)
        p_bar = np.clip(np.mean(y), 1e-4, 1.0 - 1e-4)
        beta[0] = math.log(p_bar / (1.0 - p_bar))
        ll, pi, w, info = _pen_loglik_full(beta)

        for _ in range(max_iter):
            inv_info = np.linalg.pinv(info + 1e-10 * np.eye(k))
            h_diag = w * np.sum((X @ inv_info) * X, axis=1)
            score_full = X.T @ (y - pi + h_diag * (0.5 - pi))
            sub_info = info[np.ix_(free_idx, free_idx)]
            sub_score = score_full[free_idx]
            sub_step = np.linalg.pinv(sub_info + 1e-10 * np.eye(len(free_idx))) @ sub_score
            max_step = float(np.max(np.abs(sub_step)))
            if max_step > 5.0:
                sub_step = sub_step * (5.0 / max_step)
            step = np.zeros(k, dtype=float)
            step[free_idx] = sub_step

            step_scale = 1.0
            accepted = False
            for _ls in range(12):
                b_try = beta + step_scale * step
                ll_try, pi_try, w_try, info_try = _pen_loglik_full(b_try)
                if math.isfinite(ll_try) and ll_try >= ll - 1e-7:
                    beta, ll, pi, w, info = b_try, ll_try, pi_try, w_try, info_try
                    accepted = True
                    break
                step_scale *= 0.5
            if not accepted or float(np.max(np.abs(step_scale * step))) < tol:
                break
        cov = np.linalg.pinv(info + 1e-10 * np.eye(k))
        return beta, ll, cov

    beta_full, ll_full, cov_full = _solve(list(range(k)))
    null_free = [j for j in range(k) if j != 1]
    _, ll_null, _ = _solve(null_free)

    b1 = float(beta_full[1])
    se1 = math.sqrt(max(float(cov_full[1, 1]), 1e-15))
    lrt = max(0.0, 2.0 * (ll_full - ll_null))
    pval = float(stats.chi2.sf(lrt, df=1))
    or_val = math.exp(np.clip(b1, -20.0, 20.0))
    ci_lo = math.exp(np.clip(b1 - 1.96 * se1, -20.0, 20.0))
    ci_hi = math.exp(np.clip(b1 + 1.96 * se1, -20.0, 20.0))
    return {
        "beta": b1,
        "se": se1,
        "odds_ratio": or_val,
        "ci_low": ci_lo,
        "ci_high": ci_hi,
        "lrt_stat": lrt,
        "pvalue": pval,
    }


def variant_matches_mask(
    csq_group: str,
    mask: str,
    revel: float | None,
    cadd: float | None,
    min_revel: float,
    min_cadd: float,
) -> bool:
    m = mask.lower()
    if m == "plof":
        return csq_group == "lof"
    if m == "plof_missense":
        if csq_group in {"lof", "inframe_indel"}:
            return True
        if csq_group == "missense":
            if revel is not None:
                return revel >= min_revel
            if cadd is not None:
                return cadd >= min_cadd
            return True
        return False
    if m == "missense_damaging":
        if csq_group != "missense":
            return False
        if revel is not None:
            return revel >= min_revel
        if cadd is not None:
            return cadd >= min_cadd
        return True
    if m == "missense_all":
        return csq_group == "missense"
    if m == "synonymous":
        return csq_group == "synonymous"
    return False


def build_covariate_matrix(meta_df: pd.DataFrame, cov_cols: list[str]) -> tuple[np.ndarray, list[str], list[str]]:
    """Build full-rank covariate matrix (without intercept or carrier) with QR collinearity pruning."""
    used: list[str] = []
    dropped: list[str] = []
    cols: list[np.ndarray] = []
    for cv in cov_cols:
        if cv not in meta_df.columns:
            fail(f"Covariate column '{cv}' not found in samples metadata: {list(meta_df.columns)}")
        raw = meta_df[cv]
        num = pd.to_numeric(raw, errors="coerce")
        if int(num.notna().sum()) == int(raw.notna().sum()) and num.notna().all():
            arr = num.to_numpy(dtype=float)
            sd = float(np.std(arr))
            if sd <= 1e-12:
                dropped.append(cv)
                continue
            cols.append((arr - float(np.mean(arr))) / sd)
            used.append(cv)
        else:
            cats = raw.fillna("MISSING").astype(str).str.strip()
            levels = sorted(cats.unique().tolist())
            if len(levels) < 2:
                dropped.append(cv)
                continue
            for lv in levels[1:]:
                cols.append((cats == lv).to_numpy(dtype=float))
                used.append(f"{cv}_{lv}")
    if not cols:
        return np.empty((len(meta_df), 0), dtype=float), [], dropped
    Z = np.column_stack(cols)
    n = len(meta_df)
    Z_aug = np.column_stack([np.ones(n, dtype=float), Z])
    keep_idx: list[int] = []
    cur_basis = Z_aug[:, [0]]
    for j in range(Z.shape[1]):
        cand = np.column_stack([cur_basis, Z[:, j]])
        if np.linalg.matrix_rank(cand) > np.linalg.matrix_rank(cur_basis):
            keep_idx.append(j)
            cur_basis = cand
        else:
            dropped.append(used[j])
    if not keep_idx:
        return np.empty((n, 0), dtype=float), [], dropped
    return Z[:, keep_idx], [used[j] for j in keep_idx], dropped


def make_burden_plot(res_df: pd.DataFrame, cal_df: pd.DataFrame, primary_mask: str, out_path: Path) -> None:
    plt = setup_matplotlib()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.1), dpi=300)

    mask_colors = {
        "pLoF": "#C0392B",
        "pLoF_missense": "#1B4F72",
        "missense_damaging": "#D97706",
        "missense_all": "#7C3AED",
        "synonymous": "#64748B",
    }
    max_xy = 2.0
    for m_name, grp in res_df.groupby("mask", sort=False):
        pv = grp["pvalue"].to_numpy(dtype=float)
        pv = pv[np.isfinite(pv) & (pv > 0.0)]
        if len(pv) == 0:
            continue
        pv_sorted = np.sort(pv)
        obs = -np.log10(np.maximum(pv_sorted, 1e-300))
        exp = -np.log10((np.arange(1, len(pv_sorted) + 1) - 0.5) / len(pv_sorted))
        max_xy = max(max_xy, float(np.max(obs)), float(np.max(exp)))
        lam_row = cal_df[cal_df["mask"] == m_name]
        lam_val = lam_row["lambda_gc"].iloc[0] if len(lam_row) > 0 else np.nan
        lam_str = f" (lambda={lam_val:.2f})" if pd.notna(lam_val) else ""
        col = mask_colors.get(str(m_name), "#0F766E")
        ax1.scatter(exp, obs, s=22, alpha=0.82, color=col, label=f"{m_name}{lam_str}", edgecolors="none")

    ax1.plot([0, max_xy * 1.05], [0, max_xy * 1.05], "--", color="#94A3B8", linewidth=1.0)
    ax1.set_xlabel(r"Expected $-\log_{10}(P)$", fontsize=9.5)
    ax1.set_ylabel(r"Observed $-\log_{10}(P)$", fontsize=9.5)
    ax1.set_title("A. Exome-Wide Burden QQ-Plot (vs Synonymous Control)", fontsize=10.2, fontweight="bold", loc="left")
    ax1.legend(frameon=False, fontsize=8.0, loc="upper left")

    sub = res_df[res_df["mask"] == primary_mask].copy()
    if sub.empty:
        sub = res_df.copy()
    sub = sub[np.isfinite(sub["pvalue"]) & np.isfinite(sub["odds_ratio"]) & (sub["odds_ratio"] > 0)]
    if not sub.empty:
        sub["log2_or"] = np.log2(sub["odds_ratio"].to_numpy(dtype=float))
        sub["neg_log10_p"] = -np.log10(np.maximum(sub["pvalue"].to_numpy(dtype=float), 1e-300))
        sig_mask = sub["fdr"].to_numpy(dtype=float) <= 0.05
        ax2.scatter(
            sub.loc[~sig_mask, "log2_or"],
            sub.loc[~sig_mask, "neg_log10_p"],
            s=22, alpha=0.65, color="#94A3B8", label="FDR > 0.05",
        )
        if np.any(sig_mask):
            ax2.scatter(
                sub.loc[sig_mask, "log2_or"],
                sub.loc[sig_mask, "neg_log10_p"],
                s=38, alpha=0.92, color="#C0392B", edgecolors="#0F172A", linewidths=0.5, label="FDR <= 0.05",
            )
        ax2.axvline(0.0, linestyle="--", color="#64748B", linewidth=0.8)
        bonf_p = 0.05 / max(len(sub), 1)
        ax2.axhline(-math.log10(bonf_p), linestyle=":", color="#1B4F72", linewidth=0.9, label=f"Bonferroni (p={bonf_p:.1e})")

        top_lbl = sub.sort_values("pvalue").head(8)
        for _, r in top_lbl.iterrows():
            if r["neg_log10_p"] >= 1.3:
                ax2.annotate(
                    str(r["gene"]),
                    xy=(float(r["log2_or"]), float(r["neg_log10_p"])),
                    xytext=(4, 3),
                    textcoords="offset points",
                    fontsize=7.8,
                    fontweight="bold" if r["fdr"] <= 0.05 else "normal",
                    color="#0F172A",
                )
        ax2.set_xlabel(r"$\log_2(\mathrm{Odds\ Ratio})$ (Case vs Control)", fontsize=9.5)
        ax2.set_ylabel(r"$-\log_{10}(P)$", fontsize=9.5)
        ax2.set_title(f"B. Gene Burden Enrichment ({primary_mask})", fontsize=10.2, fontweight="bold", loc="left")
        ax2.legend(frameon=False, fontsize=7.8, loc="upper left")
    else:
        ax2.axis("off")
        ax2.text(0.5, 0.5, "No testable genes", ha="center", va="center")

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Cohort rare-variant gene-based collapsing burden test with synonymous calibration."
    )
    parser.add_argument("--variants", required=True, help="Annotated variant table (TSV/CSV).")
    parser.add_argument("--output_dir", required=True, help="Output directory.")
    parser.add_argument(
        "--samples",
        default=None,
        help="Optional sample phenotype/covariate table (sample_id, status [case/control], optional covariates).",
    )
    parser.add_argument(
        "--covariates",
        nargs="*",
        default=None,
        help="Optional covariate columns in --samples for Firth penalized logistic regression (e.g. sex,PC1,PC2).",
    )
    parser.add_argument(
        "--masks",
        nargs="*",
        default=None,
        help="Functional masks to test (default: pLoF,pLoF_missense,synonymous).",
    )
    parser.add_argument("--max_af", type=float, default=0.001, help="Max population AF cutoff (default 0.001).")
    parser.add_argument("--min_revel", type=float, default=0.5, help="Min REVEL score for damaging missense (default 0.5).")
    parser.add_argument("--min_cadd", type=float, default=20.0, help="Min CADD Phred score fallback (default 20.0).")
    parser.add_argument("--min_carriers", type=int, default=2, help="Minimum total carriers (case+ctrl) per gene to test (default 2).")
    parser.add_argument("--n_cases", type=int, default=None, help="Total case cohort size (summary-count mode when --samples omitted).")
    parser.add_argument("--n_controls", type=int, default=None, help="Total control cohort size (summary-count mode when --samples omitted).")
    args = parser.parse_args()

    valid_masks = {"plof": "pLoF", "plof_missense": "pLoF_missense", "missense_damaging": "missense_damaging", "missense_all": "missense_all", "synonymous": "synonymous"}
    raw_masks = parse_str_list(args.masks) or ["pLoF", "pLoF_missense", "synonymous"]
    masks: list[str] = []
    for m in raw_masks:
        k = m.lower()
        if k not in valid_masks:
            fail(f"Unsupported mask '{m}'. Choose from: {list(valid_masks.values())}")
        if valid_masks[k] not in masks:
            masks.append(valid_masks[k])

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    vdf = read_table(args.variants)
    gene_col = resolve_column(vdf, ["gene", "gene_symbol", "symbol", "hgnc_symbol"], "gene")
    csq_col = resolve_column(vdf, ["consequence", "effect", "annotation", "func_refgene", "variant_class"], "consequence")
    af_col = resolve_column(vdf, ["gnomad_af", "af", "popmax_af", "gnomad_exome_af", "gnomad_genome_af"], "gnomad_af", required=False)
    revel_col = resolve_column(vdf, ["revel", "revel_score"], "revel", required=False)
    cadd_col = resolve_column(vdf, ["cadd", "cadd_phred"], "cadd", required=False)

    vdf = vdf.copy()
    vdf["_gene"] = vdf[gene_col].map(norm_gene)
    vdf = vdf[vdf["_gene"] != ""].copy()
    if vdf.empty:
        fail("No valid gene symbols found in variants table.")

    vdf["_csq_group"] = vdf[csq_col].map(classify_consequence_group)
    vdf["_af"] = vdf[af_col].map(lambda x: safe_float(x, 0.0)) if af_col else 0.0
    vdf["_revel"] = vdf[revel_col].map(lambda x: safe_float(x, None)) if revel_col else None
    vdf["_cadd"] = vdf[cadd_col].map(lambda x: safe_float(x, None)) if cadd_col else None

    n_variants_input = len(vdf)
    vdf = vdf[vdf["_af"] <= args.max_af].copy()
    if vdf.empty:
        fail(f"No variants remain after rare-variant filter (max_af <= {args.max_af}).")

    cov_cols = parse_str_list(args.covariates)
    dropped_covs: list[str] = []
    used_covs: list[str] = []

    if args.samples:
        mode = "individual_level"
        sdf = read_table(args.samples)
        sid_col_s = resolve_column(sdf, ["sample_id", "sample", "iid", "subject_id", "id"], "sample_id")
        stat_col = resolve_column(sdf, ["status", "phenotype", "case_control", "affected", "group", "label"], "status")
        sid_col_v = resolve_column(vdf, ["sample_id", "sample", "iid", "subject_id", "carrier_id"], "sample_id")

        sdf = sdf.copy()
        sdf["_sid"] = sdf[sid_col_s].astype(str).str.strip()
        sdf = sdf.drop_duplicates(subset=["_sid"]).copy()

        def _parse_status(val: Any) -> int | None:
            s = str(val).strip().lower()
            if s in {"1", "case", "cases", "affected", "yes", "true", "patient", "2"}:
                return 1
            if s in {"0", "control", "controls", "ctrl", "unaffected", "no", "false", "healthy"}:
                return 0
            return None

        sdf["_y"] = sdf[stat_col].map(_parse_status)
        sdf = sdf[sdf["_y"].notna()].copy()
        sdf["_y"] = sdf["_y"].astype(int)
        n_cases = int((sdf["_y"] == 1).sum())
        n_controls = int((sdf["_y"] == 0).sum())
        if n_cases < 2 or n_controls < 2:
            fail(f"Need at least 2 cases and 2 controls in --samples (found cases={n_cases}, controls={n_controls}).")

        sample_ids = sdf["_sid"].tolist()
        sid_to_idx = {sid: i for i, sid in enumerate(sample_ids)}
        y_vec = sdf["_y"].to_numpy(dtype=float)

        Z_cov = np.empty((len(sample_ids), 0), dtype=float)
        if cov_cols:
            Z_cov, used_covs, dropped_covs = build_covariate_matrix(sdf, cov_cols)

        vdf["_sid"] = vdf[sid_col_v].astype(str).str.strip()
        vdf = vdf[vdf["_sid"].isin(sid_to_idx)].copy()
        if vdf.empty:
            fail("No rare variants overlap with sample IDs in --samples.")

        rows: list[dict[str, Any]] = []
        for mask in masks:
            m_hits = vdf.apply(
                lambda r: variant_matches_mask(r["_csq_group"], mask, r["_revel"], r["_cadd"], args.min_revel, args.min_cadd),
                axis=1,
            )
            sub_m = vdf[m_hits]
            if sub_m.empty:
                continue
            for gene, gdf in sub_m.groupby("_gene", sort=True):
                carriers = gdf["_sid"].unique().tolist()
                carrier_idx = [sid_to_idx[s] for s in carriers]
                c_vec = np.zeros(len(sample_ids), dtype=float)
                c_vec[carrier_idx] = 1.0
                case_car = int(np.sum((c_vec == 1.0) & (y_vec == 1.0)))
                ctrl_car = int(np.sum((c_vec == 1.0) & (y_vec == 0.0)))
                if (case_car + ctrl_car) < args.min_carriers:
                    continue

                n_q_vars = len(gdf)
                if Z_cov.shape[1] > 0:
                    X_design = np.column_stack([np.ones(len(sample_ids), dtype=float), c_vec, Z_cov])
                    fres = fit_firth_logistic(X_design, y_vec)
                    or_v, ci_lo, ci_hi, pval = fres["odds_ratio"], fres["ci_low"], fres["ci_high"], fres["pvalue"]
                    method_lbl = "Firth_Logistic"
                else:
                    table = [[case_car, n_cases - case_car], [ctrl_car, n_controls - ctrl_car]]
                    _, pval = stats.fisher_exact(table, alternative="two-sided")
                    or_v, ci_lo, ci_hi = haldane_or_ci(case_car, n_cases - case_car, ctrl_car, n_controls - ctrl_car)
                    method_lbl = "Fisher_Exact"

                rows.append({
                    "gene": gene,
                    "mask": mask,
                    "n_qualifying_variants": int(n_q_vars),
                    "case_carriers": case_car,
                    "n_cases": n_cases,
                    "case_carrier_freq": round(case_car / n_cases, 6),
                    "ctrl_carriers": ctrl_car,
                    "n_controls": n_controls,
                    "ctrl_carrier_freq": round(ctrl_car / n_controls, 6),
                    "odds_ratio": round(float(or_v), 4),
                    "ci_low": round(float(ci_lo), 4),
                    "ci_high": round(float(ci_hi), 4),
                    "pvalue": float(pval),
                    "test_method": method_lbl,
                })
    else:
        mode = "summary_count"
        case_col = resolve_column(vdf, ["case_carriers", "case_ac", "cases_alt", "n_case_carriers"], "case_carriers")
        ctrl_col = resolve_column(vdf, ["ctrl_carriers", "control_carriers", "ctrl_ac", "controls_alt", "n_ctrl_carriers"], "ctrl_carriers")
        if args.n_cases is None or args.n_controls is None or args.n_cases < 2 or args.n_controls < 2:
            fail("Summary-count mode (without --samples) requires --n_cases >= 2 and --n_controls >= 2.")
        n_cases = int(args.n_cases)
        n_controls = int(args.n_controls)
        vdf["_case_c"] = vdf[case_col].map(lambda x: max(0, int(round(safe_float(x, 0.0) or 0.0))))
        vdf["_ctrl_c"] = vdf[ctrl_col].map(lambda x: max(0, int(round(safe_float(x, 0.0) or 0.0))))

        rows = []
        for mask in masks:
            m_hits = vdf.apply(
                lambda r: variant_matches_mask(r["_csq_group"], mask, r["_revel"], r["_cadd"], args.min_revel, args.min_cadd),
                axis=1,
            )
            sub_m = vdf[m_hits]
            if sub_m.empty:
                continue
            for gene, gdf in sub_m.groupby("_gene", sort=True):
                case_car = min(n_cases, int(gdf["_case_c"].sum()))
                ctrl_car = min(n_controls, int(gdf["_ctrl_c"].sum()))
                if (case_car + ctrl_car) < args.min_carriers:
                    continue
                table = [[case_car, n_cases - case_car], [ctrl_car, n_controls - ctrl_car]]
                _, pval = stats.fisher_exact(table, alternative="two-sided")
                or_v, ci_lo, ci_hi = haldane_or_ci(case_car, n_cases - case_car, ctrl_car, n_controls - ctrl_car)
                rows.append({
                    "gene": gene,
                    "mask": mask,
                    "n_qualifying_variants": int(len(gdf)),
                    "case_carriers": case_car,
                    "n_cases": n_cases,
                    "case_carrier_freq": round(case_car / n_cases, 6),
                    "ctrl_carriers": ctrl_car,
                    "n_controls": n_controls,
                    "ctrl_carrier_freq": round(ctrl_car / n_controls, 6),
                    "odds_ratio": round(float(or_v), 4),
                    "ci_low": round(float(ci_lo), 4),
                    "ci_high": round(float(ci_hi), 4),
                    "pvalue": float(pval),
                    "test_method": "Fisher_Exact",
                })

    if not rows:
        fail("No genes met the minimum carrier threshold across the requested masks.")

    res_df = pd.DataFrame(rows)
    res_df["fdr"] = np.nan
    res_df["bonferroni_sig"] = False
    cal_rows: list[dict[str, Any]] = []
    for mask in masks:
        idx = res_df.index[res_df["mask"] == mask]
        if len(idx) == 0:
            continue
        pvals = res_df.loc[idx, "pvalue"].to_numpy(dtype=float)
        fdrs = bh_fdr(pvals)
        bonf_thr = 0.05 / len(idx)
        res_df.loc[idx, "fdr"] = fdrs
        res_df.loc[idx, "bonferroni_sig"] = pvals <= bonf_thr

        valid_p = pvals[np.isfinite(pvals) & (pvals > 0.0)]
        if len(valid_p) >= 5:
            chi2_vals = stats.chi2.isf(valid_p, df=1)
            lam_gc = float(np.median(chi2_vals) / stats.chi2.ppf(0.5, df=1))
        else:
            lam_gc = float("nan")

        cal_rows.append({
            "mask": mask,
            "n_genes_tested": int(len(idx)),
            "n_fdr_05": int(np.sum(fdrs <= 0.05)),
            "n_bonferroni_05": int(np.sum(pvals <= bonf_thr)),
            "bonferroni_cutoff": bonf_thr,
            "lambda_gc": round(lam_gc, 4) if math.isfinite(lam_gc) else None,
            "min_pvalue": float(np.min(valid_p)) if len(valid_p) > 0 else None,
        })

    res_df = res_df.sort_values(["pvalue", "odds_ratio"], ascending=[True, False]).reset_index(drop=True)
    cal_df = pd.DataFrame(cal_rows)

    res_path = out_dir / "gene_burden_results.tsv"
    cal_path = out_dir / "burden_calibration_summary.tsv"
    fig_path = out_dir / "germ_gene_burden.png"

    params_meta = {
        "mode": mode,
        "masks": masks,
        "max_af": args.max_af,
        "min_revel": args.min_revel,
        "min_cadd": args.min_cadd,
        "min_carriers": args.min_carriers,
        "covariates_used": used_covs,
        "dropped_covariates": dropped_covs,
    }
    write_tsv(res_df, res_path, tool="germ_gene_burden", title="Gene-Based Rare-Variant Burden Results",
              skill="germline-interpretation", inputs=[args.variants, args.samples], parameters=params_meta)
    write_tsv(cal_df, cal_path, tool="germ_gene_burden", title="Burden Mask Calibration & Genomic Inflation Summary",
              skill="germline-interpretation", inputs=[args.variants, args.samples], parameters=params_meta)

    primary_mask = next((m for m in masks if m != "synonymous" and m in set(res_df["mask"])), masks[0])
    make_burden_plot(res_df, cal_df, primary_mask, fig_path)
    write_artifact(fig_path, tool="germ_gene_burden", title="Rare-Variant Gene Burden QQ & Volcano Plot",
                   skill="germline-interpretation", inputs=[args.variants, args.samples], parameters=params_meta)

    syn_rows = cal_df[cal_df["mask"] == "synonymous"]
    syn_lambda = syn_rows["lambda_gc"].iloc[0] if len(syn_rows) > 0 else None

    top_hits = res_df[res_df["mask"] != "synonymous"].head(10).to_dict(orient="records")
    if not top_hits:
        top_hits = res_df.head(10).to_dict(orient="records")

    emit({
        "status": "ok",
        "tool": "germ_gene_burden",
        "mode": mode,
        "n_cases": n_cases,
        "n_controls": n_controls,
        "n_variants_input": n_variants_input,
        "n_rare_variants": int(len(vdf)),
        "covariates_used": used_covs,
        "dropped_covariates": dropped_covs,
        "synonymous_lambda_gc": syn_lambda,
        "calibration_summary": cal_df.to_dict(orient="records"),
        "top_hits": top_hits,
        "outputs": {
            "gene_burden_results": str(res_path),
            "calibration_summary": str(cal_path),
            "figure": str(fig_path),
        },
    })


if __name__ == "__main__":
    main()
