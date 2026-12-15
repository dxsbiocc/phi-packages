#!/usr/bin/env python3
"""
RDKit R-Group Decomposition & Free-Wilson Additive SAR Modeling.

Implements:
  1. Automatic Maximum Common Substructure (rdFMCS.FindMCS) core discovery
     or user-supplied SMARTS core, followed by rdRGroupDecomposition.RGroupDecompose.
  2. Exact Free-Wilson (1964) additive QSAR regression (Ridge-regularized OLS)
     with Leave-One-Out Cross-Validation (Q^2, LOO-RMSE) to estimate per-R-group
     potency contributions (delta_pIC50) relative to the core baseline.
  3. Non-additive synergy / antagonism detection (|residual| >= 0.5 pIC50 units).
  4. Virtual enumeration of untested R-group combinations ranked by predicted pIC50.
"""

from __future__ import annotations

import argparse
import itertools
import math
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import rdFMCS, rdRGroupDecomposition

RDLogger.DisableLog("rdApp.*")


def _fit_ridge(X: np.ndarray, y: np.ndarray, alpha: float) -> Tuple[np.ndarray, float]:
    """Exact closed-form L2-regularized OLS with intercept (matches sklearn Ridge)."""
    X_arr = np.asarray(X, dtype=float)
    y_arr = np.asarray(y, dtype=float)
    x_mean = X_arr.mean(axis=0)
    y_mean = float(y_arr.mean())
    Xc = X_arr - x_mean
    yc = y_arr - y_mean
    p = Xc.shape[1]
    A = Xc.T @ Xc + float(alpha) * np.eye(p, dtype=float)
    b = Xc.T @ yc
    try:
        coef = np.linalg.solve(A, b)
    except np.linalg.LinAlgError:
        coef = np.linalg.lstsq(A, b, rcond=None)[0]
    intercept = float(y_mean - float(x_mean @ coef))
    return coef, intercept


def pick_col(df: pd.DataFrame, candidates: List[str]) -> Optional[str]:
    lmap = {c.lower().strip(): c for c in df.columns}
    for c in candidates:
        if c.lower() in lmap:
            return lmap[c.lower()]
    return None


def to_pic50(val: float, scale: str) -> float:
    if not np.isfinite(val):
        return np.nan
    if scale == "pIC50":
        return float(val)
    if val <= 0:
        return np.nan
    if scale == "nM":
        return 9.0 - math.log10(float(val))
    if scale == "uM":
        return 6.0 - math.log10(float(val))
    return float(val)


def load_compounds(path: Path, potency_col: str, potency_scale: str) -> pd.DataFrame:
    sep = "\t" if path.suffix.lower() in {".tsv", ".txt", ".tab"} or ".tsv" in path.name.lower() else ","
    df = pd.read_csv(path, sep=sep)
    smi_col = pick_col(df, ["smiles", "canonical_smiles", "smi", "structure"])
    id_col = pick_col(df, ["compound_id", "mol_id", "id", "name", "cid"])
    if not smi_col:
        raise ValueError("Could not find a SMILES column (expected smiles/canonical_smiles/smi).")
    if potency_col not in df.columns:
        raise ValueError(f"Potency column '{potency_col}' not found in input columns: {list(df.columns)}")
    if not id_col:
        df["compound_id"] = [f"CMPD_{i+1:03d}" for i in range(len(df))]
        id_col = "compound_id"

    rows = []
    for _, r in df.iterrows():
        smi = str(r[smi_col]).strip()
        mol = Chem.MolFromSmiles(smi)
        p_val = to_pic50(pd.to_numeric(r[potency_col], errors="coerce"), potency_scale)
        if mol is not None and np.isfinite(p_val):
            rows.append({
                "compound_id": str(r[id_col]).strip(),
                "smiles": Chem.MolToSmiles(mol, canonical=True),
                "mol": mol,
                "pIC50": float(p_val),
            })
    out = pd.DataFrame(rows)
    if len(out) < 4:
        raise ValueError(f"Need at least 4 valid compounds with potency for Free-Wilson SAR (got {len(out)}).")
    return out


def find_core(mols: List[Chem.Mol], core_smarts: Optional[str]) -> Tuple[Chem.Mol, str]:
    if core_smarts:
        core = Chem.MolFromSmarts(core_smarts)
        if core is None:
            core = Chem.MolFromSmiles(core_smarts)
        if core is None:
            raise ValueError(f"Invalid --core_smarts: {core_smarts}")
        return core, core_smarts

    mcs = rdFMCS.FindMCS(
        mols,
        ringMatchesRingOnly=True,
        completeRingsOnly=True,
        atomCompare=rdFMCS.AtomCompare.CompareElements,
        bondCompare=rdFMCS.BondCompare.CompareOrderExact,
        timeout=15,
    )
    if mcs.numAtoms < 3 or not mcs.smartsString:
        raise ValueError("Failed to find a common MCS core (>=3 atoms). Supply --core_smarts explicitly.")
    core = Chem.MolFromSmarts(mcs.smartsString)
    return core, mcs.smartsString


def fit_free_wilson(
    rgd_df: pd.DataFrame,
    r_cols: List[str],
    alpha: float = 1e-3,
) -> Tuple[pd.DataFrame, pd.DataFrame, Dict[str, float], float, float]:
    """
    Fit Free-Wilson additive model: pIC50 = intercept + sum_{pos, sub} beta_{pos, sub} * I(pos=sub).
    Uses the most frequent substituent at each R-position as reference (effect = 0.0) so coefficients
    are directly interpretable as delta_pIC50 relative to the reference substituent.
    """
    y = rgd_df["pIC50"].values.astype(float)
    n = len(y)

    ref_subs: Dict[str, str] = {}
    feature_names: List[Tuple[str, str]] = []
    X_cols: List[np.ndarray] = []

    for col in r_cols:
        counts = rgd_df[col].value_counts()
        if len(counts) < 2:
            continue
        ref = str(counts.index[0])
        ref_subs[col] = ref
        for sub in counts.index[1:]:
            sub_s = str(sub)
            feature_names.append((col, sub_s))
            X_cols.append((rgd_df[col].astype(str).values == sub_s).astype(float))

    if not X_cols:
        raise ValueError("No variable R-group positions with >=2 distinct substituents found for Free-Wilson modeling.")

    X = np.column_stack(X_cols)
    coef, intercept = _fit_ridge(X, y, alpha)
    y_pred = X @ coef + intercept
    residuals = y - y_pred
    r2_train = float(1.0 - np.sum(residuals ** 2) / max(np.sum((y - y.mean()) ** 2), 1e-12))

    # Leave-One-Out CV
    loo_preds = np.zeros(n, dtype=float)
    for i in range(n):
        mask = np.ones(n, dtype=bool)
        mask[i] = False
        c_loo, b_loo = _fit_ridge(X[mask], y[mask], alpha)
        loo_preds[i] = float(X[i] @ c_loo + b_loo)
    loo_err = y - loo_preds
    q2_loo = float(1.0 - np.sum(loo_err ** 2) / max(np.sum((y - y.mean()) ** 2), 1e-12))
    rmse_loo = float(np.sqrt(np.mean(loo_err ** 2)))

    # Coefficient table (including reference substituents at 0.0)
    coef_rows = []
    coef_lookup: Dict[Tuple[str, str], float] = {}
    for col, ref in ref_subs.items():
        n_obs = int((rgd_df[col].astype(str) == ref).sum())
        coef_lookup[(col, ref)] = 0.0
        coef_rows.append({
            "r_position": col,
            "substituent_smiles": ref,
            "n_compounds": n_obs,
            "is_reference": True,
            "delta_pIC50": 0.0,
            "mean_observed_pIC50": float(rgd_df.loc[rgd_df[col].astype(str) == ref, "pIC50"].mean()),
        })
    for (col, sub), beta in zip(feature_names, coef):
        n_obs = int((rgd_df[col].astype(str) == sub).sum())
        coef_lookup[(col, sub)] = float(beta)
        coef_rows.append({
            "r_position": col,
            "substituent_smiles": sub,
            "n_compounds": n_obs,
            "is_reference": False,
            "delta_pIC50": float(beta),
            "mean_observed_pIC50": float(rgd_df.loc[rgd_df[col].astype(str) == sub, "pIC50"].mean()),
        })
    coef_df = pd.DataFrame(coef_rows).sort_values(["r_position", "delta_pIC50"], ascending=[True, False])

    # Per-compound predictions & synergy flags
    pred_df = rgd_df.copy()
    pred_df["pred_pIC50"] = y_pred
    pred_df["loo_pred_pIC50"] = loo_preds
    pred_df["residual_pIC50"] = residuals
    pred_df["non_additive_flag"] = np.where(
        residuals >= 0.5, "SYNERGY(+>=0.5)",
        np.where(residuals <= -0.5, "ANTAGONISM(<=-0.5)", "ADDITIVE"),
    )

    metrics = {
        "intercept_pIC50": float(intercept),
        "r2_train": r2_train,
        "q2_loo": q2_loo,
        "rmse_loo": rmse_loo,
    }
    return coef_df, pred_df, metrics, coef_lookup, float(intercept)


def enumerate_virtual_combinations(
    rgd_df: pd.DataFrame,
    r_cols: List[str],
    coef_lookup: Dict[Tuple[str, str], float],
    intercept: float,
    top_k: int = 25,
) -> pd.DataFrame:
    active_cols = [c for c in r_cols if any(k[0] == c for k in coef_lookup)]
    if len(active_cols) < 2:
        return pd.DataFrame(columns=active_cols + ["predicted_pIC50", "status"])

    observed = set(tuple(str(r[c]) for c in active_cols) for _, r in rgd_df.iterrows())
    choices = []
    for c in active_cols:
        subs = sorted(
            [(sub, b) for (pos, sub), b in coef_lookup.items() if pos == c],
            key=lambda x: x[1],
            reverse=True,
        )[:8]
        choices.append([s for s, _ in subs])

    rows = []
    for combo in itertools.product(*choices):
        if combo in observed:
            continue
        pred = intercept + sum(coef_lookup[(c, s)] for c, s in zip(active_cols, combo))
        rec = {c: s for c, s in zip(active_cols, combo)}
        rec["predicted_pIC50"] = round(float(pred), 4)
        rec["status"] = "VIRTUAL_UNTESTED"
        rows.append(rec)

    vdf = pd.DataFrame(rows)
    if not vdf.empty:
        vdf = vdf.sort_values("predicted_pIC50", ascending=False).head(top_k).reset_index(drop=True)
    return vdf


def make_figure(coef_df: pd.DataFrame, pred_df: pd.DataFrame, metrics: Dict[str, float], out_png: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 5.0), dpi=180)
    plt.rcParams.update({"font.size": 9.5})

    # Panel A: Observed vs LOO-Predicted pIC50
    ax0 = axes[0]
    obs = pred_df["pIC50"].values
    loo = pred_df["loo_pred_pIC50"].values
    flags = pred_df["non_additive_flag"].values
    colors = ["#DC2626" if f != "ADDITIVE" else "#2563EB" for f in flags]
    ax0.scatter(loo, obs, c=colors, s=55, alpha=0.85, edgecolors="#1E293B", linewidth=0.7)
    lo = min(obs.min(), loo.min()) - 0.3
    hi = max(obs.max(), loo.max()) + 0.3
    ax0.plot([lo, hi], [lo, hi], "--", color="#64748B", linewidth=1.1, label="y = x (perfect additivity)")
    ax0.fill_between([lo, hi], [lo - 0.5, hi - 0.5], [lo + 0.5, hi + 0.5], color="#94A3B8", alpha=0.14, label="±0.5 pIC50 band")
    for _, r in pred_df.iterrows():
        if r["non_additive_flag"] != "ADDITIVE":
            ax0.annotate(r["compound_id"], (r["loo_pred_pIC50"], r["pIC50"]), xytext=(4, 4), textcoords="offset points", fontsize=8, color="#B91C1C")
    ax0.set_xlim(lo, hi)
    ax0.set_ylim(lo, hi)
    ax0.set_xlabel("LOO-Predicted pIC50 (Free-Wilson)")
    ax0.set_ylabel("Observed pIC50")
    ax0.set_title(f"A. Free-Wilson Additivity (R²={metrics['r2_train']:.2f}, Q²_LOO={metrics['q2_loo']:.2f})", fontweight="bold")
    ax0.legend(frameon=False, fontsize=8.5, loc="upper left")
    ax0.spines["top"].set_visible(False)
    ax0.spines["right"].set_visible(False)

    # Panel B: Top R-group substituent contributions (delta_pIC50)
    ax1 = axes[1]
    non_ref = coef_df[~coef_df["is_reference"]].copy()
    if len(non_ref) > 14:
        non_ref = pd.concat([non_ref.nlargest(7, "delta_pIC50"), non_ref.nsmallest(7, "delta_pIC50")]).drop_duplicates()
    non_ref = non_ref.sort_values("delta_pIC50", ascending=True)
    labels = [f"{r['r_position']}: {r['substituent_smiles'][:18]}" for _, r in non_ref.iterrows()]
    bar_colors = ["#16A34A" if v >= 0 else "#DC2626" for v in non_ref["delta_pIC50"]]
    ax1.barh(np.arange(len(non_ref)), non_ref["delta_pIC50"].values, color=bar_colors, alpha=0.82, edgecolor="#1E293B", linewidth=0.6)
    ax1.axvline(0.0, color="#334155", linewidth=1.0)
    ax1.set_yticks(np.arange(len(non_ref)))
    ax1.set_yticklabels(labels, fontsize=8.3)
    ax1.set_xlabel("Free-Wilson Contribution (ΔpIC50 vs Reference R-group)")
    ax1.set_title("B. Substituent Potency Contributions", fontweight="bold")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    plt.tight_layout()
    fig.savefig(out_png, dpi=180, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="RDKit R-Group Decomposition & Free-Wilson Additive QSAR Modeling."
    )
    parser.add_argument("--compounds", required=True, help="Input compound table (.tsv/.csv) with SMILES and potency.")
    parser.add_argument("--potency_col", required=True, help="Potency column name (e.g. pIC50, ic50_nm).")
    parser.add_argument("--output_dir", required=True, help="Output directory for R-group table, Free-Wilson effects, virtual proposals, and figure.")
    parser.add_argument("--potency_scale", choices=["pIC50", "nM", "uM"], default="pIC50", help="Scale of potency_col (default: pIC50).")
    parser.add_argument("--core_smarts", default=None, help="Optional SMARTS/SMILES core scaffold (auto-detected via rdFMCS if omitted).")
    parser.add_argument("--ridge_alpha", type=float, default=1e-3, help="Ridge L2 regularization alpha for Free-Wilson regression (default: 1e-3).")
    parser.add_argument("--top_virtual", type=int, default=25, help="Maximum untested virtual R-group combinations to output (default: 25).")
    args = parser.parse_args()

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    df = load_compounds(Path(args.compounds), args.potency_col, args.potency_scale)
    core, core_str = find_core(df["mol"].tolist(), args.core_smarts)

    params = rdRGroupDecomposition.RGroupDecompositionParameters()
    params.removeHydrogensPostMatch = True
    rgd_dict, unmatched = rdRGroupDecomposition.RGroupDecompose([core], df["mol"].tolist(), asSmiles=True, asRows=False, options=params)

    matched_idx = [i for i in range(len(df)) if i not in set(unmatched)]
    if len(matched_idx) < 4:
        print(f"ERROR: Only {len(matched_idx)} compounds matched the core ({core_str}); need >= 4.", file=sys.stderr)
        sys.exit(1)

    matched_df = df.iloc[matched_idx].drop(columns=["mol"]).reset_index(drop=True)
    r_cols = [k for k in rgd_dict.keys() if k != "Core"]
    matched_df["Core"] = rgd_dict["Core"]
    for rc in r_cols:
        matched_df[rc] = rgd_dict[rc]

    coef_df, pred_df, metrics, coef_lookup, intercept = fit_free_wilson(matched_df, r_cols, alpha=args.ridge_alpha)
    virt_df = enumerate_virtual_combinations(matched_df, r_cols, coef_lookup, intercept, top_k=args.top_virtual)

    pred_df.to_csv(out_dir / "rgroup_matrix_predictions.tsv", sep="\t", index=False)
    coef_df.to_csv(out_dir / "free_wilson_effects.tsv", sep="\t", index=False)
    virt_df.to_csv(out_dir / "virtual_rgroup_proposals.tsv", sep="\t", index=False)
    make_figure(coef_df, pred_df, metrics, out_dir / "rgroup_freewilson_overview.png")

    n_syn = int((pred_df["non_additive_flag"] != "ADDITIVE").sum())
    print(f"Matched {len(matched_df)}/{len(df)} compounds to core ({core_str}) across {len(r_cols)} R-group positions.")
    print(f"Free-Wilson fit: R²={metrics['r2_train']:.3f}, Q²_LOO={metrics['q2_loo']:.3f}, RMSE_LOO={metrics['rmse_loo']:.3f}")
    print(f"Non-additive outliers (|resid|>=0.5): {n_syn} | Virtual untested proposals: {len(virt_df)}")


if __name__ == "__main__":
    main()
