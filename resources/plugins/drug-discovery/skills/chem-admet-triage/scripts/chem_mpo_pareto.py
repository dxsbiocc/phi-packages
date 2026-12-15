#!/usr/bin/env python3
"""Multi-Parameter Optimization (MPO) desirability and Pareto front prioritization.

Methodological references:
  - Derringer G & Suich R (1980) J. Qual. Technol. 12(4):214-219
    (piecewise desirability functions and weighted geometric-mean composite MPO).
  - Segall MD (2012) Curr. Pharm. Des. 18(9):1292-1310
    (multi-parameter optimization in medicinal chemistry lead selection).
  - Bickerton GR et al. (2012) Nat. Chem. 4:90-98
    (Quantitative Estimate of Drug-likeness, QED).
  - Wager TT et al. (2010) ACS Chem. Neurosci. 1(6):435-449
    (desirability ramp framework for CNS MPO).
  - Delaney JS (2004) J. Chem. Inf. Comput. Sci. 44(3):1000-1005
    (ESOL aqueous solubility logS regression).
  - Kung HT, Luccio F & Preparata FP (1975) J. ACM 22(4):469-476
    (non-dominated Pareto front ranking).
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path
from typing import Any

SCRIPT_DIR = Path(__file__).resolve().parent
PLUGIN_LIB = SCRIPT_DIR.parent.parent.parent / "lib"
if PLUGIN_LIB.exists():
    sys.path.insert(0, str(PLUGIN_LIB))
sys.path.insert(0, str(SCRIPT_DIR))

from _common import (  # noqa: E402
    clean_json,
    emit,
    fail,
    featurize_smiles,
    read_compounds,
    resolve_column_name,
    setup_matplotlib,
    write_artifact,
    write_fallback_png,
    write_tsv,
)


def parse_bool(val: Any, default: bool = False) -> bool:
    if val is None:
        return default
    if isinstance(val, bool):
        return val
    s = str(val).strip().lower()
    if s in {"1", "true", "t", "yes", "y"}:
        return True
    if s in {"0", "false", "f", "no", "n"}:
        return False
    return default


def parse_float(val: Any) -> float | None:
    if val is None:
        return None
    s = str(val).strip()
    if not s or s.lower() in {"na", "nan", "null", "none", "."}:
        return None
    try:
        x = float(s)
        return x if math.isfinite(x) else None
    except ValueError:
        return None


def compute_esol_logs(desc: dict[str, Any]) -> float:
    """Delaney (2004) ESOL aqueous solubility logS with exact aromatic proportion (AP)."""
    clogp = float(desc.get("clogp", 0.0))
    mw = float(desc.get("mw", 0.0))
    rot = float(desc.get("rotatable_bonds", 0.0))
    heavy = max(float(desc.get("heavy_atoms", 1.0)), 1.0)
    arom_atoms = float(desc.get("aromatic_atoms", 0.0))
    ap = min(1.0, max(0.0, arom_atoms / heavy))
    return round(0.16 - 0.63 * clogp - 0.0062 * mw + 0.066 * rot - 0.74 * ap, 3)


def normalize_potency(raw_vals: list[float | None], col_name: str, scale: str) -> tuple[list[float | None], str, str]:
    """Normalize potency values so higher is better; returns (values, resolved_scale, direction)."""
    finite = [v for v in raw_vals if v is not None and math.isfinite(v)]
    if not finite:
        return [None] * len(raw_vals), scale, "max"

    sc = (scale or "auto").strip().lower()
    low_col = col_name.lower()

    if sc == "auto":
        if any(k in low_col for k in ("pic50", "pki", "pec50", "pkd")):
            sc = "pic50"
        elif "nm" in low_col and any(k in low_col for k in ("ic50", "ki", "ec50", "kd")):
            sc = "nm"
        elif any(k in low_col for k in ("um", "micromolar")) and any(k in low_col for k in ("ic50", "ki", "ec50", "kd")):
            sc = "um"
        elif any(k in low_col for k in ("dock", "vina", "affinity", "delta_g", "dg", "kcal")):
            sc = "lower_better"
        elif any(k in low_col for k in ("ic50", "ki", "ec50", "kd")):
            med = sorted(finite)[len(finite) // 2]
            sc = "nm" if med > 50.0 else "um"
        else:
            sc = "higher_better"

    out: list[float | None] = []
    if sc == "nm":
        for v in raw_vals:
            out.append(round(9.0 - math.log10(v), 4) if (v is not None and v > 0) else None)
        return out, "nM->pIC50", "max"
    if sc == "um":
        for v in raw_vals:
            out.append(round(6.0 - math.log10(v), 4) if (v is not None and v > 0) else None)
        return out, "uM->pIC50", "max"
    if sc == "pic50":
        for v in raw_vals:
            out.append(round(v, 4) if v is not None else None)
        return out, "pIC50", "max"
    if sc == "lower_better":
        for v in raw_vals:
            out.append(round(v, 4) if v is not None else None)
        return out, "lower_better", "min"
    for v in raw_vals:
        out.append(round(v, 4) if v is not None else None)
    return out, "higher_better", "max"


def desirability_max(x: float | None, low: float, high: float) -> float:
    """Derringer-Suich ramp for maximization: 0 at <= low, 1 at >= high (missing -> 0.0)."""
    if x is None or not math.isfinite(x):
        return 0.0
    if high <= low:
        return 1.0 if x >= high else 0.0
    if x <= low:
        return 0.0
    if x >= high:
        return 1.0
    return (x - low) / (high - low)


def desirability_min(x: float | None, ideal_high: float, fail_high: float) -> float:
    """Derringer-Suich ramp for minimization: 1 at <= ideal_high, 0 at >= fail_high (missing -> 0.0)."""
    if x is None or not math.isfinite(x):
        return 0.0
    if fail_high <= ideal_high:
        return 1.0 if x <= ideal_high else 0.0
    if x <= ideal_high:
        return 1.0
    if x >= fail_high:
        return 0.0
    return (fail_high - x) / (fail_high - ideal_high)


def desirability_range(x: float | None, low_outer: float, low_ideal: float, high_ideal: float, high_outer: float) -> float:
    """Trapezoidal Derringer-Suich desirability: 1 inside [low_ideal, high_ideal], linear taper outside (missing -> 0.0)."""
    if x is None or not math.isfinite(x):
        return 0.0
    if low_ideal <= x <= high_ideal:
        return 1.0
    if x < low_ideal:
        if low_ideal <= low_outer:
            return 0.0
        return max(0.0, (x - low_outer) / (low_ideal - low_outer))
    if high_outer <= high_ideal:
        return 0.0
    return max(0.0, (high_outer - x) / (high_outer - high_ideal))


def quantile(vals: list[float], q: float) -> float:
    s = sorted(vals)
    if not s:
        return 0.0
    idx = q * (len(s) - 1)
    lo = int(math.floor(idx))
    hi = int(math.ceil(idx))
    if lo == hi:
        return s[lo]
    return s[lo] + (idx - lo) * (s[hi] - s[lo])


def parse_objectives_spec(spec_str: str) -> list[dict[str, Any]]:
    """Parse comma-separated custom objectives:
    name:max[:weight]
    name:min[:weight]
    name:range:low_ideal:high_ideal[:weight]
    """
    specs: list[dict[str, Any]] = []
    for raw in spec_str.split(","):
        tok = raw.strip()
        if not tok:
            continue
        parts = [p.strip() for p in tok.split(":")]
        if len(parts) < 2:
            fail(f"Invalid objective spec '{tok}'. Expected name:max[:w], name:min[:w], or name:range:lo:hi[:w].")
        name = parts[0]
        mode = parts[1].lower()
        if mode in {"max", "min"}:
            w = float(parts[2]) if len(parts) >= 3 and parts[2] else 1.0
            if w <= 0:
                fail(f"Objective weight must be > 0 for '{name}'.")
            specs.append({"name": name, "mode": mode, "weight": w})
        elif mode == "range":
            if len(parts) < 4:
                fail(f"Range objective '{tok}' requires name:range:low_ideal:high_ideal[:weight].")
            lo = float(parts[2])
            hi = float(parts[3])
            if hi < lo:
                lo, hi = hi, lo
            w = float(parts[4]) if len(parts) >= 5 and parts[4] else 1.0
            if w <= 0:
                fail(f"Objective weight must be > 0 for '{name}'.")
            span = max(hi - lo, 1.0)
            specs.append({
                "name": name,
                "mode": "range",
                "low_ideal": lo,
                "high_ideal": hi,
                "low_outer": lo - 0.75 * span,
                "high_outer": hi + 0.75 * span,
                "weight": w,
            })
        else:
            fail(f"Unsupported objective mode '{mode}' in '{tok}'. Use max, min, or range.")
    if not specs:
        fail("No valid objectives parsed from --objectives.")
    return specs


def compute_pareto_ranks(vectors: list[list[float]], eligible_mask: list[bool]) -> list[int]:
    """Assign non-dominated Pareto front ranks (1 = Pareto optimal, higher = dominated).

    All vectors are oriented such that HIGHER is better on every dimension.
    Ineligible rows (e.g., when exclude_alerts_from_pareto=True) are ranked after eligible fronts.
    """
    n = len(vectors)
    ranks = [0] * n

    def _rank_subset(indices: list[int], start_rank: int) -> int:
        remaining = list(indices)
        cur_rank = start_rank
        while remaining:
            front: list[int] = []
            for i in remaining:
                vi = vectors[i]
                dominated = False
                for j in remaining:
                    if i == j:
                        continue
                    vj = vectors[j]
                    if all(b >= a - 1e-12 for a, b in zip(vi, vj)) and any(b > a + 1e-12 for a, b in zip(vi, vj)):
                        dominated = True
                        break
                if not dominated:
                    front.append(i)
            if not front:
                # Defensive guard against numerical cycles
                front = list(remaining)
            for idx in front:
                ranks[idx] = cur_rank
            front_set = set(front)
            remaining = [idx for idx in remaining if idx not in front_set]
            cur_rank += 1
        return cur_rank

    elig = [i for i in range(n) if eligible_mask[i]]
    inelig = [i for i in range(n) if not eligible_mask[i]]
    next_rank = _rank_subset(elig, 1) if elig else 1
    if inelig:
        _rank_subset(inelig, next_rank)
    return ranks


def compute_crowding_distances(vectors: list[list[float]], ranks: list[int]) -> list[float]:
    """NSGA-II crowding distance (Deb et al. 2002) within each Pareto front."""
    n = len(vectors)
    cd = [0.0] * n
    if n == 0:
        return cd
    m = len(vectors[0])
    by_rank: dict[int, list[int]] = {}
    for idx, rk in enumerate(ranks):
        by_rank.setdefault(rk, []).append(idx)
    for indices in by_rank.values():
        k = len(indices)
        if k <= 2:
            for idx in indices:
                cd[idx] = float("inf")
            continue
        for dim in range(m):
            ordered = sorted(indices, key=lambda i: vectors[i][dim])
            vmin = vectors[ordered[0]][dim]
            vmax = vectors[ordered[-1]][dim]
            cd[ordered[0]] = float("inf")
            cd[ordered[-1]] = float("inf")
            span = vmax - vmin
            if not math.isfinite(span) or span <= 1e-12:
                continue
            for pos in range(1, k - 1):
                if math.isfinite(cd[ordered[pos]]):
                    cd[ordered[pos]] += (vectors[ordered[pos + 1]][dim] - vectors[ordered[pos - 1]][dim]) / span
    return cd


def make_mpo_plot(
    rows: list[dict[str, Any]],
    x_key: str,
    x_label: str,
    y_key: str,
    y_label: str,
    top_n: int,
    out_path: Path,
) -> None:
    plt = setup_matplotlib()
    if plt is None or not rows:
        write_fallback_png(out_path)
        return

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.2), dpi=300)

    # Panel A: Pareto front in (x_key, y_key) space
    xs = [float(r[x_key]) for r in rows if r.get(x_key) is not None]
    ys = [float(r[y_key]) for r in rows if r.get(y_key) is not None]
    if not xs or not ys:
        write_fallback_png(out_path)
        plt.close(fig)
        return

    # Plot dominated first, then Pareto rank 1 on top
    dom_clean = [r for r in rows if r["pareto_rank"] > 1 and r["n_alerts"] == 0 and r.get(x_key) is not None and r.get(y_key) is not None]
    dom_alert = [r for r in rows if r["pareto_rank"] > 1 and r["n_alerts"] > 0 and r.get(x_key) is not None and r.get(y_key) is not None]
    p1_clean = [r for r in rows if r["pareto_rank"] == 1 and r["n_alerts"] == 0 and r.get(x_key) is not None and r.get(y_key) is not None]
    p1_alert = [r for r in rows if r["pareto_rank"] == 1 and r["n_alerts"] > 0 and r.get(x_key) is not None and r.get(y_key) is not None]

    if dom_clean:
        sc = ax1.scatter(
            [r[x_key] for r in dom_clean],
            [r[y_key] for r in dom_clean],
            c=[r["mpo_score"] for r in dom_clean],
            cmap="viridis",
            vmin=0.0,
            vmax=1.0,
            s=42,
            alpha=0.72,
            edgecolors="#475569",
            linewidths=0.4,
            label="Dominated (clean)",
            zorder=2,
        )
    else:
        sc = None

    if dom_alert:
        ax1.scatter(
            [r[x_key] for r in dom_alert],
            [r[y_key] for r in dom_alert],
            marker="x",
            c="#DC2626",
            s=46,
            linewidths=1.2,
            alpha=0.8,
            label="Alert-flagged (dominated)",
            zorder=3,
        )

    if p1_clean:
        p1_sorted = sorted(p1_clean, key=lambda r: float(r[x_key]))
        ax1.plot(
            [r[x_key] for r in p1_sorted],
            [r[y_key] for r in p1_sorted],
            linestyle="--",
            color="#0F766E",
            linewidth=1.3,
            alpha=0.85,
            zorder=3,
        )
        sc2 = ax1.scatter(
            [r[x_key] for r in p1_clean],
            [r[y_key] for r in p1_clean],
            c=[r["mpo_score"] for r in p1_clean],
            cmap="viridis",
            vmin=0.0,
            vmax=1.0,
            s=95,
            edgecolors="#0F172A",
            linewidths=1.3,
            label="Pareto Rank 1 (clean)",
            zorder=4,
        )
        if sc is None:
            sc = sc2

    if p1_alert:
        ax1.scatter(
            [r[x_key] for r in p1_alert],
            [r[y_key] for r in p1_alert],
            marker="X",
            c="#B91C1C",
            s=90,
            edgecolors="#0F172A",
            linewidths=0.8,
            label="Pareto Rank 1 (alert)",
            zorder=4,
        )

    # Annotate top Pareto leads
    annot_list = [r for r in rows if r["pareto_rank"] == 1][:8]
    for r in annot_list:
        if r.get(x_key) is None or r.get(y_key) is None:
            continue
        ax1.annotate(
            str(r["compound_id"])[:16],
            (float(r[x_key]), float(r[y_key])),
            xytext=(5, 4),
            textcoords="offset points",
            fontsize=7.5,
            fontweight="bold",
            color="#0F172A",
        )

    if sc is not None:
        cbar = fig.colorbar(sc, ax=ax1, fraction=0.046, pad=0.03)
        cbar.set_label("Composite MPO Score", fontsize=8.5)
        cbar.ax.tick_params(labelsize=7.5)

    ax1.set_xlabel(x_label, fontsize=9.5)
    ax1.set_ylabel(y_label, fontsize=9.5)
    ax1.set_title("A. Multi-Objective Pareto Frontier", fontsize=10.5, fontweight="bold", loc="left")
    ax1.legend(frameon=False, fontsize=7.5, loc="lower left")

    # Panel B: Top-N MPO desirability ranking
    top_rows = rows[: max(1, min(top_n, len(rows)))]
    top_rows_rev = list(reversed(top_rows))
    labels = [
        f"{r['compound_id']} (P{r['pareto_rank']}{'*' if r['n_alerts'] > 0 else ''})"
        for r in top_rows_rev
    ]
    scores = [float(r["mpo_score"]) for r in top_rows_rev]
    colors = [
        "#DC2626" if r["n_alerts"] > 0 else ("#0F766E" if r["pareto_rank"] == 1 else "#3B82F6")
        for r in top_rows_rev
    ]
    y_pos = list(range(len(top_rows_rev)))
    ax2.barh(y_pos, scores, color=colors, height=0.68, edgecolor="#1E293B", linewidth=0.5)
    for yp, val in zip(y_pos, scores):
        ax2.text(min(val + 0.015, 0.99), yp, f"{val:.3f}", va="center", ha="left", fontsize=7.5, color="#1E293B")
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(labels, fontsize=8)
    ax2.set_xlim(0.0, 1.12)
    ax2.set_xlabel("Composite Desirability MPO Score (0-1)", fontsize=9.5)
    ax2.set_title(f"B. Top {len(top_rows)} Compounds by MPO & Pareto Rank", fontsize=10.5, fontweight="bold", loc="left")
    ax2.axvline(0.7, color="#64748B", linestyle=":", linewidth=1.0)

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Multi-Parameter Optimization (MPO) desirability & Pareto front prioritization."
    )
    parser.add_argument("--compounds", required=True, help="Input compound table (TSV/CSV/SMI/SDF).")
    parser.add_argument("--output_dir", required=True, help="Output directory.")
    parser.add_argument("--smiles_col", default=None, help="Optional SMILES column name.")
    parser.add_argument("--id_col", default=None, help="Optional compound ID column name.")
    parser.add_argument("--potency_col", default=None, help="Optional potency column name (e.g. pIC50, IC50_nM).")
    parser.add_argument(
        "--potency_scale",
        default="auto",
        choices=["auto", "pIC50", "nM", "uM", "higher_better", "lower_better"],
        help="Potency scale for normalization (default auto).",
    )
    parser.add_argument(
        "--objectives",
        default=None,
        help="Optional custom objectives spec: 'col:max[:w],col2:min[:w],col3:range:lo:hi[:w]'.",
    )
    parser.add_argument(
        "--alert_penalty",
        type=float,
        default=0.5,
        help="Multiplicative MPO penalty in (0, 1] when PAINS/Brenk alerts > 0 (default 0.5).",
    )
    parser.add_argument(
        "--exclude_alerts_from_pareto",
        nargs="?",
        const="true",
        default="false",
        help="Exclude PAINS/Brenk-flagged compounds from Pareto rank 1 (default false).",
    )
    parser.add_argument("--top_n", type=int, default=15, help="Top N compounds to display (default 15).")
    args = parser.parse_args()

    if not (0.0 < args.alert_penalty <= 1.0):
        fail("--alert_penalty must be in (0, 1].")
    if args.top_n < 1:
        fail("--top_n must be >= 1.")

    exclude_alerts = parse_bool(args.exclude_alerts_from_pareto, default=False)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    records = read_compounds(
        args.compounds, smiles_col=args.smiles_col, id_col=args.id_col
    )
    if not records:
        fail("No compound records found in input file.")
    headers = list(records[0].keys())

    # Auto-detect potency column if not explicitly given
    potency_col = args.potency_col
    if potency_col:
        potency_col = resolve_column_name(headers, [potency_col], "potency", required=True)
    else:
        potency_col = resolve_column_name(
            headers,
            ["pic50", "pki", "pec50", "pkd", "ic50_nm", "ic50_um", "ic50", "ki_nm", "ki", "ec50_nm", "ec50", "potency"],
            "potency",
            required=False,
        )

    # Featurize compounds
    valid_entries: list[dict[str, Any]] = []
    n_invalid = 0
    engines_used: set[str] = set()

    for rec in records:
        raw_smi = rec.get("smiles", "")
        cid = rec.get("compound_id", "")
        raw_row = rec
        try:
            feat = featurize_smiles(raw_smi)
        except Exception:
            n_invalid += 1
            continue
        if not feat.get("is_valid", False):
            n_invalid += 1
            continue

        engines_used.add(str(feat.get("backend", "unknown")))
        esol = compute_esol_logs(feat)
        entry: dict[str, Any] = {
            "compound_id": cid,
            "structure_key": feat.get("structure_key", ""),
            "murcko_scaffold": feat.get("murcko_scaffold", ""),
            "canonical_smiles": feat.get("canonical_smiles", raw_smi),
            "mw": round(float(feat["mw"]), 2),
            "clogp": round(float(feat["clogp"]), 3),
            "tpsa": round(float(feat["tpsa"]), 2),
            "hbd": int(feat["hbd"]),
            "hba": int(feat["hba"]),
            "rotatable_bonds": int(feat["rotatable_bonds"]),
            "qed": round(float(feat["qed"]), 4),
            "sa_score": round(float(feat["sa_score"]), 3),
            "esol_logs": esol,
            "n_alerts": int(feat["n_alerts"]),
            "pains_alerts": ";".join(feat.get("pains_alerts", [])) if feat.get("pains_alerts") else "",
            "brenk_alerts": ";".join(feat.get("brenk_alerts", [])) if feat.get("brenk_alerts") else "",
            "_raw": raw_row,
        }
        valid_entries.append(entry)

    if len(valid_entries) < 2:
        fail(f"Need at least 2 valid compounds for MPO & Pareto optimization (got {len(valid_entries)}, invalid={n_invalid}).")

    # Normalize potency if available
    resolved_pot_scale = None
    pot_direction = "max"
    has_potency = False
    if potency_col:
        raw_pot = [parse_float(e["_raw"].get(potency_col)) for e in valid_entries]
        norm_pot, resolved_pot_scale, pot_direction = normalize_potency(raw_pot, potency_col, args.potency_scale)
        finite_pot = [v for v in norm_pot if v is not None]
        if len(finite_pot) >= 2:
            has_potency = True
            for e, pv in zip(valid_entries, norm_pot):
                e["potency_norm"] = pv
                e[potency_col] = parse_float(e["_raw"].get(potency_col))

    # Build objective definitions
    objectives: list[dict[str, Any]] = []
    if args.objectives:
        custom_specs = parse_objectives_spec(args.objectives)
        for sp in custom_specs:
            nm = sp["name"]
            # Check computed descriptor first, then raw table column
            if nm in valid_entries[0] and nm != "_raw":
                vals = [parse_float(e.get(nm)) for e in valid_entries]
            else:
                col_match = resolve_column_name(headers, [nm], f"objective '{nm}'", required=True)
                vals = [parse_float(e["_raw"].get(col_match)) for e in valid_entries]
                for e, v in zip(valid_entries, vals):
                    e[nm] = v
            finite = [v for v in vals if v is not None]
            if len(finite) < 2:
                fail(f"Objective '{nm}' has fewer than 2 finite numeric values.")
            if sp["mode"] == "max":
                lo = quantile(finite, 0.10)
                hi = quantile(finite, 0.90)
                if hi <= lo:
                    lo, hi = min(finite), max(finite)
                sp["low"], sp["high"] = lo, hi
            elif sp["mode"] == "min":
                ideal_hi = quantile(finite, 0.10)
                fail_hi = quantile(finite, 0.90)
                if fail_hi <= ideal_hi:
                    ideal_hi, fail_hi = min(finite), max(finite)
                sp["ideal_high"], sp["fail_high"] = ideal_hi, fail_hi
            objectives.append(sp)
    else:
        if has_potency:
            finite_p = [float(e["potency_norm"]) for e in valid_entries if e.get("potency_norm") is not None]
            if pot_direction == "max":
                lo = 5.0 if (resolved_pot_scale and "pIC50" in resolved_pot_scale) else quantile(finite_p, 0.10)
                hi = 8.0 if (resolved_pot_scale and "pIC50" in resolved_pot_scale) else quantile(finite_p, 0.90)
                if max(finite_p) < lo or min(finite_p) > hi or hi <= lo:
                    lo, hi = quantile(finite_p, 0.10), quantile(finite_p, 0.90)
                objectives.append({"name": "potency_norm", "mode": "max", "low": lo, "high": hi, "weight": 2.0})
            else:
                ideal_hi = quantile(finite_p, 0.10)
                fail_hi = quantile(finite_p, 0.90)
                objectives.append({"name": "potency_norm", "mode": "min", "ideal_high": ideal_hi, "fail_high": fail_hi, "weight": 2.0})
        objectives.extend([
            {"name": "qed", "mode": "max", "low": 0.35, "high": 0.80, "weight": 1.0},
            {"name": "clogp", "mode": "range", "low_outer": -0.5, "low_ideal": 1.0, "high_ideal": 3.5, "high_outer": 5.5, "weight": 1.0},
            {"name": "tpsa", "mode": "range", "low_outer": 0.0, "low_ideal": 20.0, "high_ideal": 90.0, "high_outer": 140.0, "weight": 0.8},
            {"name": "sa_score", "mode": "min", "ideal_high": 2.5, "fail_high": 6.0, "weight": 0.8},
            {"name": "esol_logs", "mode": "max", "low": -5.5, "high": -2.0, "weight": 0.8},
        ])

    # Compute Derringer-Suich individual desirabilities and composite weighted geometric mean MPO
    total_w = sum(float(o["weight"]) for o in objectives)
    pareto_vectors: list[list[float]] = []
    eps = 1e-4  # Soft floor prevents a single borderline property from collapsing geometric mean identically to 0

    for e in valid_entries:
        log_sum = 0.0
        pvec: list[float] = []
        n_miss = 0
        for obj in objectives:
            nm = obj["name"]
            val = parse_float(e.get(nm))
            mode = obj["mode"]
            if val is None or not math.isfinite(val):
                n_miss += 1
                d = 0.0
                raw_orient = -1e12
            elif mode == "max":
                d = desirability_max(val, obj["low"], obj["high"])
                raw_orient = float(val)
            elif mode == "min":
                d = desirability_min(val, obj["ideal_high"], obj["fail_high"])
                raw_orient = -float(val)
            else:
                d = desirability_range(val, obj["low_outer"], obj["low_ideal"], obj["high_ideal"], obj["high_outer"])
                if obj["low_ideal"] <= val <= obj["high_ideal"]:
                    raw_orient = 0.0
                else:
                    raw_orient = -min(abs(val - obj["low_ideal"]), abs(val - obj["high_ideal"]))
            e[f"d_{nm}"] = round(d, 4)
            log_sum += float(obj["weight"]) * math.log(max(d, eps))
            pvec.append(raw_orient)
        mpo_raw = math.exp(log_sum / total_w)
        mpo_raw = max(0.0, min(1.0, (mpo_raw - eps) / (1.0 - eps)))
        penalty = args.alert_penalty if e["n_alerts"] > 0 else 1.0
        mpo_final = mpo_raw * penalty
        e["n_missing_objectives"] = n_miss
        e["mpo_score_raw"] = round(mpo_raw, 4)
        e["mpo_score"] = round(mpo_final, 4)
        pareto_vectors.append(pvec)

    eligible_mask = [
        (e["n_missing_objectives"] == 0) and ((e["n_alerts"] == 0) if exclude_alerts else True)
        for e in valid_entries
    ]
    ranks = compute_pareto_ranks(pareto_vectors, eligible_mask)
    crowding = compute_crowding_distances(pareto_vectors, ranks)
    for e, rk, cd in zip(valid_entries, ranks, crowding):
        e["pareto_rank"] = int(rk)
        e["is_pareto_optimal"] = bool(rk == 1)
        e["crowding_distance"] = "inf" if not math.isfinite(cd) else round(cd, 4)
        if e["n_alerts"] > 0:
            e["mpo_tier"] = "Alert_Flagged"
        elif rk == 1 and e["mpo_score"] >= 0.70:
            e["mpo_tier"] = "Lead_Optimal"
        elif e["mpo_score"] >= 0.55:
            e["mpo_tier"] = "Balanced"
        else:
            e["mpo_tier"] = "Compromised"

    # Sort by Pareto rank ASC, then MPO score DESC
    valid_entries.sort(key=lambda r: (r["pareto_rank"], -r["mpo_score"], str(r["compound_id"])))
    for idx, e in enumerate(valid_entries, start=1):
        e["mpo_rank"] = idx

    # Prepare output columns
    base_cols = [
        "mpo_rank", "compound_id", "pareto_rank", "is_pareto_optimal", "crowding_distance",
        "mpo_score", "mpo_score_raw", "mpo_tier", "n_missing_objectives",
    ]
    if has_potency:
        base_cols.append("potency_norm")
    base_cols.extend([
        "qed", "mw", "clogp", "tpsa", "sa_score", "esol_logs",
        "n_alerts", "pains_alerts", "brenk_alerts",
    ])
    for obj in objectives:
        nm = obj["name"]
        if nm not in base_cols:
            base_cols.append(nm)
        base_cols.append(f"d_{nm}")
    base_cols.extend(["murcko_scaffold", "structure_key", "canonical_smiles"])

    export_rows = [{k: e.get(k, "") for k in base_cols} for e in valid_entries]
    pareto_rows = [r for r in export_rows if r["pareto_rank"] == 1]

    ranked_path = out_dir / "mpo_pareto_ranked.tsv"
    front_path = out_dir / "pareto_front.tsv"
    fig_path = out_dir / "mpo_pareto.png"

    params_meta = {
        "potency_col": potency_col,
        "potency_scale": resolved_pot_scale,
        "objectives": [f"{o['name']}:{o['mode']}:{o['weight']}" for o in objectives],
        "alert_penalty": args.alert_penalty,
        "exclude_alerts_from_pareto": exclude_alerts,
    }
    write_tsv(
        export_rows, base_cols, ranked_path,
        tool="chem_mpo_pareto",
        title="Multi-Parameter Optimization (MPO) & Pareto Front Ranking",
        skill="chem-admet-triage",
        inputs=[args.compounds],
        parameters=params_meta,
    )
    write_tsv(
        pareto_rows, base_cols, front_path,
        tool="chem_mpo_pareto",
        title="Pareto-Optimal (Rank 1) Lead Compounds",
        skill="chem-admet-triage",
        inputs=[args.compounds],
        parameters=params_meta,
    )

    # Choose plot axes
    if has_potency:
        x_key = "potency_norm"
        x_label = f"{potency_col} ({resolved_pot_scale})"
        y_key = "qed"
        y_label = "QED (Drug-likeness)"
    else:
        x_key = objectives[0]["name"]
        x_label = x_key
        y_key = objectives[1]["name"] if len(objectives) > 1 else "qed"
        y_label = y_key

    make_mpo_plot(valid_entries, x_key, x_label, y_key, y_label, args.top_n, fig_path)
    write_artifact(
        fig_path,
        tool="chem_mpo_pareto",
        title="MPO Desirability & Pareto Front Diagnostic Plot",
        skill="chem-admet-triage",
        inputs=[args.compounds],
        parameters=params_meta,
    )

    n_pareto = len(pareto_rows)
    n_lead_opt = sum(1 for e in valid_entries if e["mpo_tier"] == "Lead_Optimal")
    n_alert = sum(1 for e in valid_entries if e["n_alerts"] > 0)
    top_preview = [
        {
            "mpo_rank": e["mpo_rank"],
            "compound_id": e["compound_id"],
            "pareto_rank": e["pareto_rank"],
            "mpo_score": e["mpo_score"],
            "mpo_tier": e["mpo_tier"],
            "qed": e["qed"],
            "clogp": e["clogp"],
            "n_alerts": e["n_alerts"],
            **({"potency_norm": e["potency_norm"]} if has_potency else {}),
        }
        for e in valid_entries[: min(10, len(valid_entries))]
    ]

    emit(clean_json({
        "status": "ok",
        "tool": "chem_mpo_pareto",
        "engine": sorted(engines_used),
        "n_input": len(records),
        "n_valid": len(valid_entries),
        "n_invalid": n_invalid,
        "n_pareto_optimal": n_pareto,
        "n_lead_optimal": n_lead_opt,
        "n_alert_flagged": n_alert,
        "potency_col": potency_col if has_potency else None,
        "potency_scale": resolved_pot_scale if has_potency else None,
        "objectives": [{"name": o["name"], "mode": o["mode"], "weight": o["weight"]} for o in objectives],
        "top_compounds": top_preview,
        "outputs": {
            "mpo_pareto_ranked": str(ranked_path),
            "pareto_front": str(front_path),
            "figure": str(fig_path),
        },
    }))


if __name__ == "__main__":
    main()
