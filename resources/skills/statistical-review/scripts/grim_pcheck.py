#!/usr/bin/env python3
"""Deterministic GRIM integer-mean consistency and statcheck P-value recomputation auditor (stat_grim_pcheck).

Pure Python 3 standard library (math, decimal, re, csv, json, argparse).
- GRIM test (Brown & Heathers, 2017): detects mathematically impossible means of integer scales.
- Exact P-value recomputation for t(df), z, chi2(df), F(df1, df2), and r(df) statistics
  using regularized incomplete Beta / Gamma continued fractions (Lentz algorithm).

Stdout: exactly one JSON object matching schemas/grim-pcheck-result.json.
Stderr: diagnostics only.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import re
import sys
from decimal import Decimal, ROUND_HALF_EVEN, ROUND_HALF_UP
from pathlib import Path
from typing import Any

# -----------------------------
# High-precision special functions (pure stdlib)
# -----------------------------


def _betacf(a: float, b: float, x: float) -> float:
    """Continued fraction for incomplete beta I_x(a, b) via modified Lentz method."""
    max_iter = 300
    eps = 3.0e-12
    fpmin = 1.0e-300

    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < fpmin:
        d = fpmin
    d = 1.0 / d
    h = d
    for m in range(1, max_iter + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < fpmin:
            d = fpmin
        c = 1.0 + aa / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    return h


def reg_inc_beta(a: float, b: float, x: float) -> float:
    """Regularized incomplete beta function I_x(a, b)."""
    if x <= 0.0:
        return 0.0
    if x >= 1.0:
        return 1.0
    bt = math.exp(
        math.lgamma(a + b)
        - math.lgamma(a)
        - math.lgamma(b)
        + a * math.log(x)
        + b * math.log(1.0 - x)
    )
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b


def reg_inc_gamma_q(a: float, x: float) -> float:
    """Upper regularized incomplete gamma function Q(a, x) = 1 - P(a, x)."""
    if x <= 0.0:
        return 1.0
    if a <= 0.0:
        raise ValueError("Gamma shape parameter a must be > 0")
    eps = 3.0e-12
    fpmin = 1.0e-300
    gln = math.lgamma(a)

    if x < a + 1.0:
        # Series representation for P(a, x)
        ap = a
        summ = 1.0 / a
        delta = summ
        for _ in range(300):
            ap += 1.0
            delta *= x / ap
            summ += delta
            if abs(delta) < abs(summ) * eps:
                break
        p_val = summ * math.exp(-x + a * math.log(x) - gln)
        return max(0.0, min(1.0, 1.0 - p_val))

    # Continued fraction for Q(a, x)
    b = x + 1.0 - a
    c = 1.0 / fpmin
    d = 1.0 / b
    h = d
    for i in range(1, 301):
        an = -i * (i - a)
        b += 2.0
        d = an * d + b
        if abs(d) < fpmin:
            d = fpmin
        c = b + an / c
        if abs(c) < fpmin:
            c = fpmin
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            break
    q_val = math.exp(-x + a * math.log(x) - gln) * h
    return max(0.0, min(1.0, q_val))


def exact_p_value(stat_type: str, stat_val: float, df1: float | None = None, df2: float | None = None) -> float:
    """Compute exact two-sided (or upper-tail for chi2/F) P-value."""
    if stat_type == "z":
        return math.erfc(abs(stat_val) / math.sqrt(2.0))
    if stat_type == "t":
        if df1 is None or df1 <= 0:
            raise ValueError("t-test requires df > 0")
        x = df1 / (df1 + stat_val * stat_val)
        return reg_inc_beta(0.5 * df1, 0.5, x)
    if stat_type == "chi2":
        if df1 is None or df1 <= 0 or stat_val < 0:
            raise ValueError("chi2 requires df > 0 and stat >= 0")
        return reg_inc_gamma_q(0.5 * df1, 0.5 * stat_val)
    if stat_type == "F":
        if df1 is None or df2 is None or df1 <= 0 or df2 <= 0 or stat_val < 0:
            raise ValueError("F-test requires df1 > 0, df2 > 0, and stat >= 0")
        if stat_val == 0.0:
            return 1.0
        x = df2 / (df2 + df1 * stat_val)
        return reg_inc_beta(0.5 * df2, 0.5 * df1, x)
    if stat_type == "r":
        if df1 is None or df1 <= 0 or abs(stat_val) > 1.0:
            raise ValueError("r-test requires df > 0 and |r| <= 1")
        if abs(stat_val) == 1.0:
            return 0.0
        t_val = stat_val * math.sqrt(df1 / (1.0 - stat_val * stat_val))
        return exact_p_value("t", t_val, df1=df1)
    raise ValueError(f"Unsupported stat_type: {stat_type}")


# -----------------------------
# GRIM integer-mean consistency
# -----------------------------


def grim_consistent(mean_str: str, n: int, decimals: int | None = None) -> tuple[bool, bool, str]:
    """Check whether mean_str is mathematically possible for n integer observations.

    Returns (is_applicable, is_consistent, reason).
    """
    if n <= 0:
        return False, True, "invalid_n"
    cleaned = mean_str.strip()
    try:
        target = Decimal(cleaned)
    except Exception:
        return False, True, "unparseable_mean"

    if decimals is None:
        if "." in cleaned:
            decimals = len(cleaned.split(".")[1])
        else:
            decimals = 0
    if decimals <= 0:
        return False, True, "no_decimal_places"

    # GRIM only has power when n < 10**decimals (e.g. n <= 99 for 2 decimals)
    if n >= 10**decimals:
        return False, True, "n_exceeds_grim_granularity"

    quant = Decimal(10) ** (-decimals)
    target_q = target.quantize(quant)
    n_dec = Decimal(n)
    half_step = Decimal("0.5") * quant

    low_s = int(math.floor(float((target_q - half_step) * n_dec))) - 1
    high_s = int(math.ceil(float((target_q + half_step) * n_dec))) + 1

    for s in range(low_s, high_s + 1):
        ratio = Decimal(s) / n_dec
        if ratio.quantize(quant, rounding=ROUND_HALF_UP) == target_q:
            return True, True, "consistent_half_up"
        if ratio.quantize(quant, rounding=ROUND_HALF_EVEN) == target_q:
            return True, True, "consistent_half_even"

    return True, False, "impossible_integer_mean"


# -----------------------------
# Parsing helpers for text & CSV/TSV
# -----------------------------

FENCED_CODE_RE = re.compile(r"```.*?```", re.DOTALL)

# GRIM inline patterns:
# e.g., "mean = 3.45, n = 12" or "M = 3.45 (n = 12)" or "n = 12, mean = 3.45"
GRIM_MEAN_FIRST_RE = re.compile(
    r"(?<![A-Za-z0-9_])(?:mean|M)\s*=\s*(?P<mean>[+-]?\d+\.\d+)"
    r"[^\n;]{0,40}?\b[Nn]\s*=\s*(?P<n>\d+)\b",
    re.IGNORECASE,
)
GRIM_N_FIRST_RE = re.compile(
    r"(?<![A-Za-z0-9_])[Nn]\s*=\s*(?P<n>\d+)"
    r"[^\n;]{0,40}?\b(?:mean|M)\s*=\s*(?P<mean>[+-]?\d+\.\d+)\b",
    re.IGNORECASE,
)

# Statcheck-style test statistic + reported p patterns
P_PART = r"(?P<p_op>=|<|>|<=|>=|≤|≥)\s*(?P<p_val>(?:\d+(?:\.\d+)?|\.\d+)(?:[eE][+-]?\d+)?)"
STAT_PATTERNS: list[tuple[str, re.Pattern[str]]] = [
    (
        "t",
        re.compile(
            r"(?<![A-Za-z0-9_])t\s*\(\s*(?P<df1>\d+(?:\.\d+)?)\s*\)\s*=\s*(?P<stat>[+-]?\d+(?:\.\d+)?)"
            r"\s*[,;]\s*[Pp]\s*" + P_PART
        ),
    ),
    (
        "F",
        re.compile(
            r"(?<![A-Za-z0-9_])F\s*\(\s*(?P<df1>\d+(?:\.\d+)?)\s*,\s*(?P<df2>\d+(?:\.\d+)?)\s*\)\s*=\s*(?P<stat>[+-]?\d+(?:\.\d+)?)"
            r"\s*[,;]\s*[Pp]\s*" + P_PART
        ),
    ),
    (
        "chi2",
        re.compile(
            r"(?<![A-Za-z0-9_])(?:chi2|chi-square|chi\^2|χ2|χ²|X2|X\^2)\s*\(\s*(?:df\s*=\s*)?(?P<df1>\d+(?:\.\d+)?)"
            r"(?:\s*,\s*[Nn]\s*=\s*\d+)?\s*\)\s*=\s*(?P<stat>[+-]?\d+(?:\.\d+)?)"
            r"\s*[,;]\s*[Pp]\s*" + P_PART,
            re.IGNORECASE,
        ),
    ),
    (
        "r",
        re.compile(
            r"(?<![A-Za-z0-9_])r\s*\(\s*(?P<df1>\d+(?:\.\d+)?)\s*\)\s*=\s*(?P<stat>[+-]?(?:\d+(?:\.\d+)?|\.\d+))"
            r"\s*[,;]\s*[Pp]\s*" + P_PART
        ),
    ),
    (
        "z",
        re.compile(
            r"(?<![A-Za-z0-9_])[Zz]\s*=\s*(?P<stat>[+-]?\d+(?:\.\d+)?)"
            r"\s*[,;]\s*[Pp]\s*" + P_PART
        ),
    ),
]


def evaluate_p_consistency(
    stat_type: str,
    stat_val: float,
    df1: float | None,
    df2: float | None,
    p_op: str,
    p_reported: float,
    alpha: float,
    p_tolerance: float,
) -> dict[str, Any]:
    p_calc = exact_p_value(stat_type, stat_val, df1=df1, df2=df2)
    discrepancy = False
    decision_error = False
    reason = "consistent"

    if p_op == "=":
        if abs(p_calc - p_reported) > p_tolerance:
            discrepancy = True
            reason = "exact_p_mismatch"
        reported_sig = p_reported < alpha
        calc_sig = p_calc < alpha
        if reported_sig != calc_sig and abs(p_calc - p_reported) > 0.0005:
            discrepancy = True
            decision_error = True
            reason = "alpha_decision_flip"
    elif p_op in ("<", "<=", "≤"):
        if p_calc > p_reported + 1e-9:
            discrepancy = True
            reason = "inequality_contradiction"
            if p_reported <= alpha and p_calc >= alpha:
                decision_error = True
                reason = "alpha_decision_flip"
    elif p_op in (">", ">=", "≥"):
        if p_calc < p_reported - 1e-9:
            discrepancy = True
            reason = "inequality_contradiction"
            if p_reported >= alpha and p_calc < alpha:
                decision_error = True
                reason = "alpha_decision_flip"

    return {
        "stat_type": stat_type,
        "statistic": stat_val,
        "df1": df1,
        "df2": df2,
        "reported_op": p_op,
        "reported_p": p_reported,
        "recomputed_p": round(p_calc, 10),
        "abs_diff": round(abs(p_calc - p_reported), 10),
        "discrepancy": discrepancy,
        "decision_error": decision_error,
        "reason": reason,
    }


def audit_tabular(
    path: Path, alpha: float, p_tolerance: float
) -> tuple[int, list[dict[str, Any]], int, list[dict[str, Any]], list[dict[str, Any]]]:
    delimiter = "\t" if path.suffix.lower() == ".tsv" else ","
    grim_checked = 0
    grim_failures: list[dict[str, Any]] = []
    pcheck_checked = 0
    pcheck_discrepancies: list[dict[str, Any]] = []
    decision_errors: list[dict[str, Any]] = []

    with path.open("r", encoding="utf-8", errors="replace", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
        if not reader.fieldnames:
            return 0, [], 0, [], []
        cols = {c.strip().lower(): c for c in reader.fieldnames}

        for row_idx, row in enumerate(reader, start=2):
            # GRIM check if mean & n columns exist
            if "mean" in cols and "n" in cols:
                mean_raw = (row.get(cols["mean"]) or "").strip()
                n_raw = (row.get(cols["n"]) or "").strip()
                dec_raw = (row.get(cols["decimals"]) or "").strip() if "decimals" in cols else ""
                if mean_raw and n_raw:
                    try:
                        n_val = int(float(n_raw))
                        dec_val = int(dec_raw) if dec_raw else None
                    except ValueError:
                        n_val = -1
                        dec_val = None
                    applicable, ok, reason = grim_consistent(mean_raw, n_val, dec_val)
                    if applicable:
                        grim_checked += 1
                        if not ok:
                            grim_failures.append(
                                {
                                    "line": row_idx,
                                    "mean": mean_raw,
                                    "n": n_val,
                                    "reason": reason,
                                    "snippet": f"row {row_idx}: mean={mean_raw}, n={n_val}",
                                }
                            )

            # Statcheck if stat_type, statistic, p columns exist
            if "stat_type" in cols and "statistic" in cols and ("p" in cols or "p_value" in cols):
                st = (row.get(cols["stat_type"]) or "").strip()
                sv_raw = (row.get(cols["statistic"]) or "").strip()
                p_col = cols.get("p") or cols["p_value"]
                p_raw = (row.get(p_col) or "").strip()
                if st and sv_raw and p_raw:
                    try:
                        sv = float(sv_raw)
                        df1 = float(row[cols["df1"]]) if "df1" in cols and row.get(cols["df1"]) else (
                            float(row[cols["df"]]) if "df" in cols and row.get(cols["df"]) else None
                        )
                        df2 = float(row[cols["df2"]]) if "df2" in cols and row.get(cols["df2"]) else None
                        p_op = (row.get(cols["p_op"]) or "=").strip() if "p_op" in cols else "="
                        p_rep = float(p_raw)
                        res = evaluate_p_consistency(st, sv, df1, df2, p_op, p_rep, alpha, p_tolerance)
                    except (ValueError, KeyError):
                        continue
                    res["line"] = row_idx
                    res["snippet"] = f"row {row_idx}: {st}={sv_raw}, p{p_op}{p_raw}"
                    pcheck_checked += 1
                    if res["discrepancy"]:
                        pcheck_discrepancies.append(res)
                    if res["decision_error"]:
                        decision_errors.append(res)

    return grim_checked, grim_failures, pcheck_checked, pcheck_discrepancies, decision_errors


def audit_text(
    path: Path, alpha: float, p_tolerance: float
) -> tuple[int, list[dict[str, Any]], int, list[dict[str, Any]], list[dict[str, Any]]]:
    raw_text = path.read_text(encoding="utf-8", errors="replace")
    cleaned = FENCED_CODE_RE.sub(lambda m: "\n" * m.group(0).count("\n"), raw_text)

    grim_checked = 0
    grim_failures: list[dict[str, Any]] = []
    pcheck_checked = 0
    pcheck_discrepancies: list[dict[str, Any]] = []
    decision_errors: list[dict[str, Any]] = []

    seen_grim: set[tuple[int, str, int]] = set()
    for line_no, line in enumerate(cleaned.splitlines(), start=1):
        # 1. GRIM patterns
        for pat in (GRIM_MEAN_FIRST_RE, GRIM_N_FIRST_RE):
            for m in pat.finditer(line):
                mean_raw = m.group("mean")
                n_val = int(m.group("n"))
                key = (line_no, mean_raw, n_val)
                if key in seen_grim:
                    continue
                seen_grim.add(key)
                applicable, ok, reason = grim_consistent(mean_raw, n_val)
                if applicable:
                    grim_checked += 1
                    if not ok:
                        grim_failures.append(
                            {
                                "line": line_no,
                                "mean": mean_raw,
                                "n": n_val,
                                "reason": reason,
                                "snippet": line.strip()[:160],
                            }
                        )

        # 2. Statcheck patterns
        for st, pat in STAT_PATTERNS:
            for m in pat.finditer(line):
                try:
                    stat_val = float(m.group("stat"))
                    df1 = float(m.group("df1")) if "df1" in m.groupdict() and m.group("df1") else None
                    df2 = float(m.group("df2")) if "df2" in m.groupdict() and m.group("df2") else None
                    p_op = m.group("p_op")
                    p_rep = float(m.group("p_val"))
                    res = evaluate_p_consistency(st, stat_val, df1, df2, p_op, p_rep, alpha, p_tolerance)
                except ValueError:
                    continue
                res["line"] = line_no
                res["snippet"] = line.strip()[:160]
                pcheck_checked += 1
                if res["discrepancy"]:
                    pcheck_discrepancies.append(res)
                if res["decision_error"]:
                    decision_errors.append(res)

    return grim_checked, grim_failures, pcheck_checked, pcheck_discrepancies, decision_errors


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Run deterministic GRIM integer-mean checks and exact P-value recomputation."
    )
    parser.add_argument("--input", required=True, help="Path to Markdown/text manuscript or CSV/TSV table.")
    parser.add_argument("--alpha", type=float, default=0.05, help="Significance threshold (default: 0.05).")
    parser.add_argument(
        "--p_tolerance",
        type=float,
        default=0.01,
        help="Allowed absolute difference between reported and recomputed P-values (default: 0.01).",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    inp = Path(args.input).resolve()
    if not inp.is_file():
        print(json.dumps({"error": f"input file not found: {args.input}"}))
        return 1
    if not (0.0 < args.alpha < 1.0):
        print(json.dumps({"error": "alpha must be strictly between 0 and 1"}))
        return 1
    if args.p_tolerance < 0.0:
        print(json.dumps({"error": "p_tolerance must be non-negative"}))
        return 1

    if inp.suffix.lower() in {".csv", ".tsv"}:
        gc, gf, pc, pd_list, de = audit_tabular(inp, args.alpha, args.p_tolerance)
    else:
        gc, gf, pc, pd_list, de = audit_text(inp, args.alpha, args.p_tolerance)

    status = "PASS" if (not gf and not pd_list and not de) else "FAIL"
    result = {
        "status": status,
        "input": str(inp),
        "alpha": args.alpha,
        "p_tolerance": args.p_tolerance,
        "grim_checked": gc,
        "grim_failures": gf,
        "pcheck_checked": pc,
        "pcheck_discrepancies": pd_list,
        "decision_errors": de,
        "summary": (
            f"{status}: checked {gc} GRIM means ({len(gf)} failures) and "
            f"{pc} test statistics ({len(pd_list)} discrepancies, {len(de)} alpha decision errors)."
        ),
    }
    print(json.dumps(result, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
