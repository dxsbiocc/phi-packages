#!/usr/bin/env python3
"""Deterministic data-to-claim lineage and artifact freshness auditor (prov_verify_lineage).

Pure Python 3 standard library. Scans project *.phi-artifact.json sidecars,
research_ledger.json, and tabular outputs (.tsv/.csv), then verifies:
1. Input SHA-256 freshness for every artifact sidecar / ledger entry ([STALE_LINEAGE]).
2. Quantitative claims in a manuscript against verified tabular/ledger numbers ([ORPHAN_NUMBER]).

Stdout: exactly one JSON object matching schemas/verify-lineage-result.json.
Stderr: diagnostics only.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import re
import sys
from pathlib import Path
from typing import Any

# Match quantitative claims anchored by an explicit statistical label.
# Captures: label, comparator (=, :, <=, >=, <, >), numeric value (supports scientific notation).
CLAIM_PATTERN = re.compile(
    r"(?<![A-Za-z0-9_])"
    r"(?P<label>aHR|sHR|HR|OR|RR|IRR|log2FC|log2FoldChange|LFC|FC|AUC|C-index|AUROC|AUPRC|FDR|padj|q-value|p-value|P-value|R2|R\^2|[Ppqr])"
    r"\s*(?P<op>=|:|<=|>=|≤|≥|<|>)\s*"
    r"(?P<val>[+-]?(?:\d+(?:\.\d+)?|\.\d+)(?:[eE][+-]?\d+)?)"
    r"(?![A-Za-z0-9_])"
)

FENCED_CODE_RE = re.compile(r"```.*?```", re.DOTALL)
INLINE_CODE_RE = re.compile(r"`[^`\n]+`")

TABULAR_EXTENSIONS = {".tsv", ".csv", ".txt"}
MAX_TABLE_BYTES = 20 * 1024 * 1024  # 20 MiB guard for fast deterministic scanning


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def parse_float(raw: str) -> float | None:
    try:
        v = float(raw.strip())
    except (ValueError, AttributeError):
        return None
    if math.isnan(v) or math.isinf(v):
        return None
    return v


def extract_numbers_from_obj(obj: Any, pool: list[float]) -> None:
    if isinstance(obj, bool):
        return
    if isinstance(obj, (int, float)):
        v = float(obj)
        if not (math.isnan(v) or math.isinf(v)):
            pool.append(v)
    elif isinstance(obj, str):
        v = parse_float(obj)
        if v is not None:
            pool.append(v)
        else:
            for m in CLAIM_PATTERN.finditer(obj):
                mv = parse_float(m.group("val"))
                if mv is not None:
                    pool.append(mv)
    elif isinstance(obj, list):
        for item in obj:
            extract_numbers_from_obj(item, pool)
    elif isinstance(obj, dict):
        for val in obj.values():
            extract_numbers_from_obj(val, pool)


def collect_table_numbers(path: Path, pool: list[float]) -> int:
    if not path.is_file() or path.stat().st_size > MAX_TABLE_BYTES:
        return 0
    delimiter = "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","
    count = 0
    try:
        with path.open("r", encoding="utf-8", errors="replace", newline="") as fh:
            reader = csv.reader(fh, delimiter=delimiter)
            for row_idx, row in enumerate(reader):
                if row_idx == 0:
                    continue
                for cell in row:
                    v = parse_float(cell)
                    if v is not None:
                        pool.append(v)
                        count += 1
    except OSError as exc:
        print(f"warning: failed reading table {path}: {exc}", file=sys.stderr)
    return count


def audit_sidecars(project_root: Path, pool: list[float]) -> tuple[int, list[dict[str, Any]], set[Path]]:
    artifacts_checked = 0
    stale_lineage: list[dict[str, Any]] = []
    indexed_tables: set[Path] = set()

    for sidecar in sorted(project_root.rglob("*.phi-artifact.json")):
        artifacts_checked += 1
        try:
            data = json.loads(sidecar.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError) as exc:
            stale_lineage.append(
                {
                    "tag": "[STALE_LINEAGE]",
                    "source": str(sidecar.relative_to(project_root)),
                    "input_path": str(sidecar.relative_to(project_root)),
                    "reason": f"invalid_sidecar_json: {exc}",
                    "expected_sha256": None,
                    "actual_sha256": None,
                }
            )
            continue

        # Index sibling tabular artifact if present
        artifact_file = data.get("file")
        if isinstance(artifact_file, str):
            target = sidecar.parent / artifact_file
            if target.is_file() and target.suffix.lower() in TABULAR_EXTENSIONS:
                collect_table_numbers(target, pool)
                indexed_tables.add(target.resolve())

        provenance = data.get("provenance")
        if not isinstance(provenance, dict):
            continue
        inputs = provenance.get("inputs")
        if not isinstance(inputs, list):
            continue
        for entry in inputs:
            if not isinstance(entry, dict):
                continue
            inp_rel = entry.get("path")
            expected = entry.get("sha256")
            if not isinstance(inp_rel, str) or not isinstance(expected, str) or not expected.strip():
                continue
            expected_norm = expected.strip().lower()
            candidate = Path(inp_rel)
            if not candidate.is_absolute():
                candidate = (project_root / candidate).resolve()
                if not candidate.exists():
                    alt = (sidecar.parent / inp_rel).resolve()
                    if alt.exists():
                        candidate = alt
            if not candidate.is_file():
                stale_lineage.append(
                    {
                        "tag": "[STALE_LINEAGE]",
                        "source": str(sidecar.relative_to(project_root)),
                        "input_path": inp_rel,
                        "reason": "missing_input_file",
                        "expected_sha256": expected_norm,
                        "actual_sha256": None,
                    }
                )
                continue
            actual = sha256_file(candidate)
            if actual != expected_norm:
                stale_lineage.append(
                    {
                        "tag": "[STALE_LINEAGE]",
                        "source": str(sidecar.relative_to(project_root)),
                        "input_path": inp_rel,
                        "reason": "sha256_mismatch",
                        "expected_sha256": expected_norm,
                        "actual_sha256": actual,
                    }
                )

    return artifacts_checked, stale_lineage, indexed_tables


def audit_ledger(
    ledger_path: Path, project_root: Path, pool: list[float], stale_lineage: list[dict[str, Any]]
) -> bool:
    if not ledger_path.is_file():
        return False
    try:
        data = json.loads(ledger_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        stale_lineage.append(
            {
                "tag": "[STALE_LINEAGE]",
                "source": str(ledger_path),
                "input_path": str(ledger_path),
                "reason": f"invalid_ledger_json: {exc}",
                "expected_sha256": None,
                "actual_sha256": None,
            }
        )
        return True

    extract_numbers_from_obj(data, pool)

    records = []
    if isinstance(data, dict):
        for key in ("lineage", "records", "claims", "entries"):
            val = data.get(key)
            if isinstance(val, list):
                records.extend(val)
    elif isinstance(data, list):
        records.extend(data)

    for rec in records:
        if not isinstance(rec, dict):
            continue
        inp_rel = rec.get("input_path") or rec.get("input")
        expected = rec.get("input_sha256") or rec.get("sha256")
        if isinstance(inp_rel, str) and isinstance(expected, str) and expected.strip():
            expected_norm = expected.strip().lower()
            candidate = Path(inp_rel)
            if not candidate.is_absolute():
                candidate = (project_root / candidate).resolve()
            if not candidate.is_file():
                stale_lineage.append(
                    {
                        "tag": "[STALE_LINEAGE]",
                        "source": str(ledger_path.name),
                        "input_path": inp_rel,
                        "reason": "missing_input_file",
                        "expected_sha256": expected_norm,
                        "actual_sha256": None,
                    }
                )
            else:
                actual = sha256_file(candidate)
                if actual != expected_norm:
                    stale_lineage.append(
                        {
                            "tag": "[STALE_LINEAGE]",
                            "source": str(ledger_path.name),
                            "input_path": inp_rel,
                            "reason": "sha256_mismatch",
                            "expected_sha256": expected_norm,
                            "actual_sha256": actual,
                        }
                    )
    return True


def strip_code_blocks_preserving_lines(text: str) -> str:
    def _blank(match: re.Match[str]) -> str:
        return "\n" * match.group(0).count("\n")

    cleaned = FENCED_CODE_RE.sub(_blank, text)
    return INLINE_CODE_RE.sub("", cleaned)


def value_decimals(raw: str) -> int:
    s = raw.strip().lower()
    if "e" in s:
        mantissa, _, exp = s.partition("e")
        exp_i = int(exp)
        frac = len(mantissa.split(".")[1]) if "." in mantissa else 0
        return max(0, frac - exp_i)
    if "." in s:
        return len(s.split(".")[1])
    return 0


def matches_pool(val: float, raw: str, op: str, pool: list[float], tolerance: float) -> bool:
    if not pool:
        return False
    # For threshold inequalities like P < 0.001 or FDR < 0.05, accept if any pool p-value satisfies it
    if op in ("<", "<=", "≤"):
        if any(0.0 <= p <= val + 1e-12 for p in pool):
            return True
    if op in (">", ">=", "≥"):
        if any(p >= val - 1e-12 for p in pool):
            return True

    dec = value_decimals(raw)
    round_tol = 0.5 * (10.0 ** (-dec)) if dec <= 12 else 0.0
    eff_abs_tol = max(tolerance, round_tol * 1.01)
    for ref in pool:
        if abs(ref - val) <= eff_abs_tol:
            return True
        if val != 0.0 and abs(ref - val) / max(abs(ref), abs(val)) <= tolerance:
            return True
    return False


def extract_and_verify_claims(
    manuscript_path: Path, pool: list[float], tolerance: float
) -> tuple[int, list[dict[str, Any]], list[dict[str, Any]]]:
    raw_text = manuscript_path.read_text(encoding="utf-8", errors="replace")
    cleaned = strip_code_blocks_preserving_lines(raw_text)

    claims_checked = 0
    verified_claims: list[dict[str, Any]] = []
    orphan_numbers: list[dict[str, Any]] = []

    for line_no, line in enumerate(cleaned.splitlines(), start=1):
        for match in CLAIM_PATTERN.finditer(line):
            label = match.group("label")
            op = match.group("op")
            raw_val = match.group("val")
            val = parse_float(raw_val)
            if val is None:
                continue
            claims_checked += 1
            snippet = line.strip()[:160]
            record = {
                "line": line_no,
                "label": label,
                "operator": op,
                "raw_value": raw_val,
                "value": val,
                "snippet": snippet,
            }
            if matches_pool(val, raw_val, op, pool, tolerance):
                verified_claims.append(record)
            else:
                orphan_numbers.append({**record, "tag": "[ORPHAN_NUMBER]"})

    return claims_checked, verified_claims, orphan_numbers


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Verify manuscript quantitative claims against project artifacts, tables, and SHA-256 lineage."
    )
    parser.add_argument("--manuscript", required=True, help="Path to Markdown/text manuscript or report.")
    parser.add_argument("--project_root", help="Project root directory to scan (default: manuscript parent).")
    parser.add_argument("--ledger", help="Optional explicit path to research_ledger.json.")
    parser.add_argument(
        "--tolerance",
        type=float,
        default=0.005,
        help="Relative/absolute matching tolerance for rounded numbers (default: 0.005).",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    manuscript = Path(args.manuscript).resolve()
    if not manuscript.is_file():
        print(json.dumps({"error": f"manuscript file not found: {args.manuscript}"}))
        return 1

    project_root = Path(args.project_root).resolve() if args.project_root else manuscript.parent
    if not project_root.is_dir():
        print(json.dumps({"error": f"project_root directory not found: {args.project_root}"}))
        return 1

    if args.tolerance < 0:
        print(json.dumps({"error": "tolerance must be non-negative"}))
        return 1

    pool: list[float] = []
    artifacts_checked, stale_lineage, indexed_tables = audit_sidecars(project_root, pool)

    # Scan remaining .tsv/.csv tables under project_root not already indexed via sidecars
    for ext in ("*.tsv", "*.csv"):
        for tbl in sorted(project_root.rglob(ext)):
            if tbl.resolve() not in indexed_tables and tbl.resolve() != manuscript:
                collect_table_numbers(tbl, pool)
                indexed_tables.add(tbl.resolve())

    ledger_path = Path(args.ledger).resolve() if args.ledger else (project_root / "research_ledger.json")
    ledger_found = audit_ledger(ledger_path, project_root, pool, stale_lineage)

    claims_checked, verified_claims, orphan_numbers = extract_and_verify_claims(
        manuscript, pool, args.tolerance
    )

    status = "PASS" if (not stale_lineage and not orphan_numbers) else "FAIL"
    result = {
        "status": status,
        "manuscript": str(manuscript),
        "project_root": str(project_root),
        "ledger_checked": ledger_found,
        "artifacts_checked": artifacts_checked,
        "tables_indexed": len(indexed_tables),
        "stale_lineage": stale_lineage,
        "claims_checked": claims_checked,
        "verified_claims": verified_claims,
        "orphan_numbers": orphan_numbers,
        "summary": (
            f"{status}: checked {claims_checked} claims across {artifacts_checked} artifact sidecars "
            f"and {len(indexed_tables)} tables; {len(orphan_numbers)} orphan numbers, "
            f"{len(stale_lineage)} stale lineage issues."
        ),
    }
    print(json.dumps(result, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
