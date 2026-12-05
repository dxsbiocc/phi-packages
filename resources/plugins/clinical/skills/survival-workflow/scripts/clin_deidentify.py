#!/usr/bin/env python3
"""Offline local clinical PHI scanner and deterministic de-identification tool (clin_deidentify).

Pure Python 3 standard library. Zero network calls.
Detects protected health information (PHI) across Chinese and English clinical tables:
- Direct identifier columns (patient name, MRN/hospital ID, national ID, phone, email, address).
- Value-level PHI patterns (18-digit Chinese ID, 11-digit mobile, email, SSN, explicit birth/visit dates).
- Deterministic pseudonymization: salted SHA-256 subject IDs (SUBJ_XXXXXXXX) and
  per-subject consistent date shifting so derived survival/follow-up intervals remain exact.
- Optional --check_only gate mode to block downstream survival/Cox analysis on raw PHI tables.
"""
from __future__ import annotations

import argparse
import csv
import datetime
import hashlib
import json
import os
import re
import sys
from pathlib import Path
from typing import Any

# Direct identifier column-name keywords (case-insensitive substring / exact match)
NAME_COL_RE = re.compile(r"(?:^|[_\-\s])(name|patient_?name|full_?name|姓名|患者姓名|名字)(?:$|[_\-\s])", re.IGNORECASE)
ID_COL_RE = re.compile(
    r"(?:^|[_\-\s])(mrn|hospital_?id|patient_?id|admission_?id|record_?no|ssn|id_?card|national_?id|"
    r"insurance_?id|住院号|病历号|门诊号|身份证|身份证号|医保号|医保卡号|诊疗卡)(?:$|[_\-\s])",
    re.IGNORECASE,
)
CONTACT_COL_RE = re.compile(
    r"(?:^|[_\-\s])(phone|mobile|tel|email|mail|address|home_?addr|电话|手机|手机号|联系方式|邮箱|住址|家庭住址)(?:$|[_\-\s])",
    re.IGNORECASE,
)
DATE_COL_RE = re.compile(
    r"(?:^|[_\-\s])(dob|birth_?date|date_?of_?birth|admit_?date|discharge_?date|visit_?date|"
    r"diagnosis_?date|surgery_?date|death_?date|last_?followup_?date|出生日期|入院日期|出院日期|就诊日期|诊断日期|手术日期|随访日期|死亡日期)(?:$|[_\-\s])",
    re.IGNORECASE,
)

# Value-level PHI regexes
CN_ID_RE = re.compile(r"(?<!\d)[1-9]\d{5}(?:19|20)\d{2}(?:0[1-9]|1[0-2])(?:0[1-9]|[12]\d|3[01])\d{3}[\dXx](?!\d)")
CN_MOBILE_RE = re.compile(r"(?<!\d)1[3-9]\d{9}(?!\d)")
US_SSN_RE = re.compile(r"(?<!\d)\d{3}-\d{2}-\d{4}(?!\d)")
EMAIL_RE = re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}")
ISO_DATE_RE = re.compile(r"^\s*(\d{4})[-/](\d{1,2})[-/](\d{1,2})\s*$")


def parse_date(val: str) -> datetime.date | None:
    m = ISO_DATE_RE.match(val or "")
    if not m:
        return None
    try:
        return datetime.date(int(m.group(1)), int(m.group(2)), int(m.group(3)))
    except ValueError:
        return None


def stable_pseudonym(raw_id: str, salt: str) -> str:
    digest = hashlib.sha256(f"{salt}::{raw_id}".encode("utf-8")).hexdigest()[:8].upper()
    return f"SUBJ_{digest}"


def stable_day_shift(subject_key: str, salt: str, max_shift_days: int) -> int:
    if max_shift_days <= 0:
        return 0
    digest = hashlib.sha256(f"shift::{salt}::{subject_key}".encode("utf-8")).digest()
    span = 2 * max_shift_days + 1
    offset = int.from_bytes(digest[:4], "big") % span - max_shift_days
    return offset if offset != 0 else 1


def scan_and_deidentify(
    input_path: Path,
    *,
    output_path: Path | None,
    check_only: bool,
    subject_col: str | None,
    salt: str,
    max_shift_days: int,
) -> dict[str, Any]:
    delimiter = "\t" if input_path.suffix.lower() == ".tsv" else ","
    with input_path.open("r", encoding="utf-8-sig", errors="replace", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
        if not reader.fieldnames:
            raise ValueError("Input table has no header row.")
        fieldnames = list(reader.fieldnames)
        rows = list(reader)

    col_categories: dict[str, str] = {}
    value_hits: dict[str, int] = {"cn_national_id": 0, "cn_mobile": 0, "us_ssn": 0, "email": 0, "exact_date": 0}
    flagged_columns: list[dict[str, str]] = []

    for col in fieldnames:
        if NAME_COL_RE.search(col):
            col_categories[col] = "direct_name"
        elif CONTACT_COL_RE.search(col):
            col_categories[col] = "direct_contact"
        elif ID_COL_RE.search(col):
            col_categories[col] = "direct_id"
        elif DATE_COL_RE.search(col):
            col_categories[col] = "exact_date"

    # Value-level scan across all cells
    date_cols_detected: set[str] = {c for c, cat in col_categories.items() if cat == "exact_date"}
    redact_cols_detected: set[str] = {c for c, cat in col_categories.items() if cat in {"direct_name", "direct_contact"}}
    id_cols_detected: set[str] = {c for c, cat in col_categories.items() if cat == "direct_id"}

    for row in rows:
        for col, raw in row.items():
            val = (raw or "").strip()
            if not val:
                continue
            if CN_ID_RE.search(val):
                value_hits["cn_national_id"] += 1
                redact_cols_detected.add(col)
            if CN_MOBILE_RE.search(val):
                value_hits["cn_mobile"] += 1
                redact_cols_detected.add(col)
            if US_SSN_RE.search(val):
                value_hits["us_ssn"] += 1
                redact_cols_detected.add(col)
            if EMAIL_RE.search(val):
                value_hits["email"] += 1
                redact_cols_detected.add(col)
            if parse_date(val) is not None:
                value_hits["exact_date"] += 1
                date_cols_detected.add(col)

    for col in fieldnames:
        if col in redact_cols_detected:
            flagged_columns.append({"column": col, "category": col_categories.get(col, "value_phi"), "action": "drop"})
        elif col in id_cols_detected:
            flagged_columns.append({"column": col, "category": "direct_id", "action": "pseudonymize"})
        elif col in date_cols_detected:
            flagged_columns.append({"column": col, "category": "exact_date", "action": "consistent_date_shift"})

    phi_detected = bool(flagged_columns) or any(v > 0 for v in value_hits.values())

    if check_only:
        return {
            "status": "PHI_DETECTED" if phi_detected else "CLEAN",
            "check_only": True,
            "phi_detected": phi_detected,
            "n_rows": len(rows),
            "n_columns": len(fieldnames),
            "flagged_columns": flagged_columns,
            "value_pattern_counts": value_hits,
            "output": None,
            "network_calls": 0,
            "summary": (
                f"PHI scan ({'PHI_DETECTED' if phi_detected else 'CLEAN'}): "
                f"{len(flagged_columns)} flagged columns across {len(rows)} rows."
            ),
        }

    if output_path is None:
        raise ValueError("--output is required unless --check_only is set.")

    # Choose subject key column for consistent per-patient date shifting
    key_col = subject_col if (subject_col and subject_col in fieldnames) else (
        next(iter(id_cols_detected), fieldnames[0])
    )
    kept_columns = [c for c in fieldnames if c not in redact_cols_detected]
    out_rows: list[dict[str, str]] = []
    n_dates_shifted = 0
    n_ids_pseudonymized = 0

    for idx, row in enumerate(rows):
        subj_raw = (row.get(key_col) or f"ROW_{idx}").strip()
        shift_days = stable_day_shift(subj_raw, salt, max_shift_days)
        new_row: dict[str, str] = {}
        for col in kept_columns:
            val = (row.get(col) or "").strip()
            if col in id_cols_detected and val:
                new_row[col] = stable_pseudonym(val, salt)
                n_ids_pseudonymized += 1
            elif col in date_cols_detected and val:
                dt = parse_date(val)
                if dt is not None:
                    shifted = dt + datetime.timedelta(days=shift_days)
                    new_row[col] = shifted.isoformat()
                    n_dates_shifted += 1
                else:
                    new_row[col] = val
            else:
                new_row[col] = val
        out_rows.append(new_row)

    output_path.parent.mkdir(parents=True, exist_ok=True)
    out_delim = "\t" if output_path.suffix.lower() == ".tsv" else ","
    with output_path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=kept_columns, delimiter=out_delim)
        writer.writeheader()
        writer.writerows(out_rows)

    # Emit sibling .phi-artifact.json sidecar marking de-identified status
    sidecar = Path(str(output_path) + ".phi-artifact.json")
    sidecar_doc = {
        "contractVersion": "1.0.0",
        "kind": "table",
        "file": output_path.name,
        "mediaType": "text/tab-separated-values" if out_delim == "\t" else "text/csv",
        "title": f"De-identified clinical table ({output_path.name})",
        "provenance": {
            "createdAt": datetime.datetime.now(datetime.timezone.utc).isoformat(),
            "tool": "clin_deidentify",
            "skill": "survival-workflow",
            "parameters": {
                "max_shift_days": max_shift_days,
                "dropped_columns": sorted(redact_cols_detected),
                "pseudonymized_columns": sorted(id_cols_detected),
                "date_shifted_columns": sorted(date_cols_detected),
            },
        },
        "table": {"rows": len(out_rows), "columns": len(kept_columns)},
        "x-scientificContext": {
            "deidentified": True,
            "dateShiftPreservesIntervals": True,
        },
    }
    sidecar.write_text(json.dumps(sidecar_doc, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    return {
        "status": "DEIDENTIFIED",
        "check_only": False,
        "phi_detected": phi_detected,
        "n_rows": len(out_rows),
        "n_columns_in": len(fieldnames),
        "n_columns_out": len(kept_columns),
        "dropped_columns": sorted(redact_cols_detected),
        "pseudonymized_columns": sorted(id_cols_detected),
        "date_shifted_columns": sorted(date_cols_detected),
        "n_ids_pseudonymized": n_ids_pseudonymized,
        "n_dates_shifted": n_dates_shifted,
        "flagged_columns": flagged_columns,
        "value_pattern_counts": value_hits,
        "output": str(output_path),
        "artifacts": [str(output_path)],
        "network_calls": 0,
        "summary": (
            f"De-identified {len(out_rows)} rows offline: dropped {len(redact_cols_detected)} PHI columns, "
            f"pseudonymized {n_ids_pseudonymized} IDs, consistently shifted {n_dates_shifted} dates."
        ),
    }


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Offline clinical PHI scanner and deterministic de-identification tool."
    )
    parser.add_argument("--clinical", required=True, help="Input clinical CSV/TSV table.")
    parser.add_argument("--output", help="Output path for de-identified CSV/TSV (required unless --check_only).")
    parser.add_argument("--check_only", action="store_true", help="Scan for PHI without writing a modified table.")
    parser.add_argument("--subject_col", help="Optional subject ID column used to keep date shifts consistent per patient.")
    parser.add_argument("--salt", default="phi-local-deid-v1", help="Salt for deterministic pseudonymization.")
    parser.add_argument("--max_shift_days", type=int, default=90, help="Max per-subject date shift in days (default 90).")
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    inp = Path(args.clinical).resolve()
    if not inp.is_file():
        print(json.dumps({"error": f"clinical file not found: {args.clinical}"}))
        return 1
    out = Path(args.output).resolve() if args.output else None
    try:
        res = scan_and_deidentify(
            inp,
            output_path=out,
            check_only=args.check_only,
            subject_col=args.subject_col,
            salt=args.salt,
            max_shift_days=args.max_shift_days,
        )
    except Exception as exc:
        print(json.dumps({"error": str(exc)}))
        return 1
    print(json.dumps(res, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
