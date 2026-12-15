#!/usr/bin/env python3
"""Aggregate per-slide WSI tiling and stain-feature outputs into cohort tables.

Pure Python standard library (zero third-party dependencies) so it runs inside
any minimal Python 3 container.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import statistics
from pathlib import Path
from typing import Any

FORBIDDEN_PHI_COLUMNS = frozenset(
    {
        "patient_name",
        "patientname",
        "mrn",
        "medical_record_number",
        "dob",
        "date_of_birth",
        "patient_birth_date",
        "patientbirthdate",
        "ssn",
        "social_security_number",
        "patient_address",
        "patientaddress",
        "phone",
        "email",
    }
)


def _is_phi_col(name: str) -> bool:
    return name.strip().lower().replace("-", "_").replace(" ", "_") in FORBIDDEN_PHI_COLUMNS


def _strip_known_suffix(filename: str, suffixes: tuple[str, ...]) -> str:
    for suffix in suffixes:
        if filename.endswith(suffix):
            return filename[: -len(suffix)]
    return Path(filename).stem


def _safe_float(val: Any) -> float | None:
    if val is None:
        return None
    s = str(val).strip()
    if not s:
        return None
    try:
        f = float(s)
    except ValueError:
        return None
    return f if math.isfinite(f) else None


def _load_json_map(paths: list[str]) -> dict[str, dict[str, Any]]:
    out: dict[str, dict[str, Any]] = {}
    for raw in paths:
        p = Path(raw)
        if not p.is_file():
            continue
        data = json.loads(p.read_text(encoding="utf-8"))
        fallback = _strip_known_suffix(p.name, (".tiling_summary.json", ".feature_summary.json", ".json"))
        sid = str(data.get("slide_id") or fallback).strip()
        if sid:
            out[sid] = data
    return out


def _read_slidesheet_meta(slidesheet_path: str | None) -> tuple[dict[str, dict[str, str]], list[str]]:
    if not slidesheet_path:
        return {}, []
    p = Path(slidesheet_path)
    if not p.is_file():
        return {}, []
    delim = "\t" if p.name.lower().endswith((".tsv", ".txt")) else ","
    meta: dict[str, dict[str, str]] = {}
    phi_found: list[str] = []
    with open(p, "r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delim)
        for col in reader.fieldnames or []:
            if _is_phi_col(col):
                phi_found.append(col)
        for row in reader:
            sid = (row.get("slide_id") or "").strip()
            if not sid:
                continue
            keep: dict[str, str] = {}
            for k in ("patient_id", "case_id", "collection_id", "cohort", "label", "mpp"):
                if k in row and row[k] is not None and str(row[k]).strip() != "":
                    keep[k] = str(row[k]).strip()
            meta[sid] = keep
    return meta, phi_found


def main() -> None:
    parser = argparse.ArgumentParser(description="Aggregate per-slide WSI cohort summaries and tile feature tables.")
    parser.add_argument("--tiling-jsons", nargs="*", default=[], help="Per-slide tiling_summary.json files")
    parser.add_argument("--feature-jsons", nargs="*", default=[], help="Per-slide feature_summary.json files")
    parser.add_argument("--feature-tsvs", nargs="*", default=[], help="Per-slide tile_features.tsv files")
    parser.add_argument("--slidesheet", default=None, help="Optional input slidesheet CSV/TSV for patient/cohort metadata")
    parser.add_argument("--out-summary-tsv", required=True, help="Output cohort_summary.tsv path")
    parser.add_argument("--out-cohort-tiles-tsv", required=True, help="Output merged cohort_tile_features.tsv path")
    parser.add_argument("--out-manifest-json", required=True, help="Output cohort_manifest.json path")
    args = parser.parse_args()

    tiling_map = _load_json_map(args.tiling_jsons)
    feat_map = _load_json_map(args.feature_jsons)
    sheet_meta, sheet_phi = _read_slidesheet_meta(args.slidesheet)

    feature_tsv_by_slide: dict[str, Path] = {}
    for raw in sorted(args.feature_tsvs):
        p = Path(raw)
        if not p.is_file():
            continue
        sid = _strip_known_suffix(p.name, (".tile_features.tsv", ".tiles.tsv", ".tsv"))
        feature_tsv_by_slide[sid] = p

    all_slides = sorted(set(tiling_map) | set(feat_map) | set(feature_tsv_by_slide))
    if not all_slides:
        raise ValueError("No slide summaries or feature tables were provided to aggregate")

    metric_keys = ("hema_od_mean", "eosin_od_mean", "nuclear_area_frac", "he_od_ratio", "gray_entropy", "grad_energy")
    summary_rows: list[dict[str, Any]] = []
    merged_fields: list[str] = []
    merged_rows: list[dict[str, str]] = []
    phi_dropped: set[str] = set(sheet_phi)

    for sid in all_slides:
        t_info = tiling_map.get(sid, {})
        f_info = feat_map.get(sid, {})
        s_meta = sheet_meta.get(sid, {})
        f_tsv = feature_tsv_by_slide.get(sid)

        vals: dict[str, list[float]] = {k: [] for k in metric_keys}
        n_rows_tsv = 0
        if f_tsv is not None:
            with open(f_tsv, "r", encoding="utf-8", newline="") as fh:
                reader = csv.DictReader(fh, delimiter="\t")
                raw_fnames = list(reader.fieldnames or [])
                fnames: list[str] = []
                for col in raw_fnames:
                    if _is_phi_col(col):
                        phi_dropped.add(col)
                        continue
                    fnames.append(col)
                if "slide_id" not in fnames:
                    fnames = ["slide_id", *fnames]
                for col in fnames:
                    if col not in merged_fields:
                        merged_fields.append(col)
                for row in reader:
                    n_rows_tsv += 1
                    rec = {k: v for k, v in row.items() if k is not None and not _is_phi_col(k)}
                    if not (rec.get("slide_id") or "").strip():
                        rec["slide_id"] = sid
                    merged_rows.append(rec)
                    for k in metric_keys:
                        fv = _safe_float(rec.get(k))
                        if fv is not None:
                            vals[k].append(fv)

        row_out: dict[str, Any] = {
            "slide_id": sid,
            "patient_id": s_meta.get("patient_id") or s_meta.get("case_id") or "",
            "collection_id": s_meta.get("collection_id") or "",
            "n_tiles_emitted": t_info.get("n_tiles_emitted", n_rows_tsv),
            "n_tiles_extracted": f_info.get("n_tiles_extracted", n_rows_tsv),
            "n_tiles_missing": f_info.get("n_tiles_missing", 0),
            "mpp_used": t_info.get("mpp_used", s_meta.get("mpp", "")),
            "features_tsv": f_tsv.name if f_tsv is not None else "",
        }
        for k in metric_keys:
            row_out[f"mean_{k}"] = round(statistics.fmean(vals[k]), 5) if vals[k] else ""
        summary_rows.append(row_out)

    out_summary = Path(args.out_summary_tsv)
    out_summary.parent.mkdir(parents=True, exist_ok=True)
    summary_fields = list(summary_rows[0].keys())
    with open(out_summary, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=summary_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(summary_rows)

    out_merged = Path(args.out_cohort_tiles_tsv)
    out_merged.parent.mkdir(parents=True, exist_ok=True)
    if not merged_fields:
        merged_fields = ["slide_id", "tile_id", *metric_keys]
    with open(out_merged, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=merged_fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for r in merged_rows:
            writer.writerow({k: r.get(k, "") for k in merged_fields})

    manifest = {
        "status": "ok",
        "n_slides": len(all_slides),
        "n_total_tiles_merged": len(merged_rows),
        "phi_columns_dropped": sorted(phi_dropped),
        "slides": all_slides,
        "cohort_summary_tsv": str(out_summary),
        "cohort_tile_features_tsv": str(out_merged),
    }
    out_manifest = Path(args.out_manifest_json)
    out_manifest.parent.mkdir(parents=True, exist_ok=True)
    out_manifest.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
