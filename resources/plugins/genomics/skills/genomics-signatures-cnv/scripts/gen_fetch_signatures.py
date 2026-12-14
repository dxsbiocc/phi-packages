#!/usr/bin/env python3
"""gen_fetch_signatures: Download and validate COSMIC SBS96 mutational signature matrices."""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import sys
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

for _p in (Path(__file__).resolve().parents[3] / "lib", Path(__file__).resolve().parent):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))
from _common import all_sbs96_channels, canonical_sbs96, emit, fail, write_artifact

USER_AGENT = "phi-omics-fetch/1.0"

ARTIFACT_SIGNATURES = {
    "SBS27",
    "SBS43",
    "SBS45",
    "SBS46",
    "SBS47",
    "SBS48",
    "SBS49",
    "SBS50",
    "SBS51",
    "SBS52",
    "SBS53",
    "SBS54",
    "SBS55",
    "SBS56",
    "SBS57",
    "SBS58",
    "SBS59",
    "SBS60",
    "SBS95",
}

COSMIC_URLS = {
    ("3.4", "GRCh38"): [
        "https://cancer.sanger.ac.uk/signatures/documents/2124/COSMIC_v3.4_SBS_GRCh38.txt",
        "https://cog.sanger.ac.uk/cosmic-signatures-production/documents/COSMIC_v3.4_SBS_GRCh38.txt",
    ],
    ("3.4", "GRCh37"): [
        "https://cancer.sanger.ac.uk/signatures/documents/2123/COSMIC_v3.4_SBS_GRCh37.txt",
        "https://cog.sanger.ac.uk/cosmic-signatures-production/documents/COSMIC_v3.4_SBS_GRCh37.txt",
    ],
    ("3.4", "mm10"): [
        "https://cancer.sanger.ac.uk/signatures/documents/2126/COSMIC_v3.4_SBS_mm10.txt",
        "https://cog.sanger.ac.uk/cosmic-signatures-production/documents/COSMIC_v3.4_SBS_mm10.txt",
    ],
    ("3.3.1", "GRCh38"): [
        "https://cog.sanger.ac.uk/cosmic-signatures-production/documents/COSMIC_v3.3.1_SBS_GRCh38.txt",
        "https://cancer.sanger.ac.uk/signatures/documents/2047/COSMIC_v3.3.1_SBS_GRCh38.txt",
    ],
    ("3.3.1", "GRCh37"): [
        "https://cog.sanger.ac.uk/cosmic-signatures-production/documents/COSMIC_v3.3.1_SBS_GRCh37.txt",
        "https://cancer.sanger.ac.uk/signatures/documents/2046/COSMIC_v3.3.1_SBS_GRCh37.txt",
    ],
    ("3.3.1", "mm10"): [
        "https://cog.sanger.ac.uk/cosmic-signatures-production/documents/COSMIC_v3.3.1_SBS_mm10.txt",
    ],
}


def _http_get_bytes(url: str, retries: int = 3, timeout: int = 60) -> bytes:
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read()
        except urllib.error.HTTPError as err:
            last_err = err
            if err.code not in {429, 500, 502, 503, 504} or attempt == retries - 1:
                raise
        except (urllib.error.URLError, TimeoutError, OSError) as err:
            last_err = err
            if attempt == retries - 1:
                raise
        time.sleep(min(8.0, 2.0 ** attempt))
    raise RuntimeError(f"Failed to download {url}: {last_err}")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--genome", default="GRCh38", choices=["GRCh38", "GRCh37", "mm10"])
    ap.add_argument("--cosmic_version", default="3.4", choices=["3.4", "3.3.1"])
    ap.add_argument(
        "--exclude_artifacts",
        nargs="?",
        const=True,
        type=lambda x: str(x).lower() not in ("false", "0", "no"),
        default=False,
    )
    ap.add_argument("--source_url", default=None)
    ap.add_argument(
        "--force",
        nargs="?",
        const=True,
        type=lambda x: str(x).lower() not in ("false", "0", "no"),
        default=False,
    )
    ap.add_argument("--output_dir", required=True)
    args = ap.parse_args()

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    suffix = "_no_artifacts" if args.exclude_artifacts else ""
    out_file = out_dir / f"cosmic_v{args.cosmic_version}_sbs96_{args.genome}{suffix}.tsv"
    manifest_file = out_dir / f"cosmic_v{args.cosmic_version}_sbs96_{args.genome}{suffix}_manifest.json"

    if out_file.is_file() and manifest_file.is_file() and not args.force:
        cached = json.loads(manifest_file.read_text(encoding="utf-8"))
        if hashlib.sha256(out_file.read_bytes()).hexdigest() == cached.get("sha256"):
            cached["cached"] = True
            emit(cached)
            return

    candidates = [args.source_url] if args.source_url else COSMIC_URLS.get((args.cosmic_version, args.genome), [])
    raw_bytes = None
    used_url = None
    last_err = None
    for url in candidates:
        try:
            raw_bytes = _http_get_bytes(url)
            used_url = url
            break
        except Exception as exc:
            last_err = exc
    if raw_bytes is None or used_url is None:
        fail(f"Failed to download COSMIC SBS96 matrix ({args.cosmic_version} {args.genome}): {last_err}")

    if raw_bytes[:2] == b"\x1f\x8b" or used_url.lower().endswith(".gz"):
        raw_bytes = gzip.decompress(raw_bytes)
    tmp_raw = out_dir / "_tmp_cosmic_raw.tsv"
    tmp_raw.write_bytes(raw_bytes)
    try:
        df = pd.read_csv(tmp_raw, sep="\t", encoding="utf-8")
    finally:
        if tmp_raw.exists():
            tmp_raw.unlink()

    if df.shape[1] < 2:
        fail("COSMIC signature file has fewer than 2 columns")

    type_col = "Type" if "Type" in df.columns else df.columns[0]
    channels = all_sbs96_channels()
    parsed_types: list[str] = []
    for val in df[type_col].astype(str):
        s = val.strip()
        if s in channels:
            parsed_types.append(s)
        elif "[" in s and ">" in s and len(s) >= 7:
            c5 = s[0]
            ref = s[2]
            alt = s[4]
            c3 = s[6]
            parsed_types.append(canonical_sbs96(ref, alt, c5 + ref + c3) or s)
        else:
            parsed_types.append(s)
    df[type_col] = parsed_types
    df = df.set_index(type_col)

    matched = [ch for ch in channels if ch in df.index]
    if len(matched) < 96:
        fail(f"COSMIC matrix matched only {len(matched)}/96 canonical SBS96 channels")

    df = df.loc[channels]
    sig_cols = [c for c in df.columns]
    removed_artifacts: list[str] = []
    if args.exclude_artifacts:
        kept_cols = []
        for c in sig_cols:
            if str(c).strip() in ARTIFACT_SIGNATURES:
                removed_artifacts.append(str(c))
            else:
                kept_cols.append(c)
        df = df[kept_cols]
        sig_cols = kept_cols

    if not sig_cols:
        fail("Zero reference signature columns remain after filtering")

    df = df.apply(pd.to_numeric, errors="coerce").fillna(0.0)
    out_df = df.reset_index().rename(columns={type_col: "Type"})
    out_df.to_csv(out_file, sep="\t", index=False, encoding="utf-8")

    sha256_hex = hashlib.sha256(out_file.read_bytes()).hexdigest()
    art_path = write_artifact(
        out_file,
        tool="gen_fetch_signatures",
        title=f"COSMIC v{args.cosmic_version} SBS96 reference signatures ({args.genome})",
        skill="genomics-signatures-cnv",
        parameters={
            "genome": args.genome,
            "cosmic_version": args.cosmic_version,
            "exclude_artifacts": bool(args.exclude_artifacts),
        },
        shape=out_df.shape,
    )

    payload = {
        "tool": "gen_fetch_signatures",
        "genome": args.genome,
        "cosmic_version": args.cosmic_version,
        "exclude_artifacts": bool(args.exclude_artifacts),
        "n_signatures": len(sig_cols),
        "n_artifacts_removed": len(removed_artifacts),
        "n_channels": 96,
        "source_url": used_url,
        "output_path": str(out_file.resolve()),
        "sha256": sha256_hex,
        "cached": False,
        "downloaded_at": datetime.now(timezone.utc).isoformat(),
        "manifest_path": str(manifest_file.resolve()),
        "artifacts": [art_path],
        "notes": [f"Pass --ref_signatures {out_file} to gen_signatures"],
    }
    manifest_file.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    emit(payload)


if __name__ == "__main__":
    main()
