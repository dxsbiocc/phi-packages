#!/usr/bin/env python3
"""Container-friendly H&E Ruifrok-Johnston deconvolution and texture feature extractor.

Consumes a tiles TSV + tile PNG directory emitted by local/modules/wsi_tiling
and writes pure TSV + NPZ + JSON outputs (zero PyTorch/GPU/OpenSlide required).
"""

from __future__ import annotations

import argparse
import csv
import json
import math
from pathlib import Path
from typing import Any

import numpy as np
from PIL import Image

HE_STAIN_MATRIX = np.array(
    [
        [0.650, 0.704, 0.286],
        [0.072, 0.990, 0.105],
        [0.268, 0.570, 0.776],
    ],
    dtype=np.float64,
)
HE_STAIN_MATRIX = HE_STAIN_MATRIX / np.linalg.norm(HE_STAIN_MATRIX, axis=1, keepdims=True)
HE_DECONV_INV = np.linalg.inv(HE_STAIN_MATRIX)

FEATURE_NAMES = [
    "hema_od_mean",
    "hema_od_std",
    "hema_od_p90",
    "nuclear_area_frac",
    "eosin_od_mean",
    "eosin_od_std",
    "eosin_od_p90",
    "he_od_ratio",
    "gray_entropy",
    "grad_energy",
]


def _is_safe_name(name: str) -> bool:
    return bool(name) and "/" not in name and "\\" not in name and ".." not in name


def _extract_metrics(rgb: np.ndarray, hema_threshold: float) -> dict[str, float]:
    arr = np.asarray(rgb, dtype=np.float64)
    if arr.ndim == 2:
        arr = np.stack([arr, arr, arr], axis=-1)
    arr = arr[..., :3]

    od = -np.log10(np.clip(arr, 1.0, 255.0) / 255.0)
    stains = np.clip(od.reshape(-1, 3) @ HE_DECONV_INV, 0.0, None)
    hema = stains[:, 0]
    eosin = stains[:, 1]

    gray = 0.299 * arr[..., 0] + 0.587 * arr[..., 1] + 0.114 * arr[..., 2]
    tissue_mask = ((gray < 225.0) & (gray > 15.0)).ravel()
    if int(tissue_mask.sum()) >= 16:
        hema_t = hema[tissue_mask]
        eosin_t = eosin[tissue_mask]
    else:
        hema_t = hema
        eosin_t = eosin

    hema_mean = float(np.mean(hema_t))
    eosin_mean = float(np.mean(eosin_t))

    hist, _ = np.histogram(gray.ravel(), bins=32, range=(0.0, 256.0))
    total = float(hist.sum())
    if total > 0:
        probs = hist[hist > 0] / total
        entropy = float(-np.sum(probs * np.log2(probs)))
    else:
        entropy = 0.0

    if gray.shape[0] >= 2 and gray.shape[1] >= 2:
        gx = np.diff(gray, axis=1)
        gy = np.diff(gray, axis=0)
        grad_energy = float(0.5 * (np.mean(gx ** 2) + np.mean(gy ** 2)))
    else:
        grad_energy = 0.0

    return {
        "hema_od_mean": round(hema_mean, 5),
        "hema_od_std": round(float(np.std(hema_t)), 5),
        "hema_od_p90": round(float(np.percentile(hema_t, 90)), 5),
        "nuclear_area_frac": round(float(np.mean(hema_t >= hema_threshold)), 5),
        "eosin_od_mean": round(eosin_mean, 5),
        "eosin_od_std": round(float(np.std(eosin_t)), 5),
        "eosin_od_p90": round(float(np.percentile(eosin_t, 90)), 5),
        "he_od_ratio": round(float(hema_mean / (eosin_mean + 0.01)), 5),
        "gray_entropy": round(entropy, 5),
        "grad_energy": round(grad_energy, 5),
    }


def _find_tile_image(row: dict[str, str], tiles_dir: Path) -> Path | None:
    resolved_dir = tiles_dir.resolve()
    raw = (row.get("tile_path") or "").strip()
    if raw:
        p = Path(raw)
        if _is_safe_name(p.name):
            cand = (resolved_dir / p.name).resolve()
            if cand.is_relative_to(resolved_dir) and cand.is_file():
                return cand
    tid = (row.get("tile_id") or "").strip()
    if tid:
        if not _is_safe_name(tid):
            raise ValueError(f"Unsafe tile_id containing path separator or traversal: {tid!r}")
        for ext in (".png", ".jpg", ".jpeg", ".tif", ".tiff"):
            cand = (resolved_dir / f"{tid}{ext}").resolve()
            if cand.is_relative_to(resolved_dir) and cand.is_file():
                return cand
    return None


def main() -> None:
    parser = argparse.ArgumentParser(description="Extract Ruifrok-Johnston H&E & texture features for WSI tiles.")
    parser.add_argument("--tiles-tsv", required=True, help="Input tiles TSV table")
    parser.add_argument("--tiles-dir", required=True, help="Directory containing tile PNG images")
    parser.add_argument("--slide-id", required=True, help="Slide identifier")
    parser.add_argument("--hematoxylin-threshold", type=float, default=0.25)
    parser.add_argument("--out-tsv", required=True, help="Output tile features TSV path")
    parser.add_argument("--out-npz", required=True, help="Output z-scored tile embeddings NPZ path")
    parser.add_argument("--out-json", required=True, help="Output summary JSON path")
    args = parser.parse_args()

    if not math.isfinite(args.hematoxylin_threshold) or args.hematoxylin_threshold <= 0:
        raise ValueError(f"--hematoxylin-threshold must be a finite number > 0 (got {args.hematoxylin_threshold})")
    if not _is_safe_name(args.slide_id):
        raise ValueError(f"Unsafe --slide-id containing path separator or traversal: {args.slide_id!r}")

    tiles_tsv = Path(args.tiles_tsv)
    tiles_dir = Path(args.tiles_dir)
    if not tiles_tsv.is_file():
        raise FileNotFoundError(f"tiles_tsv does not exist: {tiles_tsv}")
    if not tiles_dir.is_dir():
        raise FileNotFoundError(f"tiles_dir does not exist: {tiles_dir}")

    with open(tiles_tsv, "r", encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        base_fields = list(reader.fieldnames or [])
        if not base_fields:
            raise ValueError(f"tiles_tsv has no header row: {tiles_tsv}")
        input_rows = list(reader)

    out_fields = list(base_fields)
    for col in FEATURE_NAMES:
        if col not in out_fields:
            out_fields.append(col)

    out_rows: list[dict[str, Any]] = []
    valid_tile_ids: list[str] = []
    valid_mat_rows: list[list[float]] = []
    seen_ids: set[str] = set()
    n_extracted = 0
    n_missing = 0

    for idx, row in enumerate(input_rows):
        tid = (row.get("tile_id") or f"{args.slide_id}_tile_{idx}").strip()
        if tid in seen_ids:
            raise ValueError(f"Duplicate tile_id in tiles_tsv: {tid!r}")
        seen_ids.add(tid)

        img_path = _find_tile_image(row, tiles_dir)
        merged = dict(row)
        if img_path is None:
            n_missing += 1
            for col in FEATURE_NAMES:
                merged[col] = ""
        else:
            n_extracted += 1
            try:
                with Image.open(img_path) as img:
                    rgb = np.asarray(img.convert("RGB"), dtype=np.uint8)
            except Exception as exc:  # noqa: BLE001
                raise ValueError(f"Failed to read tile image '{img_path}': {exc}") from exc
            metrics = _extract_metrics(rgb, hema_threshold=args.hematoxylin_threshold)
            merged.update(metrics)
            valid_tile_ids.append(tid)
            valid_mat_rows.append([metrics[col] for col in FEATURE_NAMES])
        out_rows.append(merged)

    if len(input_rows) > 0 and n_extracted == 0:
        raise FileNotFoundError(
            f"None of the {len(input_rows)} tiles in '{tiles_tsv}' could be matched to image files in '{tiles_dir}'."
        )

    out_tsv = Path(args.out_tsv)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    with open(out_tsv, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=out_fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(out_rows)

    out_npz = Path(args.out_npz)
    out_npz.parent.mkdir(parents=True, exist_ok=True)
    if valid_mat_rows:
        raw_mat = np.asarray(valid_mat_rows, dtype=np.float64)
        col_mean = np.mean(raw_mat, axis=0)
        col_std = np.std(raw_mat, axis=0)
        safe_std = np.where(np.isfinite(col_std) & (col_std > 1e-8), col_std, 1.0)
        z_mat = (raw_mat - col_mean) / safe_std
        z_mat = np.where(np.isfinite(z_mat), z_mat, 0.0).astype(np.float32)
    else:
        z_mat = np.zeros((0, len(FEATURE_NAMES)), dtype=np.float32)

    np.savez(
        out_npz,
        tile_ids=np.array(valid_tile_ids),
        embeddings=z_mat,
        feature_names=np.array(FEATURE_NAMES),
    )

    summary = {
        "status": "ok",
        "slide_id": args.slide_id,
        "deconvolution_method": "Ruifrok-Johnston-HE",
        "hematoxylin_threshold": args.hematoxylin_threshold,
        "n_tiles_total": len(input_rows),
        "n_tiles_extracted": n_extracted,
        "n_tiles_missing": n_missing,
        "n_features": len(FEATURE_NAMES),
        "feature_names": FEATURE_NAMES,
        "out_tsv": str(out_tsv),
        "out_npz": str(out_npz),
    }
    out_json = Path(args.out_json)
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
