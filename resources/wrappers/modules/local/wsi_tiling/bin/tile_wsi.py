#!/usr/bin/env python3
"""Container-friendly WSI tiler emitting pure TSV + JSON (never .h5path).

Supports pyramidal TIFF / OME-TIFF / SVS (via tifffile) and standard RGB PNG/JPG
images (via Pillow). Enforces exact integer downsample ratios to avoid silent
coordinate drift, computes luminance tissue masks, Laplacian-variance sharpness,
and optional Reinhard stain normalization.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import re
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

import numpy as np


def _is_exact_integer(value: float, tol: float = 1e-3) -> bool:
    return math.isfinite(value) and value >= 1.0 and abs(value - round(value)) <= tol


def _parse_ome_mpp(xml_text: str) -> tuple[float | None, float | None]:
    try:
        root = ET.fromstring(xml_text)
    except ET.ParseError:
        return None, None
    for elem in root.iter():
        if elem.tag.endswith("Pixels"):
            px = elem.attrib.get("PhysicalSizeX")
            py = elem.attrib.get("PhysicalSizeY")
            ux = elem.attrib.get("PhysicalSizeXUnit", "µm")
            uy = elem.attrib.get("PhysicalSizeYUnit", "µm")
            sx = 1000.0 if ux == "mm" else (1e-3 if ux == "nm" else 1.0)
            sy = 1000.0 if uy == "mm" else (1e-3 if uy == "nm" else 1.0)
            return (float(px) * sx if px else None), (float(py) * sy if py else None)
    return None, None


def _parse_aperio_mpp(desc: str) -> tuple[float | None, float | None]:
    m = re.search(r"\bMPP\s*=\s*([0-9]+(?:\.[0-9]+)?)", desc)
    if m:
        v = float(m.group(1))
        return v, v
    return None, None


def _to_rgb_uint8(arr: np.ndarray) -> np.ndarray:
    a = np.asarray(arr)
    if a.ndim == 2:
        a = np.stack([a, a, a], axis=-1)
    elif a.ndim == 3 and a.shape[0] in (3, 4) and a.shape[-1] not in (3, 4):
        a = np.moveaxis(a, 0, -1)
    if a.ndim != 3 or a.shape[-1] < 3:
        raise ValueError(f"Expected 2D or RGB 3D image array, got shape {a.shape}")
    a = a[..., :3]
    if a.dtype == np.uint8:
        return a
    a_f = a.astype(np.float64)
    hi = float(np.nanmax(a_f)) if a_f.size else 1.0
    if hi <= 1.0:
        a_f = a_f * 255.0
    elif hi > 255.0:
        a_f = (a_f / hi) * 255.0
    return np.clip(a_f, 0, 255).astype(np.uint8)


def _load_image_level(path: Path, level: int) -> tuple[np.ndarray, int, float | None, float | None]:
    low = path.name.lower()
    if low.endswith(".h5path"):
        raise ValueError("Refusing to read .h5path file directly due to unsafe dynamic evaluation behavior.")

    if low.endswith((".tif", ".tiff", ".svs")):
        import tifffile

        with tifffile.TiffFile(str(path)) as tif:
            series = tif.series[0]
            levels = series.levels if getattr(series, "levels", None) else [series]
            if level < 0 or level >= len(levels):
                raise ValueError(f"Requested level {level} out of range (0..{len(levels) - 1})")
            base_arr_shape = levels[0].shape
            lvl_arr = levels[level].asarray()
            axes = str(series.axes)
            y_idx = axes.find("Y")
            x_idx = axes.find("X")
            base_w = int(base_arr_shape[x_idx]) if x_idx != -1 else int(base_arr_shape[1])
            base_h = int(base_arr_shape[y_idx]) if y_idx != -1 else int(base_arr_shape[0])
            rgb = _to_rgb_uint8(lvl_arr)
            ds_x = base_w / rgb.shape[1]
            ds_y = base_h / rgb.shape[0]
            if not (_is_exact_integer(ds_x) and _is_exact_integer(ds_y) and round(ds_x) == round(ds_y)):
                raise ValueError(
                    f"Level {level} has non-integer downsample ({ds_x:.4f}, {ds_y:.4f}); "
                    "select level 0 or an exact integer pyramid level to avoid coordinate shift."
                )
            mpp_x, mpp_y = (None, None)
            if tif.ome_metadata:
                mpp_x, mpp_y = _parse_ome_mpp(tif.ome_metadata)
            if mpp_x is None:
                desc = str(getattr(tif.pages[0], "description", "") or "")
                mpp_x, mpp_y = _parse_aperio_mpp(desc)
            return rgb, int(round(ds_x)), mpp_x, mpp_y

    if level != 0:
        raise ValueError(f"Single-level raster image '{path.name}' only supports level=0 (got {level})")
    from PIL import Image

    with Image.open(path) as img:
        rgb = np.asarray(img.convert("RGB"), dtype=np.uint8)
    return rgb, 1, None, None


def _reinhard_normalize(tile: np.ndarray) -> np.ndarray:
    """Lightweight Reinhard-style RGB-channel target normalization for H&E tiles."""
    # Reference H&E tissue means & stds in RGB space (empirical TCGA H&E baseline)
    target_mean = np.array([182.0, 128.0, 165.0], dtype=np.float64)
    target_std = np.array([34.0, 42.0, 32.0], dtype=np.float64)
    arr = tile.astype(np.float64)
    src_mean = arr.mean(axis=(0, 1))
    src_std = arr.std(axis=(0, 1))
    safe_std = np.where(src_std > 1e-3, src_std, 1.0)
    normed = (arr - src_mean) / safe_std * target_std + target_mean
    return np.clip(normed, 0, 255).astype(np.uint8)


def _laplacian_variance(gray: np.ndarray) -> float:
    if gray.shape[0] < 3 or gray.shape[1] < 3:
        return 0.0
    lap = (
        -4.0 * gray[1:-1, 1:-1]
        + gray[:-2, 1:-1]
        + gray[2:, 1:-1]
        + gray[1:-1, :-2]
        + gray[1:-1, 2:]
    )
    return float(np.var(lap))


def main() -> None:
    parser = argparse.ArgumentParser(description="Tile WSI/OME-TIFF/RGB image into pure TSV + JSON.")
    parser.add_argument("--input", required=True, help="Input slide image path")
    parser.add_argument("--slide-id", required=True, help="Slide identifier")
    parser.add_argument("--tile-size-px", type=int, default=256, help="Tile width/height in pixels at chosen level")
    parser.add_argument("--stride-px", type=int, default=None, help="Tile stride in pixels (defaults to tile-size-px)")
    parser.add_argument("--level", type=int, default=0, help="Exact integer pyramid level (default 0)")
    parser.add_argument("--mpp", type=float, default=None, help="Override physical level-0 microns per pixel")
    parser.add_argument("--min-tissue-frac", type=float, default=0.10, help="Minimum tissue fraction to emit tile")
    parser.add_argument("--stain-norm", choices=["none", "reinhard"], default="none")
    parser.add_argument("--save-tiles-dir", default=None, help="Optional directory to save emitted PNG tiles")
    parser.add_argument("--out-tsv", required=True, help="Output tiles TSV path")
    parser.add_argument("--out-json", required=True, help="Output tiling summary JSON path")
    args = parser.parse_args()

    if args.tile_size_px <= 0:
        raise ValueError("--tile-size-px must be > 0")
    stride = args.stride_px if args.stride_px is not None else args.tile_size_px
    if stride <= 0:
        raise ValueError("--stride-px must be > 0")
    if args.mpp is not None and args.mpp <= 0:
        raise ValueError(f"--mpp must be positive (got {args.mpp})")
    if not (0.0 <= args.min_tissue_frac <= 1.0):
        raise ValueError(f"--min-tissue-frac must be in [0, 1] (got {args.min_tissue_frac})")
    if "/" in args.slide_id or "\\" in args.slide_id or ".." in args.slide_id:
        raise ValueError(f"Unsafe --slide-id containing path separator or traversal: {args.slide_id!r}")

    in_path = Path(args.input)
    rgb, downsample, hdr_mpp_x, hdr_mpp_y = _load_image_level(in_path, args.level)
    mpp_x = args.mpp if args.mpp is not None else (hdr_mpp_x if hdr_mpp_x is not None else 1.0)
    mpp_y = args.mpp if args.mpp is not None else (hdr_mpp_y if hdr_mpp_y is not None else 1.0)
    mpp_source = "cli_override" if args.mpp is not None else ("image_header" if hdr_mpp_x is not None else "fallback_1um_px")

    h, w, _ = rgb.shape
    tiles_dir = Path(args.save_tiles_dir) if args.save_tiles_dir else None
    if tiles_dir:
        tiles_dir.mkdir(parents=True, exist_ok=True)
        from PIL import Image

    rows: list[dict[str, Any]] = []
    n_grid_total = 0
    tile_idx = 0

    for y in range(0, max(1, h - args.tile_size_px + 1), stride):
        if y + args.tile_size_px > h:
            continue
        for x in range(0, max(1, w - args.tile_size_px + 1), stride):
            if x + args.tile_size_px > w:
                continue
            n_grid_total += 1
            patch = rgb[y : y + args.tile_size_px, x : x + args.tile_size_px]
            gray = 0.299 * patch[..., 0] + 0.587 * patch[..., 1] + 0.114 * patch[..., 2]
            blank_mask = gray >= 225.0
            dark_artifact = gray <= 15.0
            tissue_mask = (~blank_mask) & (~dark_artifact)
            tissue_frac = float(np.mean(tissue_mask))
            blank_frac = float(np.mean(blank_mask))
            if tissue_frac < args.min_tissue_frac:
                continue

            # Compute sharpness on the raw tile BEFORE stain normalization so contrast
            # stretching cannot artificially inflate Laplacian variance on blurry tiles.
            blur_score = _laplacian_variance(gray)
            if args.stain_norm == "reinhard":
                patch = _reinhard_normalize(patch)
            tile_id = f"{args.slide_id}_L{args.level}_x{x}_y{y}"
            tile_path_str = ""
            if tiles_dir:
                tile_file = tiles_dir / f"{tile_id}.png"
                Image.fromarray(patch).save(tile_file)
                tile_path_str = str(tile_file)

            # Center coordinate in level-0 physical microns
            cx_lvl0 = (x + args.tile_size_px / 2.0) * downsample
            cy_lvl0 = (y + args.tile_size_px / 2.0) * downsample

            rows.append(
                {
                    "slide_id": args.slide_id,
                    "tile_id": tile_id,
                    "x_px": int(x * downsample),
                    "y_px": int(y * downsample),
                    "x_um": round(cx_lvl0 * mpp_x, 4),
                    "y_um": round(cy_lvl0 * mpp_y, 4),
                    "level": int(args.level),
                    "downsample": int(downsample),
                    "tissue_frac": round(tissue_frac, 4),
                    "blank_frac": round(blank_frac, 4),
                    "blur_score": round(blur_score, 4),
                    "mean_r": round(float(patch[..., 0].mean()), 3),
                    "mean_g": round(float(patch[..., 1].mean()), 3),
                    "mean_b": round(float(patch[..., 2].mean()), 3),
                    "tile_path": tile_path_str,
                }
            )
            tile_idx += 1

    out_tsv = Path(args.out_tsv)
    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "slide_id",
        "tile_id",
        "x_px",
        "y_px",
        "x_um",
        "y_um",
        "level",
        "downsample",
        "tissue_frac",
        "blank_frac",
        "blur_score",
        "mean_r",
        "mean_g",
        "mean_b",
        "tile_path",
    ]
    with open(out_tsv, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    summary = {
        "status": "ok",
        "slide_id": args.slide_id,
        "input": str(in_path.resolve()),
        "width_px_level": int(w),
        "height_px_level": int(h),
        "level": int(args.level),
        "downsample": int(downsample),
        "mpp_x": mpp_x,
        "mpp_y": mpp_y,
        "mpp_source": mpp_source,
        "tile_size_px": int(args.tile_size_px),
        "stride_px": int(stride),
        "stain_norm": args.stain_norm,
        "n_grid_candidates": int(n_grid_total),
        "n_tiles_emitted": int(len(rows)),
        "out_tsv": str(out_tsv),
    }
    out_json = Path(args.out_json)
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
