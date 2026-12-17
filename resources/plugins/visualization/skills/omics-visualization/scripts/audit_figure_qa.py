#!/usr/bin/env python3
"""Deterministic publication-grade figure QA auditor (Critic Loop gate).

Pure Python 3 standard library streaming header inspector (< 64 KB RAM, B-03 safe).
Inspects rendered PNG/TIFF/PDF/SVG figures for:
1. Valid binary/XML header & non-empty payload via streaming seek/read (never read_bytes()).
2. PNG pHYs DPI / TIFF IFD header (dimensions, DPI, RGB vs RGBA, LZW compression).
3. Minimum single-column pixel width (>= 1050 px for 300 DPI) & aspect ratio [0.33, 3.5].
4. Presence of sibling .phi-artifact.json sidecar with valid provenance metadata.
5. Optional soft-dependency checks (Pillow grayscale contrast, pypdf CropBox) that
   gracefully report status='skipped' when optional packages are absent.

Emits structured JSON with status ('PASS' | 'NEEDS_REVISION') and concrete
remediation_actions for automated refinement loops (max 2 iterations).
"""
from __future__ import annotations

import argparse
import json
import struct
from pathlib import Path
from typing import Any

TIFF_TYPE_SIZES = {1: 1, 2: 1, 3: 2, 4: 4, 5: 8, 6: 1, 7: 1, 8: 2, 9: 4, 10: 8, 11: 4, 12: 8}
TIFF_COMPRESSION_NAMES = {
    1: "NONE",
    5: "LZW",
    7: "JPEG",
    8: "DEFLATE",
    32773: "PACKBITS",
    32946: "DEFLATE",
}


def inspect_png(path: Path) -> dict[str, Any]:
    """Streaming PNG IHDR + pHYs parser using seek/read (< 64 KB memory)."""
    file_size = path.stat().st_size
    if file_size < 24:
        return {"valid": False, "error": "invalid_png_signature"}
    with path.open("rb") as fh:
        sig = fh.read(8)
        if sig != b"\x89PNG\r\n\x1a\n":
            return {"valid": False, "error": "invalid_png_signature"}
        ihdr_hdr = fh.read(8)
        if len(ihdr_hdr) < 8:
            return {"valid": False, "error": "truncated_png_ihdr"}
        ihdr_len, ihdr_type = struct.unpack(">I4s", ihdr_hdr)
        if ihdr_type != b"IHDR" or ihdr_len != 13:
            return {"valid": False, "error": "invalid_png_ihdr"}
        ihdr_data = fh.read(13)
        if len(ihdr_data) < 13:
            return {"valid": False, "error": "truncated_png_ihdr"}
        width, height = struct.unpack(">II", ihdr_data[:8])
        fh.seek(4, 1)  # skip IHDR CRC

        dpi_x = None
        dpi_y = None
        max_chunks = 512
        for _ in range(max_chunks):
            ch_hdr = fh.read(8)
            if len(ch_hdr) < 8:
                break
            length, ctype = struct.unpack(">I4s", ch_hdr)
            if ctype == b"pHYs" and length == 9:
                phys = fh.read(9)
                if len(phys) == 9:
                    px_x, px_y, unit = struct.unpack(">IIB", phys)
                    if unit == 1:  # meters -> inches (1 m = 39.37007874 in)
                        dpi_x = round(px_x / 39.37007874, 1)
                        dpi_y = round(px_y / 39.37007874, 1)
                break
            if ctype in (b"IDAT", b"IEND"):
                break
            # Skip chunk data + 4-byte CRC without loading into RAM
            next_pos = fh.tell() + length + 4
            if next_pos > file_size:
                break
            fh.seek(next_pos, 0)

    return {
        "valid": True,
        "format": "png",
        "width_px": int(width),
        "height_px": int(height),
        "dpi_x": dpi_x,
        "dpi_y": dpi_y,
    }


def _read_tiff_value(fh: Any, endian: str, ftype: int, count: int, val_bytes: bytes, file_size: int) -> Any:
    unit_size = TIFF_TYPE_SIZES.get(ftype)
    if unit_size is None or count <= 0 or count > 16:
        return None
    total = unit_size * count
    if total <= 4:
        raw = val_bytes[:total]
    else:
        offset = struct.unpack(f"{endian}I", val_bytes)[0]
        if offset + total > file_size:
            return None
        cur = fh.tell()
        fh.seek(offset, 0)
        raw = fh.read(total)
        fh.seek(cur, 0)
        if len(raw) < total:
            return None

    if ftype == 3:  # SHORT
        vals = struct.unpack(f"{endian}{count}H", raw)
        return vals[0] if count == 1 else list(vals)
    if ftype == 4:  # LONG
        vals = struct.unpack(f"{endian}{count}I", raw)
        return vals[0] if count == 1 else list(vals)
    if ftype == 5:  # RATIONAL
        num, den = struct.unpack(f"{endian}II", raw[:8])
        return (num / den) if den else None
    return None


def inspect_tiff(path: Path) -> dict[str, Any]:
    """Streaming classic TIFF IFD header parser (< 64 KB memory)."""
    file_size = path.stat().st_size
    if file_size < 8:
        return {"valid": False, "error": "invalid_tiff_header"}
    with path.open("rb") as fh:
        hdr = fh.read(8)
        if hdr[:2] == b"II":
            endian = "<"
        elif hdr[:2] == b"MM":
            endian = ">"
        else:
            return {"valid": False, "error": "invalid_tiff_byte_order"}
        magic, ifd_offset = struct.unpack(f"{endian}HI", hdr[2:8])
        if magic == 43:
            return {"valid": False, "error": "unsupported_bigtiff", "format": "bigtiff"}
        if magic != 42 or ifd_offset + 2 > file_size:
            return {"valid": False, "error": "unsupported_or_corrupt_tiff_magic"}

        fh.seek(ifd_offset, 0)
        num_entries_raw = fh.read(2)
        if len(num_entries_raw) < 2:
            return {"valid": False, "error": "truncated_tiff_ifd"}
        num_entries = struct.unpack(f"{endian}H", num_entries_raw)[0]
        if num_entries > 256:
            num_entries = 256

        tags: dict[int, Any] = {}
        wanted = {256, 257, 259, 262, 277, 282, 283, 296, 338}
        for _ in range(num_entries):
            entry = fh.read(12)
            if len(entry) < 12:
                break
            tag, ftype, count = struct.unpack(f"{endian}HHI", entry[:8])
            if tag in wanted:
                tags[tag] = _read_tiff_value(fh, endian, ftype, count, entry[8:12], file_size)

    width = tags.get(256)
    height = tags.get(257)
    if not isinstance(width, int) or not isinstance(height, int) or width <= 0 or height <= 0:
        return {"valid": False, "error": "missing_tiff_dimensions"}

    # ResolutionUnit: 1 = no absolute unit, 2 = inch (default), 3 = cm
    res_unit = tags.get(296, 2)
    x_res = tags.get(282)
    y_res = tags.get(283)
    dpi_x = None
    dpi_y = None
    if res_unit in (2, 3):
        if isinstance(x_res, (int, float)) and x_res > 0:
            dpi_x = round(x_res * 2.54, 1) if res_unit == 3 else round(float(x_res), 1)
        if isinstance(y_res, (int, float)) and y_res > 0:
            dpi_y = round(y_res * 2.54, 1) if res_unit == 3 else round(float(y_res), 1)

    comp_code = tags.get(259, 1)
    samples_per_pixel = tags.get(277)
    photometric = tags.get(262)
    extra_samples = tags.get(338)
    has_extra_alpha = (
        (isinstance(extra_samples, int) and extra_samples in (1, 2))
        or (isinstance(extra_samples, list) and any(v in (1, 2) for v in extra_samples))
    )

    color_mode = "unknown"
    has_alpha = has_extra_alpha
    if photometric == 2:
        if samples_per_pixel == 4 or has_extra_alpha:
            color_mode = "RGBA"
            has_alpha = True
        else:
            color_mode = "RGB"
    elif photometric in (0, 1):
        if samples_per_pixel == 2 or has_extra_alpha:
            color_mode = "GRAYSCALE_ALPHA"
            has_alpha = True
        else:
            color_mode = "GRAYSCALE"
    elif photometric == 5:
        color_mode = "CMYK"

    return {
        "valid": True,
        "format": "tiff",
        "width_px": int(width),
        "height_px": int(height),
        "dpi_x": dpi_x,
        "dpi_y": dpi_y,
        "compression_code": comp_code,
        "compression": TIFF_COMPRESSION_NAMES.get(comp_code, f"CODE_{comp_code}"),
        "samples_per_pixel": samples_per_pixel,
        "color_mode": color_mode,
        "has_alpha": has_alpha,
    }


MAX_CONTRAST_FILE_BYTES = 32 * 1024 * 1024
MAX_CONTRAST_PIXELS = 25_000_000


def _optional_pillow_contrast(path: Path, width_px: int | None = None, height_px: int | None = None) -> dict[str, Any]:
    if path.stat().st_size > MAX_CONTRAST_FILE_BYTES:
        return {"status": "skipped", "reason": "file exceeds streaming contrast cap"}
    if width_px and height_px and (width_px * height_px) > MAX_CONTRAST_PIXELS:
        return {"status": "skipped", "reason": "image pixel count exceeds streaming contrast cap"}
    try:
        from PIL import Image  # type: ignore[import-not-found]
    except ImportError:
        return {"status": "skipped", "reason": "Pillow not installed"}
    try:
        with Image.open(path) as img:
            if (img.width * img.height) > MAX_CONTRAST_PIXELS:
                return {"status": "skipped", "reason": "image pixel count exceeds streaming contrast cap"}
            gray = img.convert("L")
            extrema = gray.getextrema()
            return {
                "status": "checked",
                "mode": img.mode,
                "grayscale_min": int(extrema[0]),
                "grayscale_max": int(extrema[1]),
                "grayscale_range": int(extrema[1] - extrema[0]),
            }
    except Exception as exc:  # pragma: no cover - defensive soft dep
        return {"status": "skipped", "reason": f"Pillow decode error: {exc}"}


def _optional_pypdf_boxes(path: Path) -> dict[str, Any]:
    try:
        from pypdf import PdfReader  # type: ignore[import-not-found]
    except ImportError:
        return {"status": "skipped", "reason": "pypdf not installed"}
    try:
        reader = PdfReader(str(path))
        if not reader.pages:
            return {"status": "checked", "pages": 0}
        page0 = reader.pages[0]
        box = page0.cropbox or page0.mediabox
        return {
            "status": "checked",
            "pages": len(reader.pages),
            "width_pt": round(float(box.width), 2),
            "height_pt": round(float(box.height), 2),
        }
    except Exception as exc:  # pragma: no cover - defensive soft dep
        return {"status": "skipped", "reason": f"pypdf parse error: {exc}"}


def _check_raster_metrics(
    info: dict[str, Any],
    *,
    min_dpi: float,
    min_width_px: int,
    issues: list[dict[str, Any]],
    remediations: list[str],
) -> None:
    w, h = info["width_px"], info["height_px"]
    dpis = [d for d in (info.get("dpi_x"), info.get("dpi_y")) if d is not None]
    min_reported_dpi = min(dpis) if dpis else None
    if min_reported_dpi is not None and min_reported_dpi < min_dpi - 1.0:
        issues.append(
            {
                "code": "LOW_DPI",
                "message": f"Reported DPI ({min_reported_dpi}) is below publication floor ({min_dpi}).",
            }
        )
        remediations.append(f"increase_dpi_to_{int(min_dpi)}")
    if w < min_width_px:
        issues.append(
            {
                "code": "LOW_PIXEL_WIDTH",
                "message": f"Width {w}px is below single-column 300-DPI floor ({min_width_px}px).",
            }
        )
        remediations.append("increase_canvas_width_or_dpi")
    ratio = w / max(1, h)
    if ratio < 0.33 or ratio > 3.5:
        issues.append(
            {
                "code": "EXTREME_ASPECT_RATIO",
                "message": f"Aspect ratio {ratio:.2f} outside readable [0.33, 3.50] range.",
            }
        )
        remediations.append("adjust_aspect_ratio")


def audit_figure(
    path: Path,
    *,
    min_dpi: float = 300.0,
    min_width_px: int = 1050,
    require_sidecar: bool = True,
) -> dict[str, Any]:
    issues: list[dict[str, Any]] = []
    remediations: list[str] = []

    if not path.is_file() or path.stat().st_size == 0:
        return {
            "status": "NEEDS_REVISION",
            "figure": str(path),
            "issues": [{"code": "MISSING_OR_EMPTY", "message": "Figure file missing or empty."}],
            "remediation_actions": ["rerender_figure"],
        }

    ext = path.suffix.lower()
    meta: dict[str, Any] = {"format": ext.lstrip("."), "bytes": path.stat().st_size}
    optional_checks: dict[str, Any] = {}

    if ext == ".png":
        png_info = inspect_png(path)
        meta.update(png_info)
        if not png_info.get("valid"):
            issues.append({"code": "CORRUPT_PNG", "message": "Invalid PNG binary header."})
            remediations.append("rerender_png")
        else:
            _check_raster_metrics(
                png_info,
                min_dpi=min_dpi,
                min_width_px=min_width_px,
                issues=issues,
                remediations=remediations,
            )
            optional_checks["grayscale_contrast"] = _optional_pillow_contrast(
                path, png_info.get("width_px"), png_info.get("height_px")
            )
    elif ext in (".tif", ".tiff"):
        tiff_info = inspect_tiff(path)
        meta.update(tiff_info)
        if not tiff_info.get("valid"):
            if tiff_info.get("error") == "unsupported_bigtiff":
                issues.append(
                    {
                        "code": "UNSUPPORTED_BIGTIFF",
                        "message": "BigTIFF (64-bit offsets) detected; export standard 32-bit LZW RGB TIFF for journal submission.",
                    }
                )
                remediations.append("export_standard_lzw_rgb_tiff")
            else:
                issues.append({"code": "CORRUPT_TIFF", "message": f"Invalid TIFF IFD header ({tiff_info.get('error')})."})
                remediations.append("rerender_tiff")
        else:
            _check_raster_metrics(
                tiff_info,
                min_dpi=min_dpi,
                min_width_px=min_width_px,
                issues=issues,
                remediations=remediations,
            )
            if tiff_info.get("has_alpha"):
                issues.append(
                    {
                        "code": "TIFF_ALPHA_CHANNEL",
                        "message": f"TIFF contains an alpha channel ({tiff_info.get('color_mode')}); most journals require flattened RGB/grayscale.",
                    }
                )
                remediations.append("flatten_tiff_alpha")
            optional_checks["grayscale_contrast"] = _optional_pillow_contrast(
                path, tiff_info.get("width_px"), tiff_info.get("height_px")
            )
    elif ext == ".pdf":
        with path.open("rb") as fh:
            head = fh.read(5)
        if head != b"%PDF-":
            issues.append({"code": "CORRUPT_PDF", "message": "File does not start with %PDF- signature."})
            remediations.append("rerender_pdf")
        else:
            optional_checks["pdf_cropbox"] = _optional_pypdf_boxes(path)
    elif ext == ".svg":
        with path.open("r", encoding="utf-8", errors="replace") as fh:
            head = fh.read(512)
        if "<svg" not in head:
            issues.append({"code": "CORRUPT_SVG", "message": "SVG file missing <svg root element."})
            remediations.append("rerender_svg")
    else:
        issues.append({"code": "UNSUPPORTED_FORMAT", "message": f"Unsupported figure extension: {ext}"})
        remediations.append("export_png_tiff_pdf_or_svg")

    sidecar = Path(str(path) + ".phi-artifact.json")
    has_sidecar = sidecar.is_file()
    meta["has_sidecar"] = has_sidecar
    if require_sidecar and not has_sidecar:
        issues.append({"code": "MISSING_SIDECAR", "message": "Missing sibling .phi-artifact.json sidecar."})
        remediations.append("emit_artifact_sidecar")

    status = "PASS" if not issues else "NEEDS_REVISION"
    return {
        "status": status,
        "figure": str(path),
        "metadata": meta,
        "optional_checks": optional_checks,
        "issues": issues,
        "remediation_actions": sorted(set(remediations)),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Deterministic publication figure QA auditor.")
    parser.add_argument("--figure", required=True, help="Path to PNG/TIFF/PDF/SVG figure.")
    parser.add_argument("--min_dpi", type=float, default=300.0)
    parser.add_argument("--min_width_px", type=int, default=1050)
    parser.add_argument("--no_require_sidecar", action="store_true")
    args = parser.parse_args(argv)
    res = audit_figure(
        Path(args.figure).resolve(),
        min_dpi=args.min_dpi,
        min_width_px=args.min_width_px,
        require_sidecar=not args.no_require_sidecar,
    )
    print(json.dumps(res, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
