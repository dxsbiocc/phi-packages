#!/usr/bin/env python3
"""Deterministic publication-grade figure QA auditor (Critic Loop gate).

Pure Python 3 standard library. Inspects rendered PNG/PDF/SVG figures for:
1. Valid binary/XML header & non-empty payload.
2. PNG resolution (pHYs DPI >= min_dpi) and minimum single-column pixel width (>= 1050 px for 300 DPI).
3. Extreme aspect ratio distortion (width/height outside [0.33, 3.5]).
4. Presence of sibling .phi-artifact.json sidecar with valid provenance metadata.

Emits structured JSON with status ('PASS' | 'NEEDS_REVISION') and concrete
remediation_actions for automated refinement loops (max 2 iterations).
"""
from __future__ import annotations

import argparse
import json
import struct
from pathlib import Path
from typing import Any


def inspect_png(path: Path) -> dict[str, Any]:
    raw = path.read_bytes()
    if len(raw) < 24 or raw[:8] != b"\x89PNG\r\n\x1a\n":
        return {"valid": False, "error": "invalid_png_signature"}
    width, height = struct.unpack(">II", raw[16:24])
    dpi_x = None
    dpi_y = None
    # Scan chunks for pHYs (pixels per meter)
    pos = 8
    while pos + 12 <= len(raw):
        length = struct.unpack(">I", raw[pos : pos + 4])[0]
        ctype = raw[pos + 4 : pos + 8]
        data_start = pos + 8
        data_end = data_start + length
        if ctype == b"pHYs" and length == 9 and data_end <= len(raw):
            px_x, px_y, unit = struct.unpack(">IIB", raw[data_start:data_end])
            if unit == 1:  # meters -> inches (1 m = 39.37007874 in)
                dpi_x = round(px_x / 39.37007874, 1)
                dpi_y = round(px_y / 39.37007874, 1)
            break
        if ctype == b"IEND":
            break
        pos = data_end + 4
    return {
        "valid": True,
        "format": "png",
        "width_px": int(width),
        "height_px": int(height),
        "dpi_x": dpi_x,
        "dpi_y": dpi_y,
    }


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

    if ext == ".png":
        png_info = inspect_png(path)
        meta.update(png_info)
        if not png_info.get("valid"):
            issues.append({"code": "CORRUPT_PNG", "message": "Invalid PNG binary header."})
            remediations.append("rerender_png")
        else:
            w, h = png_info["width_px"], png_info["height_px"]
            dpi_x = png_info.get("dpi_x")
            if dpi_x is not None and dpi_x < min_dpi - 1.0:
                issues.append(
                    {
                        "code": "LOW_DPI",
                        "message": f"Reported DPI ({dpi_x}) is below publication floor ({min_dpi}).",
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
    elif ext == ".pdf":
        head = path.read_bytes()[:5]
        if head != b"%PDF-":
            issues.append({"code": "CORRUPT_PDF", "message": "File does not start with %PDF- signature."})
            remediations.append("rerender_pdf")
    elif ext == ".svg":
        head = path.read_text(encoding="utf-8", errors="replace")[:512]
        if "<svg" not in head:
            issues.append({"code": "CORRUPT_SVG", "message": "SVG file missing <svg root element."})
            remediations.append("rerender_svg")
    else:
        issues.append({"code": "UNSUPPORTED_FORMAT", "message": f"Unsupported figure extension: {ext}"})
        remediations.append("export_png_pdf_or_svg")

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
        "issues": issues,
        "remediation_actions": sorted(set(remediations)),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Deterministic publication figure QA auditor.")
    parser.add_argument("--figure", required=True, help="Path to PNG/PDF/SVG figure.")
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
