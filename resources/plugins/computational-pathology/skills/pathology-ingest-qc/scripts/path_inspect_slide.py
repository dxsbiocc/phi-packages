#!/usr/bin/env python3
"""Inspect DICOM-SM, OME-TIFF, pyramidal TIFF/SVS, or raster pathology images."""

from __future__ import annotations

import json
import math
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

import click

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "lib"))
from _common import emit, handle_errors  # noqa: E402

SKILL_NAME = "pathology-ingest-qc"
DICOM_PHI_TAGS = ("PatientName", "PatientBirthDate", "PatientAddress", "PatientTelephoneNumbers")
SAFE_ANON_VALUES = {"", "ANONYMOUS", "ANON", "DEIDENTIFIED", "REDACTED", "NONE", "UNKNOWN"}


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
            scale_x = 1000.0 if ux == "mm" else (1e-3 if ux == "nm" else 1.0)
            scale_y = 1000.0 if uy == "mm" else (1e-3 if uy == "nm" else 1.0)
            try:
                mx = float(px) * scale_x if px not in (None, "") else None
                my = float(py) * scale_y if py not in (None, "") else None
            except ValueError:
                return None, None
            mpp_x = mx if (mx is not None and math.isfinite(mx) and mx > 0) else None
            mpp_y = my if (my is not None and math.isfinite(my) and my > 0) else None
            return mpp_x, mpp_y
    return None, None


def _parse_aperio_mpp(description: str) -> tuple[float | None, float | None]:
    match = re.search(r"\bMPP\s*=\s*([0-9]+(?:\.[0-9]+)?)", description)
    if match:
        val = float(match.group(1))
        return val, val
    return None, None


def _inspect_tiff(path: Path) -> dict[str, Any]:
    import tifffile

    with tifffile.TiffFile(str(path)) as tif:
        series = tif.series[0]
        base_shape = tuple(int(x) for x in series.shape)
        axes = str(series.axes)
        levels_raw = series.levels if getattr(series, "levels", None) else [series]

        # Extract height/width indices from axes
        y_idx = axes.find("Y")
        x_idx = axes.find("X")
        base_h = base_shape[y_idx] if y_idx != -1 else base_shape[0]
        base_w = base_shape[x_idx] if x_idx != -1 else base_shape[1]

        levels: list[dict[str, Any]] = []
        fractional_levels: list[int] = []
        for idx, lvl in enumerate(levels_raw):
            lshape = tuple(int(x) for x in lvl.shape)
            lh = lshape[y_idx] if y_idx != -1 and y_idx < len(lshape) else lshape[0]
            lw = lshape[x_idx] if x_idx != -1 and x_idx < len(lshape) else lshape[1]
            ds_x = base_w / lw if lw > 0 else float("nan")
            ds_y = base_h / lh if lh > 0 else float("nan")
            is_int = _is_exact_integer(ds_x) and _is_exact_integer(ds_y) and round(ds_x) == round(ds_y)
            if not is_int:
                fractional_levels.append(idx)
            levels.append(
                {
                    "level": idx,
                    "width_px": lw,
                    "height_px": lh,
                    "downsample_x": round(ds_x, 6),
                    "downsample_y": round(ds_y, 6),
                    "is_integer_downsample": is_int,
                }
            )

        mpp_x: float | None = None
        mpp_y: float | None = None
        if tif.ome_metadata:
            mpp_x, mpp_y = _parse_ome_mpp(tif.ome_metadata)

        page0 = tif.pages[0]
        desc = str(getattr(page0, "description", "") or "")
        if mpp_x is None and desc:
            mpp_x, mpp_y = _parse_aperio_mpp(desc)

        if mpp_x is None and "XResolution" in page0.tags and "YResolution" in page0.tags:
            xres = page0.tags["XResolution"].value
            yres = page0.tags["YResolution"].value
            unit_tag = page0.tags.get("ResolutionUnit")
            unit_val = int(unit_tag.value) if unit_tag is not None else 1
            xr = (xres[0] / xres[1]) if isinstance(xres, tuple) and xres[1] else float(xres or 0)
            yr = (yres[0] / yres[1]) if isinstance(yres, tuple) and yres[1] else float(yres or 0)
            if xr > 0 and yr > 0:
                if unit_val == 3:  # centimeter -> 10,000 um
                    mpp_x = 10000.0 / xr
                    mpp_y = 10000.0 / yr
                elif unit_val == 2:  # inch -> 25,400 um
                    mpp_x = 25400.0 / xr
                    mpp_y = 25400.0 / yr

        return {
            "format": "ome-tiff" if tif.is_ome else ("aperio-svs" if path.suffix.lower() == ".svs" else "tiff"),
            "axes": axes,
            "dtype": str(series.dtype),
            "width_px": base_w,
            "height_px": base_h,
            "mpp_x": round(mpp_x, 6) if mpp_x is not None else None,
            "mpp_y": round(mpp_y, 6) if mpp_y is not None else None,
            "n_levels": len(levels),
            "levels": levels,
            "fractional_downsample_levels": fractional_levels,
            "phi_warnings": [],
        }


def _inspect_dicom(path: Path) -> dict[str, Any]:
    import pydicom

    dcm_files = sorted(p for p in path.iterdir() if p.is_file() and p.suffix.lower() == ".dcm") if path.is_dir() else [path]
    if not dcm_files:
        raise ValueError(f"No .dcm files found in {path}")

    levels_raw: list[tuple[int, int, float | None, float | None, str]] = []
    phi_warnings: list[str] = []
    seen_phi: set[str] = set()
    modality = ""
    series_uid = ""
    sop_class = ""

    for dcm in dcm_files:
        ds = pydicom.dcmread(str(dcm), stop_before_pixels=True)
        modality = modality or str(getattr(ds, "Modality", "") or "")
        series_uid = series_uid or str(getattr(ds, "SeriesInstanceUID", "") or "")
        sop_class = sop_class or str(getattr(ds, "SOPClassUID", "") or "")

        for tag in DICOM_PHI_TAGS:
            val = str(getattr(ds, tag, "") or "").strip()
            if val and val.upper() not in SAFE_ANON_VALUES and not re.match(r"^(?:TCGA|CPTAC|IDC)-", val, re.I):
                if tag not in seen_phi:
                    seen_phi.add(tag)
                    phi_warnings.append(
                        f"DICOM tag '{tag}' contains a non-empty value; verify de-identification before sharing or exporting."
                    )

        img_type = [str(x).upper() for x in getattr(ds, "ImageType", [])]
        if any(tok in img_type for tok in ("LABEL", "OVERVIEW", "THUMBNAIL")):
            continue

        w = int(getattr(ds, "TotalPixelMatrixColumns", getattr(ds, "Columns", 0)) or 0)
        h = int(getattr(ds, "TotalPixelMatrixRows", getattr(ds, "Rows", 0)) or 0)
        mpp_x: float | None = None
        mpp_y: float | None = None
        shared = getattr(ds, "SharedFunctionalGroupsSequence", None)
        if shared and len(shared) > 0:
            pm = getattr(shared[0], "PixelMeasuresSequence", None)
            if pm and len(pm) > 0 and hasattr(pm[0], "PixelSpacing"):
                ps = pm[0].PixelSpacing
                mpp_y = float(ps[0]) * 1000.0
                mpp_x = float(ps[1]) * 1000.0
        elif hasattr(ds, "PixelSpacing"):
            ps = ds.PixelSpacing
            mpp_y = float(ps[0]) * 1000.0
            mpp_x = float(ps[1]) * 1000.0
        if w > 0 and h > 0:
            levels_raw.append((w, h, mpp_x, mpp_y, dcm.name))

    if not levels_raw:
        raise ValueError(f"No primary pixel-matrix DICOM instances found in {path}")

    levels_raw.sort(key=lambda item: item[0] * item[1], reverse=True)
    base_w, base_h, base_mpp_x, base_mpp_y, _ = levels_raw[0]
    levels: list[dict[str, Any]] = []
    fractional_levels: list[int] = []
    for idx, (lw, lh, mx, my, fname) in enumerate(levels_raw):
        ds_x = base_w / lw
        ds_y = base_h / lh
        is_int = _is_exact_integer(ds_x) and _is_exact_integer(ds_y) and round(ds_x) == round(ds_y)
        if not is_int:
            fractional_levels.append(idx)
        levels.append(
            {
                "level": idx,
                "file": fname,
                "width_px": lw,
                "height_px": lh,
                "mpp_x": round(mx, 6) if mx is not None else None,
                "mpp_y": round(my, 6) if my is not None else None,
                "downsample_x": round(ds_x, 6),
                "downsample_y": round(ds_y, 6),
                "is_integer_downsample": is_int,
            }
        )

    return {
        "format": "dicom-sm",
        "modality": modality,
        "series_instance_uid": series_uid,
        "sop_class_uid": sop_class,
        "width_px": base_w,
        "height_px": base_h,
        "mpp_x": round(base_mpp_x, 6) if base_mpp_x is not None else None,
        "mpp_y": round(base_mpp_y, 6) if base_mpp_y is not None else None,
        "n_levels": len(levels),
        "levels": levels,
        "fractional_downsample_levels": fractional_levels,
        "phi_warnings": phi_warnings,
    }


def _inspect_raster(path: Path) -> dict[str, Any]:
    from PIL import Image

    with Image.open(path) as img:
        w, h = img.size
        mode = img.mode
    return {
        "format": path.suffix.lstrip(".").lower() or "raster",
        "mode": mode,
        "width_px": int(w),
        "height_px": int(h),
        "mpp_x": None,
        "mpp_y": None,
        "n_levels": 1,
        "levels": [
            {
                "level": 0,
                "width_px": int(w),
                "height_px": int(h),
                "downsample_x": 1.0,
                "downsample_y": 1.0,
                "is_integer_downsample": True,
            }
        ],
        "fractional_downsample_levels": [],
        "phi_warnings": [],
    }


@click.command()
@click.option("--input", "input_path", required=True, type=click.Path(exists=True))
@click.option("--output", "output_path", default=None, type=click.Path(dir_okay=False))
@handle_errors
def main(input_path: str, output_path: str | None) -> None:
    p = Path(input_path)
    low = p.name.lower()
    if low.endswith(".h5path"):
        raise ValueError(
            "Refusing to open .h5path file directly: PathML .h5path containers can trigger unsafe dynamic evaluation. "
            "Export slides/tiles to TIFF/DICOM/TSV/Parquet first."
        )

    if p.is_dir() or low.endswith(".dcm"):
        report = _inspect_dicom(p)
    elif low.endswith((".tif", ".tiff", ".svs")):
        report = _inspect_tiff(p)
    else:
        report = _inspect_raster(p)

    warnings = list(report.get("phi_warnings", []))
    if report["mpp_x"] is None or report["mpp_y"] is None:
        warnings.append(
            "Physical pixel size (MPP) is missing from image headers; supply --mpp explicitly before spatial registration."
        )
    if report["fractional_downsample_levels"]:
        warnings.append(
            f"Pyramid level(s) {report['fractional_downsample_levels']} have non-integer downsample ratios; "
            "tile at level 0 or an exact integer level to avoid silent coordinate shift."
        )

    payload: dict[str, Any] = {
        "status": "ok",
        "input": str(p.resolve()),
        **report,
        "warnings": warnings,
    }
    if output_path:
        out = Path(output_path)
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        payload["report_json"] = str(out)

    emit(payload, tool="path_inspect_slide", skill=SKILL_NAME, input_path=str(p) if p.is_file() else None)


if __name__ == "__main__":
    main()
