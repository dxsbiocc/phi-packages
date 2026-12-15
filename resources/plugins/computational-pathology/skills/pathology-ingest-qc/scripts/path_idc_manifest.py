#!/usr/bin/env python3
"""Build a validated slidesheet.csv from an IDC download directory or local WSI folder."""

from __future__ import annotations

import sys
from pathlib import Path

import click
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "lib"))
from _common import detect_phi_columns, emit, handle_errors, info, read_table, write_table  # noqa: E402

SKILL_NAME = "pathology-ingest-qc"
WSI_EXTENSIONS = (".ome.tif", ".ome.tiff", ".svs", ".ndpi", ".tif", ".tiff", ".png", ".jpg", ".jpeg")


def _slide_format(path: Path) -> str:
    low = path.name.lower()
    if path.is_dir():
        return "dicom-sm-dir"
    if low.endswith((".ome.tif", ".ome.tiff")):
        return "ome-tiff"
    if low.endswith(".svs"):
        return "aperio-svs"
    if low.endswith(".ndpi"):
        return "hamamatsu-ndpi"
    if low.endswith((".tif", ".tiff")):
        return "tiff"
    if low.endswith(".dcm"):
        return "dicom-sm-file"
    return path.suffix.lstrip(".").lower() or "unknown"


def _discover_slides(root: Path) -> list[dict[str, object]]:
    """Discover DICOM series directories and standalone WSI files under root."""
    discovered: list[dict[str, object]] = []
    if not root.is_dir():
        raise FileNotFoundError(f"Input directory does not exist: {root}")

    dicom_dirs: set[Path] = set()
    for p in sorted(root.rglob("*")):
        if p.is_file() and p.suffix.lower() == ".dcm":
            dicom_dirs.add(p.parent)

    for ddir in sorted(dicom_dirs):
        dcm_files = sorted(p for p in ddir.iterdir() if p.is_file() and p.suffix.lower() == ".dcm")
        rel_id = ddir.name if ddir != root else root.name
        series_uid = ""
        modality = ""
        try:
            import pydicom

            ds = pydicom.dcmread(str(dcm_files[0]), stop_before_pixels=True)
            series_uid = str(getattr(ds, "SeriesInstanceUID", "") or "")
            modality = str(getattr(ds, "Modality", "") or "")
        except Exception:  # noqa: BLE001
            pass
        discovered.append(
            {
                "slide_id": rel_id,
                "slide_path": str(ddir.resolve()),
                "format": "dicom-sm-dir",
                "n_files": len(dcm_files),
                "series_instance_uid": series_uid,
                "modality": modality or "SM",
            }
        )

    for path in sorted(root.rglob("*")):
        if not path.is_file():
            continue
        low = path.name.lower()
        if low.endswith(".dcm"):
            continue
        if any(low.endswith(ext) for ext in WSI_EXTENSIONS):
            stem = path.name
            for ext in WSI_EXTENSIONS:
                if low.endswith(ext):
                    stem = path.name[: -len(ext)]
                    break
            discovered.append(
                {
                    "slide_id": stem,
                    "slide_path": str(path.resolve()),
                    "format": _slide_format(path),
                    "n_files": 1,
                    "series_instance_uid": "",
                    "modality": "WSI",
                }
            )

    # Disambiguate duplicate slide_id values deterministically
    seen: dict[str, int] = {}
    for row in discovered:
        sid = str(row["slide_id"])
        count = seen.get(sid, 0)
        seen[sid] = count + 1
        if count > 0:
            row["slide_id"] = f"{sid}_{count + 1}"
    return discovered


@click.command()
@click.option("--input-dir", "--input_dir", "input_dir", required=True, type=click.Path(exists=True, file_okay=False))
@click.option("--metadata", "metadata_path", default=None, type=click.Path(exists=True, dir_okay=False))
@click.option("--output", "output_path", required=True, type=click.Path(dir_okay=False))
@handle_errors
def main(input_dir: str, metadata_path: str | None, output_path: str) -> None:
    root = Path(input_dir)
    rows = _discover_slides(root)
    if not rows:
        raise ValueError(f"No DICOM-SM or WSI image files found under {root}")

    df = pd.DataFrame(rows)
    warnings: list[str] = []
    phi_dropped: list[str] = []

    if metadata_path:
        meta = read_table(metadata_path)
        phi_cols = detect_phi_columns(meta.columns)
        if phi_cols:
            phi_dropped = phi_cols
            warnings.append(f"Dropped potential PHI columns from metadata before join: {', '.join(phi_cols)}")
            meta = meta.drop(columns=phi_cols)

        join_col = None
        if "SeriesInstanceUID" in meta.columns and (df["series_instance_uid"].str.len() > 0).any():
            join_col = ("series_instance_uid", "SeriesInstanceUID")
        elif "series_instance_uid" in meta.columns and (df["series_instance_uid"].str.len() > 0).any():
            join_col = ("series_instance_uid", "series_instance_uid")
        elif "slide_id" in meta.columns:
            join_col = ("slide_id", "slide_id")

        if join_col:
            left_key, right_key = join_col
            n_before = len(meta)
            meta_dedup = meta.drop_duplicates(subset=[right_key], keep="first")
            if len(meta_dedup) < n_before:
                warnings.append(
                    f"Collapsed {n_before - len(meta_dedup)} duplicate metadata rows on '{right_key}' "
                    "(e.g., multi-instance DICOM pyramid rows) before joining."
                )
            df = df.merge(meta_dedup, left_on=left_key, right_on=right_key, how="left", suffixes=("", "_meta"))
            info(f"Joined IDC metadata on {left_key} == {right_key} ({len(df)} rows)")
        else:
            warnings.append("Metadata table lacked SeriesInstanceUID or slide_id; skipped join.")

    radiology_mods = {"CT", "MR", "PT", "CR", "DX", "US"}
    mod_series = df["modality"].astype(str).str.upper()
    if "Modality" in df.columns:
        meta_mod = df["Modality"].fillna("").astype(str).str.upper()
        mod_series = mod_series.where(~meta_mod.isin(radiology_mods), meta_mod)
    non_sm_mask = mod_series.isin(radiology_mods)
    if non_sm_mask.any():
        bad_mods = sorted(mod_series[non_sm_mask].unique().tolist())
        warnings.append(
            f"Detected {int(non_sm_mask.sum())} non-pathology radiology series ({bad_mods}); "
            "verify modality before running WSI tiling."
        )

    saved = write_table(df, output_path)
    emit(
        {
            "status": "ok",
            "slidesheet": saved,
            "n_slides": int(len(df)),
            "formats": df["format"].value_counts().to_dict(),
            "phi_columns_dropped": phi_dropped,
            "warnings": warnings,
            "tables": [saved],
        },
        tool="path_idc_manifest",
        skill=SKILL_NAME,
        input_path=metadata_path,
        artifacts=[saved],
        scientific_context={
            saved: {
                "entityType": "wsi_slidesheet",
                "nSlides": int(len(df)),
                "sourceDir": str(root.resolve()),
            }
        },
    )


if __name__ == "__main__":
    main()
