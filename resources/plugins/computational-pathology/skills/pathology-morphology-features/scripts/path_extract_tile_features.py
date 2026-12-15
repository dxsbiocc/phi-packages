#!/usr/bin/env python3
"""Extract Ruifrok-Johnston H&E optical-density and texture features from WSI tiles."""

from __future__ import annotations

import math
import sys
from pathlib import Path
from typing import Any

import click
import numpy as np
import pandas as pd
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "lib"))
from _common import (  # noqa: E402
    configure_matplotlib,
    emit,
    handle_errors,
    read_table,
    save_fig,
    write_table,
)

SKILL_NAME = "pathology-morphology-features"

# Ruifrok & Johnston (2001) standard normalized H&E + Residual optical-density basis matrix
# Rows: Hematoxylin, Eosin, Residual; Columns: R, G, B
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

MORPHOLOGY_FEATURE_COLS = [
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


def _extract_tile_metrics(rgb: np.ndarray, hema_threshold: float) -> dict[str, float]:
    arr = np.asarray(rgb, dtype=np.float64)
    if arr.ndim == 2:
        arr = np.stack([arr, arr, arr], axis=-1)
    arr = arr[..., :3]

    # Optical density: OD = -log10(max(I, 1) / 255)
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

    # Grayscale Shannon entropy (32 bins over [0, 255])
    hist, _ = np.histogram(gray.ravel(), bins=32, range=(0.0, 256.0))
    total = float(hist.sum())
    if total > 0:
        probs = hist[hist > 0] / total
        entropy = float(-np.sum(probs * np.log2(probs)))
    else:
        entropy = 0.0

    # Mean squared spatial gradient energy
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


def _is_safe_name(name: str) -> bool:
    return bool(name) and "/" not in name and "\\" not in name and ".." not in name


def _resolve_tile_file(row: pd.Series, tiles_parent: Path, tiles_dir: Path | None) -> Path | None:
    resolved_tdir = tiles_dir.resolve() if tiles_dir is not None else None

    if "tile_path" in row and pd.notna(row["tile_path"]):
        raw = str(row["tile_path"]).strip()
        if raw:
            p = Path(raw)
            if p.is_file():
                return p
            if not p.is_absolute():
                rel_cand = tiles_parent / p
                if rel_cand.is_file():
                    return rel_cand
            if resolved_tdir is not None and _is_safe_name(p.name):
                cand = (resolved_tdir / p.name).resolve()
                if cand.is_relative_to(resolved_tdir) and cand.is_file():
                    return cand

    if resolved_tdir is not None and "tile_id" in row and pd.notna(row["tile_id"]):
        tid = str(row["tile_id"]).strip()
        if not _is_safe_name(tid):
            raise ValueError(f"Unsafe tile_id containing path separator or traversal: {tid!r}")
        for ext in (".png", ".jpg", ".jpeg", ".tif", ".tiff"):
            cand = (resolved_tdir / f"{tid}{ext}").resolve()
            if cand.is_relative_to(resolved_tdir) and cand.is_file():
                return cand
    return None


@click.command()
@click.option("--tiles", "tiles_path", required=True, type=click.Path(exists=True, dir_okay=False))
@click.option("--output-dir", "--output_dir", "output_dir", required=True, type=click.Path(file_okay=False))
@click.option("--tiles-dir", "--tiles_dir", "tiles_dir", default=None, type=click.Path(exists=True, file_okay=False))
@click.option("--hematoxylin-threshold", "--hematoxylin_threshold", "hema_threshold", default=0.25, type=float, show_default=True)
@click.option("--no-npz", "--no_npz", "no_npz", is_flag=True, default=False)
@handle_errors
def main(
    tiles_path: str,
    output_dir: str,
    tiles_dir: str | None,
    hema_threshold: float,
    no_npz: bool,
) -> None:
    if not math.isfinite(hema_threshold) or hema_threshold <= 0:
        raise ValueError(f"--hematoxylin-threshold must be a finite number > 0 (got {hema_threshold})")

    df = read_table(tiles_path).reset_index(drop=True)
    if df.empty:
        raise ValueError(f"Tile table is empty: {tiles_path}")
    if "tile_id" not in df.columns:
        df["tile_id"] = [f"tile_{i}" for i in range(len(df))]
    else:
        if df["tile_id"].isna().any() or (df["tile_id"].astype(str).str.strip() == "").any():
            raise ValueError("Tile table contains missing or empty tile_id values")
        df["tile_id"] = df["tile_id"].astype(str).str.strip()
        if df["tile_id"].duplicated().any():
            raise ValueError("Tile table contains duplicate tile_id values")

    tiles_parent = Path(tiles_path).resolve().parent
    tdir = Path(tiles_dir) if tiles_dir else None
    extracted: list[dict[str, Any]] = []
    extracted_mask: list[bool] = []
    n_missing = 0

    for _, row in df.iterrows():
        img_path = _resolve_tile_file(row, tiles_parent=tiles_parent, tiles_dir=tdir)
        if img_path is None:
            n_missing += 1
            extracted_mask.append(False)
            extracted.append({k: np.nan for k in MORPHOLOGY_FEATURE_COLS})
            continue
        try:
            with Image.open(img_path) as img:
                rgb = np.asarray(img.convert("RGB"), dtype=np.uint8)
        except Exception as exc:  # noqa: BLE001
            raise ValueError(f"Failed to read tile image '{img_path}': {exc}") from exc
        extracted_mask.append(True)
        extracted.append(_extract_tile_metrics(rgb, hema_threshold=hema_threshold))

    n_extracted = len(df) - n_missing
    if n_extracted == 0:
        raise FileNotFoundError(
            "No tile image files could be resolved from 'tile_path' or --tiles-dir. "
            "Run local/modules/wsi_tiling with --save-tiles true or pass --tiles-dir."
        )

    feat_df = pd.DataFrame(extracted)
    base_df = df.drop(columns=[c for c in MORPHOLOGY_FEATURE_COLS if c in df.columns])
    out_df = pd.concat([base_df, feat_df], axis=1)

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    features_tsv = write_table(out_df, out_dir / "tile_morphology_features.tsv")

    npz_path: str | None = None
    if not no_npz:
        valid_rows = np.asarray(extracted_mask, dtype=bool)
        raw_mat = feat_df.loc[valid_rows, MORPHOLOGY_FEATURE_COLS].to_numpy(dtype=np.float64)
        col_mean = np.mean(raw_mat, axis=0)
        col_std = np.std(raw_mat, axis=0)
        safe_std = np.where(col_std > 1e-8, col_std, 1.0)
        z_mat = (raw_mat - col_mean) / safe_std
        z_mat = np.where(np.isfinite(z_mat), z_mat, 0.0).astype(np.float32)
        valid_ids = out_df.loc[valid_rows, "tile_id"].astype(str).tolist()
        npz_file = out_dir / "tile_morphology_embeddings.npz"
        np.savez(
            npz_file,
            tile_ids=np.array(valid_ids),
            embeddings=z_mat,
            feature_names=np.array(MORPHOLOGY_FEATURE_COLS),
        )
        npz_path = str(npz_file)

    figures: list[str] = []
    try:
        configure_matplotlib()
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(1, 2, figsize=(10, 4))
        valid_h = out_df["hema_od_mean"].dropna()
        valid_e = out_df["eosin_od_mean"].dropna()
        if len(valid_h) > 0 and len(valid_e) > 0:
            axes[0].scatter(valid_h, valid_e, s=16, alpha=0.75, color="#4F46E5", edgecolors="none")
            axes[0].set_xlabel("Hematoxylin OD (Nuclear Proxy)")
            axes[0].set_ylabel("Eosin OD (Cytoplasm / Stroma Proxy)")
            axes[0].set_title("H&E Optical Density Distribution")
        else:
            axes[0].text(0.5, 0.5, "No valid H&E OD values", ha="center", va="center")

        valid_n = out_df["nuclear_area_frac"].dropna()
        if len(valid_n) > 0:
            axes[1].hist(valid_n, bins=min(25, max(1, len(valid_n))), color="#0D9488", alpha=0.85)
            axes[1].set_xlabel("Nuclear Area Fraction (H-OD >= threshold)")
            axes[1].set_ylabel("Tile Count")
            axes[1].set_title("Nuclear Density Proxy Across Tiles")
        else:
            axes[1].text(0.5, 0.5, "No valid nuclear_area_frac values", ha="center", va="center")

        fig.tight_layout()
        figures.append(save_fig(fig, out_dir / "morphology_feature_summary.png"))
    except Exception:  # noqa: BLE001
        pass

    warnings: list[str] = []
    if n_missing > 0:
        warnings.append(
            f"{n_missing}/{len(df)} tiles had missing image files, received NaN morphology features, "
            "and were omitted from tile_morphology_embeddings.npz."
        )

    artifacts = [features_tsv, *figures]
    emit(
        {
            "status": "ok",
            "n_tiles_total": int(len(df)),
            "n_tiles_extracted": int(n_extracted),
            "n_tiles_missing": int(n_missing),
            "n_features": len(MORPHOLOGY_FEATURE_COLS),
            "feature_names": MORPHOLOGY_FEATURE_COLS,
            "features_tsv": features_tsv,
            "embeddings_npz": npz_path,
            "warnings": warnings,
            "tables": [features_tsv],
            "figures": figures,
        },
        tool="path_extract_tile_features",
        skill=SKILL_NAME,
        input_path=tiles_path,
        artifacts=artifacts,
        scientific_context={
            features_tsv: {
                "entityType": "wsi_tile_morphology_features",
                "nTilesExtracted": int(n_extracted),
                "nFeatures": len(MORPHOLOGY_FEATURE_COLS),
                "deconvolutionMethod": "Ruifrok-Johnston-HE",
            }
        },
    )


if __name__ == "__main__":
    main()
