#!/usr/bin/env python3
"""Export or enrich a spatial-transcriptomics-compatible AnnData (.h5ad) with pathology features."""

from __future__ import annotations

import datetime
import sys
from pathlib import Path
from typing import Any

import click
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "lib"))
from _common import (  # noqa: E402
    CLINICAL_DISCLAIMER,
    detect_phi_columns,
    emit,
    handle_errors,
    read_table,
)

SKILL_NAME = "pathology-spatial-bridge"
COORD_AND_ID_COLS = frozenset(
    {
        "spot_id",
        "tile_id",
        "barcode",
        "x_um",
        "y_um",
        "x_px",
        "y_px",
        "src_x_orig",
        "src_y_orig",
        "n_tiles_matched",
        "mean_tile_dist_um",
        "level",
        "downsample",
        "qc_pass",
        "qc_reasons",
    }
)


@click.command()
@click.option("--features", "features_path", required=True, type=click.Path(exists=True, dir_okay=False))
@click.option("--output", "output_path", required=True, type=click.Path(dir_okay=False))
@click.option("--base-h5ad", "--base_h5ad", "base_h5ad", default=None, type=click.Path(exists=True, dir_okay=False))
@click.option("--id-col", "--id_col", "id_col", default=None, type=str)
@click.option("--x-col", "--x_col", "x_col", default="x_um", type=str, show_default=True)
@click.option("--y-col", "--y_col", "y_col", default="y_um", type=str, show_default=True)
@click.option("--mpp", default=None, type=float)
@click.option("--level", default=0, type=int, show_default=True)
@handle_errors
def main(
    features_path: str,
    output_path: str,
    base_h5ad: str | None,
    id_col: str | None,
    x_col: str,
    y_col: str,
    mpp: float | None,
    level: int,
) -> None:
    import anndata as ad

    if level < 0:
        raise ValueError(f"Pyramid level must be a non-negative integer (got {level})")
    if mpp is not None and mpp <= 0:
        raise ValueError(f"--mpp must be positive (got {mpp})")

    df = read_table(features_path)
    if df.empty:
        raise ValueError(f"Features table is empty: {features_path}")

    phi_cols = detect_phi_columns(df.columns)
    warnings: list[str] = []
    if phi_cols:
        warnings.append(f"Stripped potential PHI columns before .h5ad export: {', '.join(phi_cols)}")
        df = df.drop(columns=phi_cols)

    resolved_id = id_col
    if not resolved_id:
        for cand in ("spot_id", "tile_id", "barcode"):
            if cand in df.columns:
                resolved_id = cand
                break
    if not resolved_id or resolved_id not in df.columns:
        raise ValueError("Could not identify observation ID column; pass --id-col explicitly")

    df[resolved_id] = df[resolved_id].astype(str)
    if df[resolved_id].duplicated().any():
        raise ValueError(f"Duplicate observation IDs found in column '{resolved_id}'")

    excluded_cols = COORD_AND_ID_COLS | {resolved_id, x_col, y_col}
    numeric_cols = [
        c
        for c in df.columns
        if c not in excluded_cols and pd.api.types.is_numeric_dtype(df[c])
    ]
    if not numeric_cols:
        raise ValueError("No numeric pathology feature columns found to store in AnnData")

    provenance: dict[str, Any] = {
        "created_at": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "source_features": str(Path(features_path).resolve()),
        "coordinate_unit": "um",
        "mpp": mpp,
        "pyramid_level": int(level),
        "feature_names": numeric_cols,
        "disclaimer": CLINICAL_DISCLAIMER,
    }

    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)

    if base_h5ad:
        adata = ad.read_h5ad(base_h5ad)
        indexed = df.set_index(resolved_id)
        aligned = indexed.reindex(adata.obs_names.astype(str))
        matched = int(aligned[numeric_cols].notna().any(axis=1).sum())
        match_rate = (matched / adata.n_obs) if adata.n_obs else 0.0
        if matched == 0:
            warnings.append(
                f"Zero observations in base .h5ad matched '{resolved_id}' in features table; "
                "obsm['X_pathology'] is all NaN. Verify spot/barcode ID formatting."
            )
        elif match_rate < 0.5:
            warnings.append(
                f"Low spot match rate ({matched}/{adata.n_obs}, {match_rate:.1%}) between features and base .h5ad."
            )
        adata.obsm["X_pathology"] = aligned[numeric_cols].to_numpy(dtype=np.float32)
        for qc_col in ("n_tiles_matched", "mean_tile_dist_um", "tissue_frac", "blur_score"):
            if qc_col in aligned.columns:
                adata.obs[f"path_{qc_col}"] = aligned[qc_col].to_numpy()
        spatial_uns = dict(adata.uns.get("spatial", {}))
        spatial_uns["pathology_provenance"] = provenance
        adata.uns["spatial"] = spatial_uns
        adata.write_h5ad(str(out))
        payload: dict[str, Any] = {
            "status": "ok",
            "mode": "enriched_base_h5ad",
            "output_h5ad": str(out),
            "n_obs": int(adata.n_obs),
            "n_vars_base": int(adata.n_vars),
            "n_pathology_features": len(numeric_cols),
            "n_obs_matched": matched,
            "match_rate": round(matched / adata.n_obs, 4) if adata.n_obs else 0.0,
            "obsm_key": "X_pathology",
            "warnings": warnings,
        }
    else:
        if x_col not in df.columns or y_col not in df.columns:
            raise ValueError(f"Standalone .h5ad export requires spatial coordinate columns '{x_col}' and '{y_col}'")
        coords = df[[x_col, y_col]].to_numpy(dtype=np.float64)
        if not np.all(np.isfinite(coords)):
            raise ValueError("Spatial coordinates contain NaN or Inf values")
        x_mat = df[numeric_cols].to_numpy(dtype=np.float32)
        obs_meta_cols = [c for c in df.columns if c not in numeric_cols and c != resolved_id]
        obs_df = df[obs_meta_cols].copy() if obs_meta_cols else pd.DataFrame(index=df[resolved_id])
        obs_df.index = pd.Index(df[resolved_id].astype(str), name=resolved_id)
        var_df = pd.DataFrame(index=pd.Index(numeric_cols, name="feature"))

        adata = ad.AnnData(X=x_mat, obs=obs_df, var=var_df)
        adata.obsm["spatial"] = coords
        adata.uns["spatial_platform"] = "computational-pathology"
        adata.uns["spatial"] = {"pathology_provenance": provenance}
        adata.write_h5ad(str(out))
        payload = {
            "status": "ok",
            "mode": "standalone_h5ad",
            "output_h5ad": str(out),
            "n_obs": int(adata.n_obs),
            "n_pathology_features": int(adata.n_vars),
            "has_spatial_obsm": True,
            "warnings": warnings,
        }

    emit(
        payload,
        tool="path_to_anndata",
        skill=SKILL_NAME,
        input_path=features_path,
    )


if __name__ == "__main__":
    main()
