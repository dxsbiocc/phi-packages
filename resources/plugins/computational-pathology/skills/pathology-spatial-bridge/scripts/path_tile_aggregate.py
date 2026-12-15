#!/usr/bin/env python3
"""Aggregate registered pathology tile features or embeddings onto spatial spots."""

from __future__ import annotations

import sys
from pathlib import Path

import click
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "lib"))
from _common import emit, handle_errors, read_table, write_table  # noqa: E402

SKILL_NAME = "pathology-spatial-bridge"
EXCLUDED_META_COLS = frozenset(
    {
        "slide_id",
        "tile_id",
        "tile_path",
        "x_px",
        "y_px",
        "x_um",
        "y_um",
        "src_x_orig",
        "src_y_orig",
        "level",
        "downsample",
        "qc_pass",
        "qc_reasons",
    }
)


def _load_spots(spots_path: str) -> pd.DataFrame:
    p = Path(spots_path)
    if p.name.lower().endswith(".h5ad"):
        import anndata as ad

        adata = ad.read_h5ad(str(p))
        if "spatial" not in adata.obsm:
            raise ValueError(f"Base .h5ad lacks obsm['spatial']: {p}")
        coords = np.asarray(adata.obsm["spatial"], dtype=np.float64)
        return pd.DataFrame({"spot_id": adata.obs_names.astype(str), "x_um": coords[:, 0], "y_um": coords[:, 1]})

    df = read_table(p)
    id_col = "spot_id" if "spot_id" in df.columns else ("barcode" if "barcode" in df.columns else df.columns[0])
    x_col = "x_um" if "x_um" in df.columns else ("x" if "x" in df.columns else None)
    y_col = "y_um" if "y_um" in df.columns else ("y" if "y" in df.columns else None)
    if x_col is None or y_col is None:
        raise ValueError(f"Spots table must contain (x_um, y_um) or (x, y) columns: {p}")
    return pd.DataFrame(
        {
            "spot_id": df[id_col].astype(str),
            "x_um": pd.to_numeric(df[x_col], errors="raise").to_numpy(dtype=np.float64),
            "y_um": pd.to_numeric(df[y_col], errors="raise").to_numpy(dtype=np.float64),
        }
    )


def _compute_weights(dists: np.ndarray, weighting: str, scale: float) -> np.ndarray:
    if dists.size == 0:
        return np.array([], dtype=np.float64)
    if weighting == "mean":
        w = np.ones_like(dists, dtype=np.float64)
    elif weighting == "gaussian":
        sigma = max(scale / 2.0, 1e-6)
        w = np.exp(-0.5 * (dists / sigma) ** 2)
    elif weighting == "inverse_distance":
        w = 1.0 / (dists + 1e-3)
    else:
        raise ValueError(f"Unsupported weighting '{weighting}'")
    total = float(w.sum())
    return (w / total) if total > 0 else np.full_like(dists, 1.0 / dists.size)


@click.command()
@click.option("--tiles", "tiles_path", required=True, type=click.Path(exists=True, dir_okay=False))
@click.option("--spots", "spots_path", required=True, type=click.Path(exists=True, dir_okay=False))
@click.option("--output", "output_path", required=True, type=click.Path(dir_okay=False))
@click.option("--embeddings-npz", "--embeddings_npz", "embeddings_npz", default=None, type=click.Path(exists=True, dir_okay=False))
@click.option("--feature-cols", "--feature_cols", "feature_cols", default=None, type=str)
@click.option("--method", default="radius", type=click.Choice(["radius", "knn"]), show_default=True)
@click.option("--radius-um", "--radius_um", "radius_um", default=100.0, type=float, show_default=True)
@click.option("--k-neighbors", "--k_neighbors", "k_neighbors", default=4, type=int, show_default=True)
@click.option("--weighting", default="gaussian", type=click.Choice(["mean", "gaussian", "inverse_distance"]), show_default=True)
@handle_errors
def main(
    tiles_path: str,
    spots_path: str,
    output_path: str,
    embeddings_npz: str | None,
    feature_cols: str | None,
    method: str,
    radius_um: float,
    k_neighbors: int,
    weighting: str,
) -> None:
    if method == "radius" and radius_um <= 0:
        raise ValueError(f"--radius-um must be > 0 (got {radius_um})")
    if method == "knn" and k_neighbors < 1:
        raise ValueError(f"--k-neighbors must be >= 1 (got {k_neighbors})")

    tdf = read_table(tiles_path)
    if tdf.empty:
        raise ValueError(f"Tile table is empty: {tiles_path}")
    if "x_um" not in tdf.columns or "y_um" not in tdf.columns:
        raise ValueError("Tile table must contain registered x_um and y_um columns")

    sdf = _load_spots(spots_path)
    if sdf.empty:
        raise ValueError(f"Spots input is empty: {spots_path}")

    tile_coords = tdf[["x_um", "y_um"]].to_numpy(dtype=np.float64)
    spot_coords = sdf[["x_um", "y_um"]].to_numpy(dtype=np.float64)
    if not np.all(np.isfinite(tile_coords)):
        raise ValueError("Tile coordinates (x_um, y_um) contain NaN or Inf values")
    if not np.all(np.isfinite(spot_coords)):
        raise ValueError("Spot coordinates (x_um, y_um) contain NaN or Inf values")

    if embeddings_npz:
        with np.load(embeddings_npz, allow_pickle=False) as npz:
            if "embeddings" not in npz:
                raise ValueError("embeddings_npz must contain an 'embeddings' array")
            emb = np.asarray(npz["embeddings"], dtype=np.float64)
            if emb.ndim != 2:
                raise ValueError(f"embeddings array must be 2D (N, D), got shape {emb.shape}")
            if "tile_ids" in npz and "tile_id" in tdf.columns:
                id_to_row = {str(tid): idx for idx, tid in enumerate(npz["tile_ids"].tolist())}
                keep_mask = [str(tid) in id_to_row for tid in tdf["tile_id"]]
                if not any(keep_mask):
                    raise ValueError("No overlapping tile_ids between tile table and embeddings_npz")
                tdf = tdf.loc[keep_mask].reset_index(drop=True)
                tile_coords = tdf[["x_um", "y_um"]].to_numpy(dtype=np.float64)
                feat_mat = np.vstack([emb[id_to_row[str(tid)]] for tid in tdf["tile_id"]])
            else:
                if emb.shape[0] != len(tdf):
                    raise ValueError(f"Embedding rows ({emb.shape[0]}) != tile rows ({len(tdf)})")
                feat_mat = emb
            reserved_out_cols = {"spot_id", "x_um", "y_um", "n_tiles_matched", "mean_tile_dist_um"}
            if "feature_names" in npz and len(npz["feature_names"]) == feat_mat.shape[1]:
                raw_names = [str(n).strip() for n in npz["feature_names"].tolist()]
                if (
                    all(raw_names)
                    and len(set(raw_names)) == len(raw_names)
                    and not any(n in reserved_out_cols for n in raw_names)
                ):
                    feat_names = raw_names
                else:
                    feat_names = [f"emb_{i}" for i in range(feat_mat.shape[1])]
            else:
                feat_names = [f"emb_{i}" for i in range(feat_mat.shape[1])]
    else:
        if feature_cols:
            feat_names = [c.strip() for c in feature_cols.split(",") if c.strip()]
            missing = [c for c in feat_names if c not in tdf.columns]
            if missing:
                raise ValueError(f"Requested feature_cols missing in tile table: {', '.join(missing)}")
        else:
            feat_names = [
                c
                for c in tdf.columns
                if c not in EXCLUDED_META_COLS and pd.api.types.is_numeric_dtype(tdf[c])
            ]
        if not feat_names:
            raise ValueError("No numeric pathology feature columns found to aggregate")
        feat_mat = tdf[feat_names].to_numpy(dtype=np.float64)

    tree = cKDTree(tile_coords)
    n_spots = len(sdf)
    agg = np.full((n_spots, len(feat_names)), np.nan, dtype=np.float64)
    n_matched = np.zeros(n_spots, dtype=np.int64)
    mean_dist = np.full(n_spots, np.nan, dtype=np.float64)

    for idx in range(n_spots):
        pt = spot_coords[idx]
        if method == "radius":
            nbrs = tree.query_ball_point(pt, r=radius_um)
            if not nbrs:
                continue
            nbr_idx = np.asarray(nbrs, dtype=np.int64)
            dists = np.linalg.norm(tile_coords[nbr_idx] - pt, axis=1)
            scale = radius_um
        else:
            k_eff = min(max(1, k_neighbors), len(tile_coords))
            dists_raw, idx_raw = tree.query(pt, k=k_eff)
            nbr_idx = np.atleast_1d(idx_raw).astype(np.int64)
            dists = np.atleast_1d(dists_raw).astype(np.float64)
            scale = float(np.max(dists)) if np.max(dists) > 0 else 1.0

        weights = _compute_weights(dists, weighting=weighting, scale=scale)
        vals = feat_mat[nbr_idx]
        # Handle NaN entries column-wise gracefully
        valid = np.isfinite(vals)
        w_mat = weights[:, None] * valid
        denom = w_mat.sum(axis=0)
        num = np.where(valid, vals, 0.0) * w_mat
        with np.errstate(divide="ignore", invalid="ignore"):
            agg[idx] = np.where(denom > 0, num.sum(axis=0) / denom, np.nan)
        n_matched[idx] = len(nbr_idx)
        mean_dist[idx] = float(np.mean(dists))

    out_df = sdf.copy()
    out_df["n_tiles_matched"] = n_matched
    out_df["mean_tile_dist_um"] = np.round(mean_dist, 4)
    for j, name in enumerate(feat_names):
        out_df[name] = np.round(agg[:, j], 6)

    saved = write_table(out_df, output_path)
    n_covered = int((n_matched > 0).sum())
    emit(
        {
            "status": "ok",
            "output_table": saved,
            "method": method,
            "weighting": weighting,
            "n_spots_total": int(n_spots),
            "n_spots_covered": n_covered,
            "coverage_rate": round(n_covered / n_spots, 4),
            "n_features": len(feat_names),
            "feature_names": feat_names[:30],
            "median_tiles_per_spot": float(np.median(n_matched)),
            "tables": [saved],
        },
        tool="path_tile_aggregate",
        skill=SKILL_NAME,
        input_path=tiles_path,
        artifacts=[saved],
        scientific_context={
            saved: {
                "entityType": "spot_pathology_features",
                "nSpots": int(n_spots),
                "nSpotsCovered": n_covered,
                "nFeatures": len(feat_names),
            }
        },
    )


if __name__ == "__main__":
    main()
