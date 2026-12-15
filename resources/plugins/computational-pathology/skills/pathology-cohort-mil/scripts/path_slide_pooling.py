#!/usr/bin/env python3
"""Aggregate tile-level WSI morphology features into slide-level cohort representations."""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

import click
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "lib"))
from _common import (  # noqa: E402
    configure_matplotlib,
    detect_phi_columns,
    emit,
    handle_errors,
    read_table,
    save_fig,
    write_table,
)

SKILL_NAME = "pathology-cohort-mil"
EXCLUDED_META_COLS = frozenset(
    {
        "slide_id",
        "tile_id",
        "tile_path",
        "patient_id",
        "case_id",
        "x_px",
        "y_px",
        "x_um",
        "y_um",
        "src_x_orig",
        "src_y_orig",
        "level",
        "downsample",
        "tile_size_px",
        "mpp",
        "mpp_x",
        "mpp_y",
        "qc_pass",
        "qc_reasons",
    }
)


def _strip_slide_stem(name: str) -> str:
    for suffix in (
        ".tile_features.tsv",
        ".features.tsv",
        ".tiles.tsv",
        ".tile_embeddings.npz",
        ".embeddings.npz",
        ".npz",
        ".tsv",
        ".csv",
        ".parquet",
    ):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return Path(name).stem


def _load_tile_tables(tiles_path: str | None, tiles_dir: str | None) -> pd.DataFrame:
    if tiles_path and tiles_dir:
        raise ValueError("Provide either --tiles OR --tiles-dir, not both")
    if tiles_path:
        df = read_table(tiles_path)
        if df.empty:
            raise ValueError(f"Tile feature table is empty: {tiles_path}")
        if df.columns.duplicated().any():
            raise ValueError(f"Duplicate column names found in {tiles_path}")
        if "slide_id" not in df.columns:
            raise ValueError(f"--tiles table must contain a 'slide_id' column: {tiles_path}")
        df["slide_id"] = df["slide_id"].astype(str).str.strip()
        return df

    if tiles_dir:
        tdir = Path(tiles_dir)
        files = sorted(
            p
            for p in tdir.rglob("*")
            if p.is_file() and p.name.lower().endswith((".tsv", ".csv", ".parquet")) and not p.name.startswith("cohort_")
        )
        if not files:
            raise FileNotFoundError(f"No tile feature tables (.tsv/.csv/.parquet) found in {tiles_dir}")
        frames: list[pd.DataFrame] = []
        for f in files:
            sub = read_table(f)
            if sub.empty:
                continue
            if sub.columns.duplicated().any():
                raise ValueError(f"Duplicate column names found in {f}")
            if "slide_id" not in sub.columns:
                sub["slide_id"] = _strip_slide_stem(f.name)
            sub["slide_id"] = sub["slide_id"].astype(str).str.strip()
            frames.append(sub)
        if not frames:
            raise ValueError(f"All tile feature tables in {tiles_dir} were empty")
        return pd.concat(frames, axis=0, ignore_index=True)

    raise ValueError("Must provide --tiles, --tiles-dir, or --embeddings-dir")


def _pool_embeddings_dir(embeddings_dir: str, min_tiles: int) -> tuple[pd.DataFrame, list[str]]:
    edir = Path(embeddings_dir)
    npz_files = sorted(p for p in edir.rglob("*.npz") if p.is_file())
    if not npz_files:
        raise FileNotFoundError(f"No .npz embedding files found in {embeddings_dir}")

    rows: list[dict[str, Any]] = []
    skipped: list[str] = []
    seen_sids: set[str] = set()
    expected_dim: int | None = None
    col_names: list[str] | None = None

    for f in npz_files:
        sid = _strip_slide_stem(f.name)
        if sid in seen_sids:
            raise ValueError(f"Duplicate slide_id '{sid}' across embedding archives in {embeddings_dir}")
        seen_sids.add(sid)

        with np.load(f, allow_pickle=False) as npz:
            if "embeddings" not in npz:
                continue
            emb = np.asarray(npz["embeddings"], dtype=np.float64)
            if emb.ndim != 2 or emb.shape[0] < min_tiles:
                skipped.append(sid)
                continue
            if expected_dim is None:
                expected_dim = emb.shape[1]
                if "feature_names" in npz and len(npz["feature_names"]) == expected_dim:
                    raw = [str(x).strip() for x in npz["feature_names"].tolist()]
                    col_names = raw if (all(raw) and len(set(raw)) == len(raw)) else [f"emb_{i}" for i in range(expected_dim)]
                else:
                    col_names = [f"emb_{i}" for i in range(expected_dim)]
            elif emb.shape[1] != expected_dim:
                raise ValueError(f"Embedding dimension mismatch in {f.name}: got {emb.shape[1]}, expected {expected_dim}")

            rec: dict[str, Any] = {"slide_id": sid, "n_tiles_used": int(emb.shape[0])}
            assert col_names is not None
            for j, name in enumerate(col_names):
                col_v = emb[:, j]
                col_ok = col_v[np.isfinite(col_v)]
                if col_ok.size == 0:
                    rec[f"{name}__mean"] = np.nan
                    rec[f"{name}__std"] = np.nan
                else:
                    rec[f"{name}__mean"] = round(float(np.mean(col_ok)), 6)
                    rec[f"{name}__std"] = round(float(np.std(col_ok, ddof=1)) if col_ok.size > 1 else 0.0, 6)
            rows.append(rec)

    if not rows:
        raise ValueError(f"No slides in {embeddings_dir} met --min-tiles-per-slide={min_tiles}")
    return pd.DataFrame(rows), skipped


@click.command()
@click.option("--output-dir", "output_dir", required=True, type=click.Path(file_okay=False))
@click.option("--tiles", "tiles_path", default=None, type=click.Path(exists=True, dir_okay=False))
@click.option("--tiles-dir", "tiles_dir", default=None, type=click.Path(exists=True, file_okay=False))
@click.option("--embeddings-dir", "embeddings_dir", default=None, type=click.Path(exists=True, file_okay=False))
@click.option(
    "--pooling",
    default="summary_stats",
    type=click.Choice(["summary_stats", "nuclear_weighted", "mean_std"]),
    show_default=True,
)
@click.option("--min-tiles-per-slide", "min_tiles", default=5, type=int, show_default=True)
@handle_errors
def main(
    output_dir: str,
    tiles_path: str | None,
    tiles_dir: str | None,
    embeddings_dir: str | None,
    pooling: str,
    min_tiles: int,
) -> None:
    if min_tiles < 1:
        raise ValueError(f"--min-tiles-per-slide must be >= 1 (got {min_tiles})")
    if not (tiles_path or tiles_dir or embeddings_dir):
        raise ValueError("Must provide at least one of --tiles, --tiles-dir, or --embeddings-dir")

    warnings: list[str] = []
    slide_df: pd.DataFrame | None = None
    n_slides_skipped = 0
    primary_input = tiles_path or tiles_dir or embeddings_dir or ""

    if tiles_path or tiles_dir:
        df = _load_tile_tables(tiles_path, tiles_dir)
        phi_cols = detect_phi_columns(df.columns)
        if phi_cols:
            df = df.drop(columns=phi_cols)
            warnings.append(f"Dropped PHI columns from input tile table: {', '.join(phi_cols)}")

        df = df[df["slide_id"].notna() & (df["slide_id"] != "") & (df["slide_id"].str.lower() != "nan")].copy()
        feat_cols = [
            c
            for c in df.columns
            if c not in EXCLUDED_META_COLS and pd.api.types.is_numeric_dtype(df[c])
        ]
        if not feat_cols:
            raise ValueError("No numeric tile feature columns found to pool")

        pooled_rows: list[dict[str, Any]] = []
        skipped_slides: list[str] = []
        weight_col = "nuclear_area_frac" if "nuclear_area_frac" in df.columns else ("hema_od_mean" if "hema_od_mean" in df.columns else None)

        for sid, grp in df.groupby("slide_id", sort=True):
            mat = grp[feat_cols].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float64)
            valid_row = np.any(np.isfinite(mat), axis=1)
            mat = mat[valid_row]
            n_valid = int(mat.shape[0])
            if n_valid < min_tiles:
                skipped_slides.append(str(sid))
                continue

            rec: dict[str, Any] = {"slide_id": str(sid), "n_tiles_used": n_valid}
            if pooling == "nuclear_weighted":
                if weight_col is not None:
                    w_raw = pd.to_numeric(grp[weight_col], errors="coerce").to_numpy(dtype=np.float64)[valid_row]
                    w = np.where(np.isfinite(w_raw) & (w_raw >= 0), w_raw, 0.0) + 0.05
                else:
                    w = np.ones(n_valid, dtype=np.float64)
                for j, col in enumerate(feat_cols):
                    v = mat[:, j]
                    ok = np.isfinite(v)
                    if not np.any(ok):
                        rec[f"{col}__wmean"] = np.nan
                        rec[f"{col}__std"] = np.nan
                        rec[f"{col}__q90"] = np.nan
                        continue
                    v_ok = v[ok]
                    w_ok = w[ok]
                    w_norm = w_ok / float(w_ok.sum())
                    rec[f"{col}__wmean"] = round(float(np.sum(v_ok * w_norm)), 6)
                    rec[f"{col}__std"] = round(float(np.std(v_ok, ddof=1)) if v_ok.size > 1 else 0.0, 6)
                    rec[f"{col}__q90"] = round(float(np.percentile(v_ok, 90)), 6)
            elif pooling == "mean_std":
                for j, col in enumerate(feat_cols):
                    v = mat[:, j]
                    v_ok = v[np.isfinite(v)]
                    if v_ok.size == 0:
                        rec[f"{col}__mean"] = np.nan
                        rec[f"{col}__std"] = np.nan
                    else:
                        rec[f"{col}__mean"] = round(float(np.mean(v_ok)), 6)
                        rec[f"{col}__std"] = round(float(np.std(v_ok, ddof=1)) if v_ok.size > 1 else 0.0, 6)
            else:  # summary_stats
                for j, col in enumerate(feat_cols):
                    v = mat[:, j]
                    v_ok = v[np.isfinite(v)]
                    if v_ok.size == 0:
                        for stat_name in ("mean", "std", "q25", "q50", "q75", "q90"):
                            rec[f"{col}__{stat_name}"] = np.nan
                    else:
                        q25, q50, q75, q90 = np.percentile(v_ok, [25, 50, 75, 90])
                        rec[f"{col}__mean"] = round(float(np.mean(v_ok)), 6)
                        rec[f"{col}__std"] = round(float(np.std(v_ok, ddof=1)) if v_ok.size > 1 else 0.0, 6)
                        rec[f"{col}__q25"] = round(float(q25), 6)
                        rec[f"{col}__q50"] = round(float(q50), 6)
                        rec[f"{col}__q75"] = round(float(q75), 6)
                        rec[f"{col}__q90"] = round(float(q90), 6)
            pooled_rows.append(rec)

        n_slides_skipped = len(skipped_slides)
        if skipped_slides:
            warnings.append(
                f"Excluded {len(skipped_slides)} slide(s) with fewer than --min-tiles-per-slide={min_tiles}: "
                + ", ".join(skipped_slides[:10])
            )
        if not pooled_rows:
            raise ValueError(f"No slides met --min-tiles-per-slide={min_tiles}")
        slide_df = pd.DataFrame(pooled_rows)

    if embeddings_dir:
        emb_df, emb_skipped = _pool_embeddings_dir(embeddings_dir, min_tiles=min_tiles)
        if emb_skipped:
            warnings.append(f"Excluded {len(emb_skipped)} embedding archive(s) below min_tiles={min_tiles}")
        if slide_df is None:
            slide_df = emb_df
        else:
            extra_cols = [c for c in emb_df.columns if c not in ("slide_id", "n_tiles_used") and c not in slide_df.columns]
            matched_emb = set(slide_df["slide_id"]) & set(emb_df["slide_id"])
            if len(matched_emb) < len(slide_df):
                warnings.append(
                    f"Only {len(matched_emb)}/{len(slide_df)} slides matched embedding archives in {embeddings_dir}."
                )
            if extra_cols:
                slide_df = slide_df.merge(emb_df[["slide_id", *extra_cols]], on="slide_id", how="left")

    assert slide_df is not None
    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    out_tsv = write_table(slide_df, out_dir / "slide_level_features.tsv")

    figures: list[str] = []
    try:
        configure_matplotlib()
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(1, 2, figsize=(10, 4))
        counts = slide_df["n_tiles_used"].to_numpy(dtype=np.float64)
        uniq_c = np.unique(counts)
        if uniq_c.size == 1:
            c0 = int(round(float(uniq_c[0])))
            axes[0].bar([c0], [len(counts)], width=0.5, color="#4F46E5", alpha=0.85)
            axes[0].set_xticks([c0])
            axes[0].set_xlim(c0 - 1, c0 + 1)
        else:
            axes[0].hist(counts, bins=min(20, max(1, int(uniq_c.size))), color="#4F46E5", alpha=0.85)
        axes[0].set_xlabel("Valid Tiles per Slide")
        axes[0].set_ylabel("Slide Count")
        axes[0].set_title("Cohort Tile Yield Distribution")

        h_col = next((c for c in ("hema_od_mean__mean", "hema_od_mean__wmean") if c in slide_df.columns), None)
        e_col = next((c for c in ("eosin_od_mean__mean", "eosin_od_mean__wmean") if c in slide_df.columns), None)
        if h_col and e_col:
            valid = slide_df[[h_col, e_col]].dropna()
            axes[1].scatter(valid[h_col], valid[e_col], s=28, alpha=0.8, color="#0D9488", edgecolors="none")
            axes[1].set_xlabel("Slide Mean Hematoxylin OD")
            axes[1].set_ylabel("Slide Mean Eosin OD")
            axes[1].set_title("Slide-Level H&E Morphology Profile")
        else:
            axes[1].text(0.5, 0.5, f"{len(slide_df)} slides pooled ({slide_df.shape[1] - 2} features)", ha="center", va="center")
            axes[1].set_axis_off()

        fig.tight_layout()
        figures.append(save_fig(fig, out_dir / "cohort_slide_pooling_qc.png"))
    except Exception:  # noqa: BLE001
        pass

    n_features = int(slide_df.shape[1] - 2)
    emit(
        {
            "status": "ok",
            "pooling": pooling,
            "n_slides_retained": int(len(slide_df)),
            "n_slides_excluded": int(n_slides_skipped),
            "n_features": n_features,
            "min_tiles_per_slide": min_tiles,
            "median_tiles_per_slide": float(np.median(slide_df["n_tiles_used"])),
            "warnings": warnings,
            "tables": [out_tsv],
            "figures": figures,
        },
        tool="path_slide_pooling",
        skill=SKILL_NAME,
        input_path=primary_input,
        artifacts=[out_tsv, *figures],
        scientific_context={
            out_tsv: {
                "entityType": "wsi_slide_level_features",
                "pooling": pooling,
                "nSlides": int(len(slide_df)),
                "nFeatures": n_features,
            }
        },
    )


if __name__ == "__main__":
    main()
