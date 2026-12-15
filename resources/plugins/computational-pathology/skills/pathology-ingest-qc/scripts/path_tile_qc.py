#!/usr/bin/env python3
"""Apply tissue, blank, sharpness, and stain-shift QC gates to WSI tile tables."""

from __future__ import annotations

import sys
from pathlib import Path

import click
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "lib"))
from _common import (  # noqa: E402
    configure_matplotlib,
    emit,
    handle_errors,
    read_table,
    save_fig,
    write_table,
)

SKILL_NAME = "pathology-ingest-qc"


@click.command()
@click.option("--input", "input_path", required=True, type=click.Path(exists=True, dir_okay=False))
@click.option("--output-dir", "--output_dir", "output_dir", required=True, type=click.Path(file_okay=False))
@click.option("--min-tissue-frac", "--min_tissue_frac", "min_tissue_frac", default=0.30, type=float, show_default=True)
@click.option("--max-blank-frac", "--max_blank_frac", "max_blank_frac", default=0.70, type=float, show_default=True)
@click.option("--min-blur-score", "--min_blur_score", "min_blur_score", default=10.0, type=float, show_default=True)
@click.option("--max-stain-z", "--max_stain_z", "max_stain_z", default=3.5, type=float, show_default=True)
@handle_errors
def main(
    input_path: str,
    output_dir: str,
    min_tissue_frac: float,
    max_blank_frac: float,
    min_blur_score: float,
    max_stain_z: float,
) -> None:
    df = read_table(input_path).reset_index(drop=True)
    if df.empty:
        raise ValueError(f"Tile table is empty: {input_path}")
    if "slide_id" not in df.columns:
        df["slide_id"] = Path(input_path).stem

    n_total = len(df)
    fail_reasons: list[list[str]] = [[] for _ in range(n_total)]

    if "tissue_frac" in df.columns:
        tf = pd.to_numeric(df["tissue_frac"], errors="coerce")
        for idx in np.where((tf.isna()) | (tf < min_tissue_frac))[0]:
            fail_reasons[idx].append("low_tissue")

    if "blank_frac" in df.columns:
        bf = pd.to_numeric(df["blank_frac"], errors="coerce")
        for idx in np.where((bf.isna()) | (bf > max_blank_frac))[0]:
            fail_reasons[idx].append("high_blank")

    if "blur_score" in df.columns:
        bs = pd.to_numeric(df["blur_score"], errors="coerce")
        for idx in np.where((bs.isna()) | (bs < min_blur_score))[0]:
            fail_reasons[idx].append("blurry")

    if {"mean_r", "mean_g", "mean_b"}.issubset(df.columns):
        lum = (
            0.299 * pd.to_numeric(df["mean_r"], errors="coerce")
            + 0.587 * pd.to_numeric(df["mean_g"], errors="coerce")
            + 0.114 * pd.to_numeric(df["mean_b"], errors="coerce")
        )
        df["luminance"] = lum
        stain_z = np.full(n_total, np.nan, dtype=np.float64)
        for _, grp in df.groupby("slide_id"):
            vals = grp["luminance"].to_numpy(dtype=np.float64)
            finite = vals[np.isfinite(vals)]
            if finite.size == 0:
                continue
            med = float(np.median(finite))
            mad = float(np.median(np.abs(finite - med)))
            scale = 1.4826 * mad if mad > 1e-6 else float(np.std(finite))
            if scale > 1e-6:
                stain_z[grp.index] = (vals - med) / scale
            else:
                stain_z[grp.index] = np.where(np.isfinite(vals), 0.0, np.nan)
        df["stain_luminance_z"] = np.round(stain_z, 4)
        for idx in np.where(~np.isfinite(stain_z))[0]:
            fail_reasons[idx].append("stain_missing")
        for idx in np.where(np.isfinite(stain_z) & (np.abs(stain_z) > max_stain_z))[0]:
            fail_reasons[idx].append("stain_outlier")

    df["qc_pass"] = [len(r) == 0 for r in fail_reasons]
    df["qc_reasons"] = [";".join(r) if r else "PASS" for r in fail_reasons]

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    passed_df = df[df["qc_pass"]].copy()
    all_path = write_table(df, out_dir / "tiles_qc_annotated.tsv")
    passed_path = write_table(passed_df, out_dir / "tiles_qc_passed.tsv")

    summary_rows = []
    def _safe_median(series: pd.Series) -> float | None:
        num = pd.to_numeric(series, errors="coerce").dropna()
        return round(float(num.median()), 4) if len(num) > 0 else None

    for slide_id, grp in df.groupby("slide_id", sort=True):
        n_s = len(grp)
        n_p = int(grp["qc_pass"].sum())
        summary_rows.append(
            {
                "slide_id": slide_id,
                "n_tiles_total": n_s,
                "n_tiles_passed": n_p,
                "pass_rate": round(n_p / n_s, 4) if n_s else 0.0,
                "median_tissue_frac": _safe_median(grp["tissue_frac"]) if "tissue_frac" in grp else None,
                "median_blur_score": _safe_median(grp["blur_score"]) if "blur_score" in grp else None,
            }
        )
    summary_df = pd.DataFrame(summary_rows)
    summary_path = write_table(summary_df, out_dir / "slide_qc_summary.tsv")

    figures: list[str] = []
    try:
        configure_matplotlib()
        import matplotlib.pyplot as plt

        fig, axes = plt.subplots(1, 2, figsize=(10, 4))
        tf_vals = pd.to_numeric(df["tissue_frac"], errors="coerce").dropna() if "tissue_frac" in df.columns else pd.Series(dtype=float)
        if len(tf_vals) > 0:
            axes[0].hist(tf_vals, bins=min(25, max(1, len(tf_vals))), color="#3B82F6", alpha=0.8)
            axes[0].axvline(min_tissue_frac, color="#DC2626", linestyle="--", label=f"min={min_tissue_frac}")
            axes[0].set_ylim(0, axes[0].get_ylim()[1] * 1.18)
            axes[0].set_xlabel("Tissue Fraction")
            axes[0].set_ylabel("Tile Count")
            axes[0].set_title("Tile Tissue Coverage")
            axes[0].legend(loc="upper center", frameon=False)
        else:
            axes[0].text(0.5, 0.5, "No valid tissue_frac values", ha="center", va="center")

        bs_vals = pd.to_numeric(df["blur_score"], errors="coerce").dropna() if "blur_score" in df.columns else pd.Series(dtype=float)
        if len(bs_vals) > 0:
            axes[1].hist(bs_vals, bins=min(25, max(1, len(bs_vals))), color="#10B981", alpha=0.8)
            axes[1].axvline(min_blur_score, color="#DC2626", linestyle="--", label=f"min={min_blur_score}")
            axes[1].set_ylim(0, axes[1].get_ylim()[1] * 1.18)
            axes[1].set_xlabel("Blur / Sharpness Score")
            axes[1].set_ylabel("Tile Count")
            axes[1].set_title("Tile Sharpness Distribution")
            axes[1].legend(loc="upper center", frameon=False)
        else:
            axes[1].text(0.5, 0.5, "No valid blur_score values", ha="center", va="center")

        fig.tight_layout()
        figures.append(save_fig(fig, out_dir / "tile_qc_summary.png"))
    except Exception:  # noqa: BLE001
        pass

    emit(
        {
            "status": "ok",
            "n_tiles_total": int(n_total),
            "n_tiles_passed": int(len(passed_df)),
            "pass_rate": round(len(passed_df) / n_total, 4),
            "thresholds": {
                "min_tissue_frac": min_tissue_frac,
                "max_blank_frac": max_blank_frac,
                "min_blur_score": min_blur_score,
                "max_stain_z": max_stain_z,
            },
            "tables": [passed_path, summary_path, all_path],
            "figures": figures,
        },
        tool="path_tile_qc",
        skill=SKILL_NAME,
        input_path=input_path,
        artifacts=[passed_path, summary_path, *figures],
        scientific_context={
            passed_path: {
                "entityType": "wsi_tiles_qc_passed",
                "nTilesTotal": int(n_total),
                "nTilesPassed": int(len(passed_df)),
            },
            summary_path: {
                "entityType": "slide_qc_summary",
                "nSlides": int(len(summary_df)),
            },
        },
    )


if __name__ == "__main__":
    main()
