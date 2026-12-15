#!/usr/bin/env python3
"""Fit and audit 2D rigid/similarity/affine WSI-to-spatial coordinate registration."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import click
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "lib"))
from _common import (  # noqa: E402
    apply_2d_transform,
    configure_matplotlib,
    emit,
    fit_2d_transform,
    handle_errors,
    read_table,
    save_fig,
    write_table,
)

SKILL_NAME = "pathology-spatial-bridge"


def _loocv_rmse(src: np.ndarray, dst: np.ndarray, mode: str) -> float | None:
    n = src.shape[0]
    min_pts = 3 if mode == "affine" else 2
    if n <= min_pts:
        return None
    sq_errs: list[float] = []
    for i in range(n):
        mask = np.ones(n, dtype=bool)
        mask[i] = False
        try:
            mat = fit_2d_transform(src[mask], dst[mask], mode=mode)
        except ValueError:
            return None
        pred = apply_2d_transform(src[i : i + 1], mat)[0]
        sq_errs.append(float(np.sum((pred - dst[i]) ** 2)))
    return float(np.sqrt(np.mean(sq_errs)))


@click.command()
@click.option("--landmarks", "landmarks_path", required=True, type=click.Path(exists=True, dir_okay=False))
@click.option("--output-dir", "--output_dir", "output_dir", required=True, type=click.Path(file_okay=False))
@click.option("--mode", default="similarity", type=click.Choice(["rigid", "similarity", "affine"]), show_default=True)
@click.option("--coords-table", "--coords_table", "coords_table", default=None, type=click.Path(exists=True, dir_okay=False))
@click.option("--x-col", "--x_col", "x_col", default="x_um", type=str, show_default=True)
@click.option("--y-col", "--y_col", "y_col", default="y_um", type=str, show_default=True)
@handle_errors
def main(
    landmarks_path: str,
    output_dir: str,
    mode: str,
    coords_table: str | None,
    x_col: str,
    y_col: str,
) -> None:
    lm = read_table(landmarks_path)
    required = {"src_x", "src_y", "dst_x", "dst_y"}
    missing = sorted(required - set(lm.columns))
    if missing:
        raise ValueError(f"Landmarks table missing required columns: {', '.join(missing)}")

    src = lm[["src_x", "src_y"]].to_numpy(dtype=np.float64)
    dst = lm[["dst_x", "dst_y"]].to_numpy(dtype=np.float64)

    matrix = fit_2d_transform(src, dst, mode=mode)
    pred = apply_2d_transform(src, matrix)
    residuals = np.linalg.norm(pred - dst, axis=1)
    rmse = float(np.sqrt(np.mean(residuals ** 2)))
    max_err = float(np.max(residuals))
    loocv = _loocv_rmse(src, dst, mode=mode)
    det_linear = float(np.linalg.det(matrix[:2, :2]))
    effective_scale = float(np.sqrt(abs(det_linear)))

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    lm_out = lm.copy()
    lm_out["pred_x"] = np.round(pred[:, 0], 4)
    lm_out["pred_y"] = np.round(pred[:, 1], 4)
    lm_out["residual_err"] = np.round(residuals, 4)
    residuals_path = write_table(lm_out, out_dir / "landmark_residuals.tsv")

    transform_doc = {
        "mode": mode,
        "n_landmarks": int(len(lm)),
        "matrix_3x3": matrix.tolist(),
        "det_linear": det_linear,
        "effective_scale": effective_scale,
        "train_rmse": rmse,
        "max_residual": max_err,
        "loocv_rmse": loocv,
    }
    transform_path = out_dir / "registration_transform.json"
    transform_path.write_text(json.dumps(transform_doc, indent=2) + "\n", encoding="utf-8")

    tables = [residuals_path]
    mapped_path: str | None = None
    n_mapped = 0
    if coords_table:
        cdf = read_table(coords_table)
        if x_col not in cdf.columns or y_col not in cdf.columns:
            raise ValueError(f"coords_table missing coordinate columns '{x_col}' / '{y_col}'")
        pts = cdf[[x_col, y_col]].to_numpy(dtype=np.float64)
        if pts.size > 0 and not np.all(np.isfinite(pts)):
            raise ValueError(f"coords_table contains NaN or Inf values in '{x_col}' / '{y_col}'")
        mapped = apply_2d_transform(pts, matrix)
        cdf_out = cdf.copy()
        cdf_out["src_x_orig"] = pts[:, 0]
        cdf_out["src_y_orig"] = pts[:, 1]
        cdf_out["x_um"] = np.round(mapped[:, 0], 4)
        cdf_out["y_um"] = np.round(mapped[:, 1], 4)
        mapped_path = write_table(cdf_out, out_dir / "registered_coords.tsv")
        tables.insert(0, mapped_path)
        n_mapped = len(cdf_out)

    figures: list[str] = []
    try:
        configure_matplotlib()
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(5.5, 5.2))
        ax.scatter(dst[:, 0], dst[:, 1], c="#2563EB", s=45, label="Target landmarks")
        ax.scatter(pred[:, 0], pred[:, 1], c="#DC2626", marker="x", s=50, label="Mapped source")
        for i in range(len(dst)):
            ax.plot([dst[i, 0], pred[i, 0]], [dst[i, 1], pred[i, 1]], color="#64748B", lw=0.9)
        ax.invert_yaxis()
        ax.set_aspect("equal", adjustable="box")
        ax.set_xlabel("Target X")
        ax.set_ylabel("Target Y")
        title = f"Registration ({mode}): RMSE={rmse:.2f}"
        if loocv is not None:
            title += f", LOOCV={loocv:.2f}"
        ax.set_title(title)
        ax.legend(frameon=False)
        fig.tight_layout()
        figures.append(save_fig(fig, out_dir / "registration_qc.png"))
    except Exception:  # noqa: BLE001
        pass

    warnings: list[str] = []
    if det_linear < 0:
        warnings.append(
            f"Fitted linear transform has negative determinant ({det_linear:.4g}), indicating a mirror reflection; verify slide orientation."
        )
    elif abs(det_linear) < 1e-12:
        warnings.append(
            f"Fitted linear transform is near-singular (det={det_linear:.4g}); inspect landmarks for collinearity or collapse."
        )
    if loocv is None:
        warnings.append(
            f"Too few landmarks ({len(lm)}) to compute LOOCV RMSE for '{mode}'; add >= {(4 if mode == 'affine' else 3)} landmarks to guard against overfitting."
        )

    emit(
        {
            "status": "ok",
            "mode": mode,
            "n_landmarks": int(len(lm)),
            "train_rmse": round(rmse, 6),
            "max_residual": round(max_err, 6),
            "loocv_rmse": round(loocv, 6) if loocv is not None else None,
            "effective_scale": round(effective_scale, 6),
            "transform_json": str(transform_path),
            "registered_coords": mapped_path,
            "n_coords_mapped": int(n_mapped),
            "warnings": warnings,
            "tables": tables,
            "figures": figures,
        },
        tool="path_register_coords",
        skill=SKILL_NAME,
        input_path=landmarks_path,
        artifacts=[*tables, *figures],
        scientific_context={
            residuals_path: {
                "entityType": "registration_residuals",
                "mode": mode,
                "trainRmse": rmse,
                "loocvRmse": loocv,
            }
        },
    )


if __name__ == "__main__":
    main()
