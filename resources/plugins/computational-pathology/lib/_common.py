#!/usr/bin/env python3
"""Shared utilities for the pure-Python computational-pathology plugin (path_*).

Conventions:
  * All CLI scripts use Click (`@click.command`).
  * stdout emits exactly one JSON object; diagnostics go to stderr.
  * Every written figure/table receives a contractVersion 1.0.0 `.phi-artifact.json`
    sidecar with provenance and `x-scientificContext` metadata.
  * Never open or dynamically evaluate untrusted `.h5path` files.
"""

from __future__ import annotations

import datetime
import functools
import hashlib
import json
import math
import os
import struct
import sys
from pathlib import Path
from typing import Any, Callable, Iterable

import click
import numpy as np

SKILL_DEFAULT = "computational-pathology"
MAX_PRESENTED_ARTIFACTS = 8
CLINICAL_DISCLAIMER = (
    "Research-only computational pathology output. Not a medical device or "
    "clinical decision-support tool; do not use for diagnosis, grading, staging, or treatment."
)

# Direct patient identifier columns that must never be copied blindly into AnnData obs
FORBIDDEN_PHI_COLUMNS = frozenset(
    {
        "patient_name",
        "patientname",
        "mrn",
        "medical_record_number",
        "dob",
        "date_of_birth",
        "patient_birth_date",
        "patientbirthdate",
        "ssn",
        "social_security_number",
        "patient_address",
        "patientaddress",
        "phone",
        "email",
    }
)


def info(*parts: Any) -> None:
    click.echo("[path] " + "".join(str(p) for p in parts), err=True)


def fail(message: str, code: int = 1) -> None:
    click.echo(f"[path] error: {message}", err=True)
    click.echo(json.dumps({"error": str(message)}, indent=2, ensure_ascii=False))
    sys.exit(code)


def handle_errors(fn: Callable[..., Any]) -> Callable[..., Any]:
    @functools.wraps(fn)
    def wrapper(*args: Any, **kwargs: Any) -> Any:
        try:
            return fn(*args, **kwargs)
        except SystemExit:
            raise
        except Exception as exc:  # noqa: BLE001
            fail(f"{type(exc).__name__}: {exc}")

    return wrapper


def clean_json(value: Any) -> Any:
    if isinstance(value, np.generic):
        item = value.item()
        return None if (isinstance(item, float) and (math.isnan(item) or math.isinf(item))) else item
    if isinstance(value, np.ndarray):
        return [clean_json(v) for v in value.tolist()]
    if isinstance(value, float):
        return None if (math.isnan(value) or math.isinf(value)) else value
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, dict):
        return {str(k): clean_json(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, set)):
        return [clean_json(v) for v in value]
    if isinstance(value, (str, int, bool)) or value is None:
        return value
    return str(value)


def sha256_file(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_table(path: str | Path) -> Any:
    """Read TSV, CSV, or Parquet table into a pandas DataFrame."""
    import pandas as pd

    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(f"Table file does not exist: {p}")
    low = p.name.lower()
    if low.endswith(".parquet"):
        return pd.read_parquet(p)
    sep = "\t" if low.endswith((".tsv", ".tsv.gz", ".txt")) else ","
    return pd.read_csv(p, sep=sep)


def write_table(df: Any, path: str | Path) -> str:
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    low = out.name.lower()
    if low.endswith(".parquet"):
        df.to_parquet(out, index=False)
    else:
        sep = "\t" if low.endswith(".tsv") else ","
        df.to_csv(out, sep=sep, index=False)
    return str(out)


def detect_phi_columns(columns: Iterable[str]) -> list[str]:
    flagged = []
    for col in columns:
        norm = str(col).strip().lower().replace("-", "_").replace(" ", "_")
        if norm in FORBIDDEN_PHI_COLUMNS:
            flagged.append(str(col))
    return flagged


def configure_matplotlib() -> None:
    os.environ.setdefault("MPLBACKEND", "Agg")
    import matplotlib

    matplotlib.use("Agg", force=True)
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "figure.dpi": 150,
            "savefig.dpi": 150,
            "savefig.bbox": "tight",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "font.size": 10,
        }
    )


def save_fig(fig: Any, path: str | Path) -> str:
    import matplotlib.pyplot as plt

    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    return str(out)


def write_artifact_sidecar(
    path: str | Path,
    *,
    tool: str,
    skill: str = SKILL_DEFAULT,
    title: str | None = None,
    input_path: str | Path | None = None,
    scientific_context: dict[str, Any] | None = None,
) -> str | None:
    p = Path(path)
    if not p.is_file():
        return None
    ext = p.suffix.lower()
    figures = {".png": "image/png", ".pdf": "application/pdf", ".svg": "image/svg+xml"}
    tables = {".tsv": "text/tab-separated-values", ".csv": "text/csv"}
    if ext in figures:
        kind, media = "figure", figures[ext]
    elif ext in tables:
        kind, media = "table", tables[ext]
    elif ext == ".html":
        kind, media = "report", "text/html"
    else:
        return None

    stem = p.stem.replace("-", " ").replace("_", " ").strip()
    label = (title or (f"{tool}: {stem}" if stem else tool))[:200]
    desc: dict[str, Any] = {
        "contractVersion": "1.0.0",
        "kind": kind,
        "file": p.name,
        "mediaType": media,
        "title": label,
        "provenance": {
            "createdAt": datetime.datetime.now(datetime.timezone.utc).isoformat(),
            "tool": tool,
            "skill": skill,
        },
    }
    if kind == "figure":
        fig_block: dict[str, Any] = {"format": ext[1:]}
        if ext == ".png":
            try:
                with open(p, "rb") as fh:
                    hdr = fh.read(24)
                if hdr[:8] == b"\x89PNG\r\n\x1a\n":
                    w, h = struct.unpack(">II", hdr[16:24])
                    fig_block["widthPx"], fig_block["heightPx"] = int(w), int(h)
            except OSError:
                pass
        desc["figure"] = fig_block
    elif kind == "table":
        try:
            sep = "," if ext == ".csv" else "\t"
            with open(p, "r", encoding="utf-8", errors="replace") as fh:
                first = fh.readline()
                n_cols = len(first.rstrip("\r\n").split(sep)) if first else 0
                n_rows = sum(1 for _ in fh)
            desc["table"] = {"rows": max(0, n_rows), "columns": n_cols}
        except OSError:
            pass
    if input_path and os.path.isfile(str(input_path)):
        try:
            desc["provenance"]["inputs"] = [{"path": str(input_path), "sha256": sha256_file(input_path)}]
        except OSError:
            pass
    if scientific_context:
        desc["x-scientificContext"] = clean_json(scientific_context)

    sidecar = Path(f"{p}.phi-artifact.json")
    try:
        sidecar.write_text(json.dumps(desc, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        return str(sidecar)
    except OSError:
        return None


def emit(
    payload: dict[str, Any],
    *,
    tool: str,
    skill: str = SKILL_DEFAULT,
    input_path: str | Path | None = None,
    artifacts: Iterable[str | Path] | None = None,
    scientific_context: dict[str, dict[str, Any]] | None = None,
) -> None:
    out = dict(payload)
    out.setdefault("disclaimer", CLINICAL_DISCLAIMER)
    cand_paths: list[str] = []
    seen: set[str] = set()

    def _add(p: Any) -> None:
        if isinstance(p, (str, Path)):
            s = str(p)
            if s and s not in seen and os.path.isfile(s):
                seen.add(s)
                cand_paths.append(s)

    if artifacts:
        for item in artifacts:
            _add(item)
    for key in ("figures", "tables"):
        vals = out.get(key)
        if isinstance(vals, list):
            for v in vals:
                _add(v)
        elif isinstance(vals, dict):
            for v in vals.values():
                _add(v)

    sc_map = scientific_context or {}
    presentable: list[str] = []
    for p in cand_paths:
        sidecar = write_artifact_sidecar(
            p,
            tool=tool,
            skill=skill,
            input_path=input_path,
            scientific_context=sc_map.get(p),
        )
        if sidecar:
            presentable.append(p)
    if presentable:
        out["artifacts"] = presentable[:MAX_PRESENTED_ARTIFACTS]
    if sc_map:
        out.setdefault("scientificContext", clean_json(sc_map))
    click.echo(json.dumps(clean_json(out), indent=2, ensure_ascii=False))


def fit_2d_transform(src: np.ndarray, dst: np.ndarray, mode: str = "affine") -> np.ndarray:
    """Fit a 3x3 homogeneous 2D transformation matrix mapping src -> dst.

    Supported modes:
      * ``rigid``: rotation + translation (det(R) = +1, no reflection, scale = 1).
      * ``similarity``: Umeyama rotation + uniform isotropic scale + translation.
      * ``affine``: 6-DOF least-squares affine transform.
    """
    src = np.asarray(src, dtype=np.float64)
    dst = np.asarray(dst, dtype=np.float64)
    if src.ndim != 2 or dst.ndim != 2 or src.shape != dst.shape or src.shape[1] != 2:
        raise ValueError(f"Expected matching (N, 2) coordinate arrays, got {src.shape} and {dst.shape}")
    n = src.shape[0]
    min_pts = 3 if mode == "affine" else 2
    if n < min_pts:
        raise ValueError(f"Mode '{mode}' requires at least {min_pts} landmark pairs (got {n})")
    if not (np.all(np.isfinite(src)) and np.all(np.isfinite(dst))):
        raise ValueError("Landmark coordinates contain NaN or Inf values")

    if mode in ("rigid", "similarity"):
        mu_s = src.mean(axis=0)
        mu_d = dst.mean(axis=0)
        xs = src - mu_s
        xd = dst - mu_d
        var_s = float(np.sum(xs ** 2) / n)
        if var_s <= 1e-15:
            raise ValueError("Degenerate source landmarks (zero variance / coincident points)")
        cov = (xd.T @ xs) / n
        u, s, vt = np.linalg.svd(cov)
        d_sign = np.eye(2)
        if np.linalg.det(u) * np.linalg.det(vt) < 0:
            d_sign[1, 1] = -1.0
        rot = u @ d_sign @ vt
        if mode == "similarity":
            scale = float(np.trace(np.diag(s) @ d_sign) / var_s)
            if not math.isfinite(scale) or scale <= 1e-12:
                raise ValueError(
                    f"Degenerate similarity scale ({scale}); check for reflected or collapsed landmarks"
                )
        else:
            scale = 1.0
        lin = scale * rot
        trans = mu_d - lin @ mu_s
        mat = np.eye(3, dtype=np.float64)
        mat[:2, :2] = lin
        mat[:2, 2] = trans
        return mat

    if mode == "affine":
        design = np.column_stack([src, np.ones(n, dtype=np.float64)])
        rank = int(np.linalg.matrix_rank(design))
        if rank < 3:
            raise ValueError("Source landmarks are collinear (rank < 3); cannot solve 6-DOF affine transform")
        coef, *_ = np.linalg.lstsq(design, dst, rcond=None)
        mat = np.eye(3, dtype=np.float64)
        mat[:2, :] = coef.T
        return mat

    raise ValueError(f"Unsupported transform mode '{mode}'; expected rigid, similarity, or affine")


def apply_2d_transform(coords: np.ndarray, matrix: np.ndarray) -> np.ndarray:
    pts = np.asarray(coords, dtype=np.float64)
    if pts.ndim != 2 or pts.shape[1] != 2:
        raise ValueError(f"Expected (N, 2) coordinates, got {pts.shape}")
    hom = np.column_stack([pts, np.ones(pts.shape[0], dtype=np.float64)])
    return (hom @ matrix.T)[:, :2]
