#!/usr/bin/env python3
"""Shared utilities for the pure-Python spatial-transcriptomics (Scanpy + Squidpy + Click) toolkit.

Conventions:
  * All CLI scripts use Click (`@click.command`).
  * stdout carries exactly one JSON object; all diagnostics/progress go to stderr.
  * Multi-platform loading supports .h5ad, Visium/HD, Stereo-seq (.gef/.gem), and
    imaging platforms (Xenium/CosMx/MERSCOPE) via `lib/readers/`.
  * Every written figure/table receives a contractVersion 1.0.0 `.phi-artifact.json`
    sidecar with `x-scientificContext` metadata when applicable.
"""

from __future__ import annotations

import contextlib
import datetime
import functools
import hashlib
import json
import os
import struct
import sys
from pathlib import Path
from typing import Any, Callable, Iterable, Sequence

import click
import numpy as np

SKILL_NAME = "spatial-workflow"
MAX_PRESENTED_ARTIFACTS = 8


def info(*parts: Any) -> None:
    click.echo("[st] " + "".join(str(p) for p in parts), err=True)


def fail(message: str, code: int = 1) -> None:
    click.echo(f"[st] error: {message}", err=True)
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


@contextlib.contextmanager
def redirect_to_stderr():
    with contextlib.redirect_stdout(sys.stderr):
        yield


def clean_json(value: Any) -> Any:
    if isinstance(value, np.generic):
        item = value.item()
        return None if (isinstance(item, float) and (np.isnan(item) or np.isinf(item))) else item
    if isinstance(value, np.ndarray):
        return [clean_json(v) for v in value.tolist()]
    if isinstance(value, float):
        return None if (np.isnan(value) or np.isinf(value)) else value
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, dict):
        return {str(k): clean_json(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, set)):
        return [clean_json(v) for v in value]
    if isinstance(value, (str, int, bool)) or value is None:
        return value
    return str(value)


def parse_list_opt(values: Sequence[str] | str | None) -> list[str]:
    if not values:
        return []
    raw = [values] if isinstance(values, str) else list(values)
    out: list[str] = []
    for item in raw:
        for part in str(item).split(","):
            s = part.strip()
            if s:
                out.append(s)
    return out


def parse_float_list(values: Sequence[str] | str | None, default: list[float]) -> list[float]:
    tokens = parse_list_opt(values)
    if not tokens:
        return list(default)
    return [float(tok) for tok in tokens]


def sorted_levels(series: Any) -> list[str]:
    vals = sorted({str(v) for v in series if v is not None and str(v) != "nan"})
    try:
        return sorted(vals, key=lambda x: float(x))
    except ValueError:
        return vals


def configure_matplotlib() -> None:
    os.environ.setdefault("MPLBACKEND", "Agg")
    import matplotlib

    matplotlib.use("Agg", force=True)
    import matplotlib.pyplot as plt
    import pandas as pd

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
    import pandas as pd

    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    return str(out)


def _sha256_file(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def write_artifact_sidecar(
    path: str | Path,
    *,
    tool: str,
    skill: str = SKILL_NAME,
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
            desc["provenance"]["inputs"] = [{"path": str(input_path), "sha256": _sha256_file(input_path)}]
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
    input_path: str | Path | None = None,
    artifacts: Iterable[str | Path] | None = None,
    scientific_context: dict[str, dict[str, Any]] | None = None,
) -> None:
    out = dict(payload)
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
        sidecar = write_artifact_sidecar(p, tool=tool, input_path=input_path, scientific_context=sc_map.get(p))
        if sidecar:
            presentable.append(p)
    if presentable:
        out["artifacts"] = presentable[:MAX_PRESENTED_ARTIFACTS]
    if sc_map:
        out.setdefault("scientificContext", clean_json(sc_map))
    click.echo(json.dumps(clean_json(out), indent=2, ensure_ascii=False))


def infer_value_semantics(matrix: Any) -> str:
    import scipy.sparse as sp

    data = np.asarray(matrix.data) if sp.issparse(matrix) else np.asarray(matrix).ravel()
    if data.size == 0:
        return "empty"
    sample = data[: min(data.size, 50000)]
    min_val = float(np.nanmin(sample))
    max_val = float(np.nanmax(sample))
    if min_val < -1e-6:
        return "scaled_or_centered"
    frac_int = float(np.mean(np.isclose(sample, np.round(sample), atol=1e-4)))
    if frac_int > 0.99 and max_val >= 1.0:
        return "raw_counts"
    if max_val <= 30.0:
        return "log_normalized"
    return "linear_normalized"


def _detect_spatial_kind(p: Path) -> str:
    low = p.name.lower()
    if p.is_dir():
        if (p / "cell_feature_matrix.h5").is_file() or (p / "transcripts.parquet").is_file():
            return "xenium-dir"
        if any(p.glob("*exprMat_file*")) or any(p.glob("*metadata_file*")):
            return "cosmx-dir"
        if (p / "cell_by_gene.csv").is_file() and (p / "cell_metadata.csv").is_file():
            return "merscope-dir"
        if (p / "spatial").is_dir():
            return "visium-dir"
        if (p / "matrix.mtx.gz").is_file() or (p / "matrix.mtx").is_file():
            return "10x-matrix-dir"
        return "unknown-directory"
    if low.endswith(".h5ad"):
        return "anndata"
    if low.endswith(".loom"):
        return "loom"
    if low.endswith(".gef"):
        return "stereoseq-gef"
    if low.endswith(".gem") or low.endswith(".gem.gz"):
        return "stereoseq-gem"
    if low.endswith(".h5"):
        from readers import sniff_h5  # type: ignore[import-not-found]

        return sniff_h5(str(p))
    if low.endswith((".csv", ".csv.gz", ".tsv", ".tsv.gz")):
        return "dense-table"
    return "unknown"


def load_spatial_adata(path: str | Path, *, platform: str = "auto", bin_size: int | None = None, cellbin: bool = False):
    """Load spatial AnnData from .h5ad, Visium/HD, Stereo-seq (.gef/.gem), or imaging platforms."""
    import scanpy as sc
    import scipy.sparse as sp

    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"Input path does not exist: {p}")

    with redirect_to_stderr():
        if p.is_file() and p.name.lower().endswith(".h5ad"):
            adata = sc.read_h5ad(str(p))
            detected_platform = str(adata.uns.get("spatial_platform", "h5ad"))
        else:
            from readers import read_spatial  # type: ignore[import-not-found]

            kind = _detect_spatial_kind(p)
            adata, meta = read_spatial(str(p), kind=kind, platform=platform, bin_size=bin_size, cellbin=cellbin)
            detected_platform = str(meta.get("platform", kind)) if isinstance(meta, dict) else str(kind)
            adata.uns["spatial_platform"] = detected_platform

        adata.var_names_make_unique()
        adata.obs_names_make_unique()
        if adata.n_obs == 0 or adata.n_vars == 0:
            raise ValueError(f"Loaded empty AnnData ({adata.n_obs} x {adata.n_vars}) from {p}")

        if "counts" not in adata.layers and infer_value_semantics(adata.X) == "raw_counts":
            adata.layers["counts"] = adata.X.copy() if sp.issparse(adata.X) else np.array(adata.X, copy=True)

    return adata, detected_platform


def save_adata(adata: Any, path: str | Path) -> str:
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    with redirect_to_stderr():
        adata.write_h5ad(str(out))
    return str(out)


def get_expression_matrix(adata: Any, layer: str | None = None) -> tuple[Any, str]:
    if layer and layer in adata.layers:
        return adata.layers[layer], f"layers[{layer}]"
    if "lognorm" in adata.layers:
        return adata.layers["lognorm"], "layers[lognorm]"
    if adata.raw is not None and adata.raw.n_vars == adata.n_vars:
        return adata.raw.X, "raw.X"
    return adata.X, "X"


def plot_spatial_scatter(adata: Any, color_col: str, out_path: Path, title: str | None = None) -> str:
    """Clean, image-independent spatial coordinate scatter plot (works for Visium, Stereo-seq, Xenium, etc.)."""
    import matplotlib.pyplot as plt
    import pandas as pd

    coords = np.asarray(adata.obsm["spatial"], dtype=np.float64)
    vals = adata.obs[color_col]
    fig, ax = plt.subplots(figsize=(6.2, 5.6))
    if pd.api.types.is_numeric_dtype(vals):
        pts = ax.scatter(coords[:, 0], coords[:, 1], c=vals.to_numpy(dtype=np.float64), cmap="viridis", s=10, edgecolors="none")
        fig.colorbar(pts, ax=ax, label=color_col)
    else:
        ser = vals.astype(str)
        cats = sorted_levels(ser)
        cmap = plt.get_cmap("tab20" if len(cats) > 10 else "tab10")
        for i, c in enumerate(cats):
            m = (ser == c).to_numpy()
            ax.scatter(coords[m, 0], coords[m, 1], s=10, color=cmap(i % cmap.N), label=c, edgecolors="none")
        ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False, markerscale=2, title=color_col)
    ax.invert_yaxis()
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("Spatial X")
    ax.set_ylabel("Spatial Y")
    ax.set_title(title or f"Spatial Map: {color_col}")
    fig.tight_layout()
    return save_fig(fig, out_path)


def bh_fdr(pvalues: np.ndarray) -> np.ndarray:
    p = np.asarray(pvalues, dtype=np.float64)
    out = np.full_like(p, np.nan)
    valid = np.isfinite(p)
    n = int(valid.sum())
    if n == 0:
        return out
    pv = np.clip(p[valid], 0.0, 1.0)
    order = np.argsort(pv)
    ranked = pv[order]
    adj = ranked * n / np.arange(1, n + 1, dtype=np.float64)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    adj = np.clip(adj, 0.0, 1.0)
    res = np.empty_like(pv)
    res[order] = adj
    out[valid] = res
    return out
