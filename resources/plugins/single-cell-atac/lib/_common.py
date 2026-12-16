#!/usr/bin/env python3
"""Shared utilities for the pure-Python single-cell-atac (SnapATAC2 + Scanpy + Click) toolkit.

Conventions:
  * All CLI scripts use Click (`@click.command`).
  * stdout carries exactly one JSON object; all diagnostics/progress go to stderr.
  * Every SnapATAC2 backed AnnData is opened inside a safe close helper so HDF5
    handles are never leaked or corrupted on error.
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

SKILL_NAME = "scatac-workflow"
MAX_PRESENTED_ARTIFACTS = 8


def info(*parts: Any) -> None:
    click.echo("[scatac] " + "".join(str(p) for p in parts), err=True)


def fail(message: str, code: int = 1) -> None:
    click.echo(f"[scatac] error: {message}", err=True)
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
    tables = {".tsv": "text/tab-separated-values", ".csv": "text/csv", ".bed": "text/tab-separated-values"}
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


def resolve_chrom_sizes(genome: str, chrom_sizes_path: str | None = None) -> dict[str, int]:
    """Return chromosome size dict from a 2-column file or snapatac2.genome preset."""
    if chrom_sizes_path:
        p = Path(chrom_sizes_path)
        if not p.is_file():
            raise FileNotFoundError(f"chrom_sizes file not found: {p}")
        sizes: dict[str, int] = {}
        with open(p, "r", encoding="utf-8") as fh:
            for line in fh:
                parts = line.strip().split()
                if len(parts) >= 2 and parts[1].isdigit():
                    sizes[parts[0]] = int(parts[1])
        if not sizes:
            raise ValueError(f"No valid chrom sizes parsed from {p}")
        return sizes
    import snapatac2 as snap

    preset = getattr(snap.genome, genome, None)
    if preset is None:
        raise ValueError(f"Unknown genome preset '{genome}'. Use hg38, mm10, hg19, mm39, or pass --chrom_sizes.")
    return dict(preset.chrom_sizes)


@contextlib.contextmanager
def open_snap(path: str | Path, backed: str | None = "r"):
    """Open a SnapATAC2 AnnData safely and guarantee .close() on exit if backed."""
    import snapatac2 as snap

    adata = snap.read(str(path), backed=backed)
    try:
        yield adata
    finally:
        if backed is not None and hasattr(adata, "close"):
            try:
                adata.close()
            except Exception:  # noqa: BLE001
                pass


def load_in_memory_adata(path: str | Path):
    """Load .h5ad, .csv/.tsv peak matrix, or 10x .h5 into an in-memory AnnData."""
    import anndata as ad
    import pandas as pd
    import scanpy as sc

    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"Input path does not exist: {p}")
    low = p.name.lower()
    with redirect_to_stderr():
        if p.is_dir():
            adata = sc.read_10x_mtx(str(p), cache=False)
        elif low.endswith(".h5ad"):
            adata = ad.read_h5ad(str(p))
        elif low.endswith(".h5"):
            adata = sc.read_10x_h5(str(p))
        elif low.endswith(".csv") or low.endswith(".csv.gz"):
            df = pd.read_csv(str(p), index_col=0).apply(pd.to_numeric, errors="coerce").fillna(0.0)
            adata = ad.AnnData(X=df.T.to_numpy(dtype=np.float32), obs=pd.DataFrame(index=df.columns.astype(str)), var=pd.DataFrame(index=df.index.astype(str)))
        elif low.endswith(".tsv") or low.endswith(".tsv.gz"):
            df = pd.read_csv(str(p), sep="\t", index_col=0).apply(pd.to_numeric, errors="coerce").fillna(0.0)
            adata = ad.AnnData(X=df.T.to_numpy(dtype=np.float32), obs=pd.DataFrame(index=df.columns.astype(str)), var=pd.DataFrame(index=df.index.astype(str)))
        else:
            raise ValueError(f"Unsupported matrix format '{p.name}'.")
        adata.var_names_make_unique()
        adata.obs_names_make_unique()
    if adata.n_obs == 0 or adata.n_vars == 0:
        raise ValueError(f"Loaded empty AnnData ({adata.n_obs} x {adata.n_vars}) from {p}")
    return adata


def obs_to_pandas(adata: Any):
    """Convert SnapATAC2 backed adata.obs (Polars/Rust) or AnnData obs safely to a pandas DataFrame."""
    import pandas as pd

    obs = adata.obs
    if isinstance(obs, pd.DataFrame):
        return obs.copy()
    if hasattr(obs, "to_pandas"):
        return obs.to_pandas()
    if not hasattr(obs, "columns"):
        obs = obs[:]
        if isinstance(obs, pd.DataFrame):
            return obs.copy()
        if hasattr(obs, "to_pandas"):
            return obs.to_pandas()
    return pd.DataFrame({str(c): list(obs[c]) for c in obs.columns})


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
