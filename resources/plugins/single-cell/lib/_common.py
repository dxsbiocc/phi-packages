#!/usr/bin/env python3
"""Shared utilities for the pure-Python single-cell RNA-seq (scanpy-workflow) CLI toolkit.

Conventions:
  * All CLI scripts use Click (`@click.command`) for argument parsing.
  * stdout carries exactly one JSON object; all logs and scanpy output go to stderr.
  * Every written figure/table gets a contractVersion 1.0.0 `.phi-artifact.json` sidecar
    with `x-scientificContext` metadata when applicable.
  * All text file I/O specifies explicit `encoding="utf-8"` for W-05 portability.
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

SKILL_NAME = "scrnaseq-workflow"
MAX_PRESENTED_ARTIFACTS = 8


def info(*parts: Any) -> None:
    """Write a diagnostic message to stderr."""
    msg = "".join(str(p) for p in parts)
    click.echo(f"[sc] {msg}", err=True)


def fail(message: str, code: int = 1) -> None:
    """Emit a structured JSON error to stdout, log to stderr, and exit non-zero."""
    click.echo(f"[sc] error: {message}", err=True)
    click.echo(json.dumps({"error": str(message)}, indent=2, ensure_ascii=False))
    sys.exit(code)


def handle_errors(fn: Callable[..., Any]) -> Callable[..., Any]:
    """Decorator for Click command callbacks to convert exceptions into JSON errors."""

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
    """Redirect stdout to stderr while running chatty libraries (scanpy/harmonypy)."""
    with contextlib.redirect_stdout(sys.stderr):
        yield


def clean_json(value: Any) -> Any:
    """Recursively convert numpy/pandas scalars and arrays into JSON-serializable types."""
    if isinstance(value, np.generic):
        item = value.item()
        if isinstance(item, float) and (np.isnan(item) or np.isinf(item)):
            return None
        return item
    if isinstance(value, np.ndarray):
        return [clean_json(v) for v in value.tolist()]
    if isinstance(value, float):
        if np.isnan(value) or np.isinf(value):
            return None
        return value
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
    """Flatten repeated Click options and comma-separated values into a clean list."""
    if not values:
        return []
    raw_items = [values] if isinstance(values, str) else list(values)
    out: list[str] = []
    for item in raw_items:
        for part in str(item).split(","):
            s = part.strip()
            if s:
                out.append(s)
    return out


def parse_float_list(values: Sequence[str] | str | None, default: list[float]) -> list[float]:
    """Parse repeated or comma-separated numeric values into a list of floats."""
    tokens = parse_list_opt(values)
    if not tokens:
        return list(default)
    result: list[float] = []
    for tok in tokens:
        try:
            result.append(float(tok))
        except ValueError as exc:
            raise ValueError(f"Expected numeric value, got '{tok}'") from exc
    return result


def sorted_levels(series: Any) -> list[str]:
    """Return sorted unique string levels (numeric-aware when all levels are numeric)."""
    vals = sorted({str(v) for v in series if v is not None and str(v) != "nan"})
    try:
        return sorted(vals, key=lambda x: float(x))
    except ValueError:
        return vals


def configure_matplotlib() -> None:
    """Configure headless matplotlib backend and publication-clean defaults."""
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
            "axes.titlesize": 11,
            "axes.labelsize": 10,
        }
    )


def save_fig(fig: Any, path: str | Path) -> str:
    """Save a matplotlib Figure to PNG and close it."""
    import matplotlib.pyplot as plt

    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    return str(out)


def _sha256_file(path: str | Path) -> str:
    """Stream-hash a file with SHA-256 (avoids loading huge files into RAM)."""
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
    """Write a `<file>.phi-artifact.json` descriptor (contractVersion 1.0.0)."""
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
                    fig_block["widthPx"] = int(w)
                    fig_block["heightPx"] = int(h)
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
            desc["provenance"]["inputs"] = [
                {"path": str(input_path), "sha256": _sha256_file(input_path)}
            ]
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
    """Attach artifact sidecars and print the single JSON payload to stdout."""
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
        sidecar = write_artifact_sidecar(
            p,
            tool=tool,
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


def infer_value_semantics(matrix: Any) -> str:
    """Heuristic check of whether an expression matrix holds raw counts, lognorm, or scaled values."""
    import scipy.sparse as sp

    if sp.issparse(matrix):
        data = np.asarray(matrix.data)
    else:
        data = np.asarray(matrix).ravel()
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


def _decode_loom_array(arr: np.ndarray) -> np.ndarray:
    """Decode HDF5 byte-string arrays from .loom attributes to UTF-8 strings."""
    if arr.dtype.kind == "S":
        return np.char.decode(arr, "utf-8", errors="replace")
    if arr.dtype.kind == "O":
        return np.array(
            [x.decode("utf-8", errors="replace") if isinstance(x, (bytes, bytearray, np.bytes_)) else x for x in arr.flat],
            dtype=object,
        ).reshape(arr.shape)
    return arr


def _read_loom_attrs(group: Any, expected_len: int, index_candidates: tuple[str, ...]) -> tuple[Any, dict[str, np.ndarray]]:
    import h5py
    import pandas as pd

    cols: dict[str, Any] = {}
    multi: dict[str, np.ndarray] = {}
    if group is not None:
        for key, ds in group.items():
            if not isinstance(ds, h5py.Dataset):
                continue
            val = _decode_loom_array(ds[()])
            if val.ndim == 1 and len(val) == expected_len:
                cols[key] = val
            elif val.ndim >= 2 and val.shape[0] == expected_len:
                multi[key] = val
    df = pd.DataFrame(cols)
    for cand in index_candidates:
        if cand in df.columns:
            df.index = pd.Index(df.pop(cand).astype(str))
            break
    else:
        df.index = pd.Index([str(i) for i in range(expected_len)])
    return df, multi


def read_loom_h5py(path: str | Path) -> Any:
    """Read a .loom HDF5 file directly into AnnData (anndata.io.read_loom was removed in anndata 0.14)."""
    import anndata as ad
    import h5py
    import scipy.sparse as sp

    with h5py.File(str(path), "r") as f:
        if "matrix" not in f or not isinstance(f["matrix"], h5py.Dataset) or f["matrix"].ndim != 2:
            raise ValueError(f"Invalid .loom file (missing 2D '/matrix' dataset): {path}")
        n_genes, n_cells = f["matrix"].shape
        X = sp.csr_matrix(f["matrix"][()].T)
        obs, obsm = _read_loom_attrs(
            f["col_attrs"] if "col_attrs" in f else None,
            n_cells,
            ("obs_names", "CellID", "cell_id", "barcode", "Barcode"),
        )
        var, varm = _read_loom_attrs(
            f["row_attrs"] if "row_attrs" in f else None,
            n_genes,
            ("var_names", "Gene", "gene_name", "gene_names", "Accession"),
        )
        layers: dict[str, Any] = {}
        if "layers" in f and isinstance(f["layers"], h5py.Group):
            for key, ds in f["layers"].items():
                if isinstance(ds, h5py.Dataset) and ds.shape == (n_genes, n_cells):
                    layers[key] = sp.csr_matrix(ds[()].T)

    return ad.AnnData(
        X=X,
        obs=obs,
        var=var,
        layers=layers or None,
        obsm=obsm or None,
        varm=varm or None,
    )


def load_adata(
    path: str | Path,
    *,
    var_names: str = "gene_symbols",
    min_cells: int = 0,
    min_genes: int = 0,
) -> Any:
    """Load an AnnData object from .h5ad, 10x mtx dir, 10x .h5, .loom, or .csv/.tsv.

    Preserves raw counts in `adata.layers["counts"]` whenever the input matrix looks like
    non-negative counts and no counts layer already exists.
    """
    import scanpy as sc
    import scipy.sparse as sp

    p = Path(path)
    if not p.exists():
        raise FileNotFoundError(f"Input path does not exist: {p}")

    with redirect_to_stderr():
        if p.is_dir():
            adata = sc.read_10x_mtx(str(p), var_names=var_names, cache=False)
        else:
            low = p.name.lower()
            if low.endswith(".h5ad"):
                adata = sc.read_h5ad(str(p))
            elif low.endswith(".h5"):
                adata = sc.read_10x_h5(str(p))
            elif low.endswith(".loom"):
                adata = read_loom_h5py(p)
            elif low.endswith(".csv") or low.endswith(".csv.gz"):
                import anndata as ad
                import pandas as pd

                df = pd.read_csv(str(p), index_col=0).apply(pd.to_numeric, errors="coerce").fillna(0.0)
                adata = ad.AnnData(X=df.T.to_numpy(dtype=np.float32), obs=pd.DataFrame(index=df.columns.astype(str)), var=pd.DataFrame(index=df.index.astype(str)))
            elif low.endswith(".tsv") or low.endswith(".tsv.gz") or low.endswith(".txt"):
                import anndata as ad
                import pandas as pd

                df = pd.read_csv(str(p), sep="\t", index_col=0).apply(pd.to_numeric, errors="coerce").fillna(0.0)
                adata = ad.AnnData(X=df.T.to_numpy(dtype=np.float32), obs=pd.DataFrame(index=df.columns.astype(str)), var=pd.DataFrame(index=df.index.astype(str)))
            else:
                raise ValueError(
                    f"Unsupported input format '{p.name}'. Expected .h5ad, 10x directory, .h5, .loom, .csv, or .tsv."
                )

        adata.var_names_make_unique()
        adata.obs_names_make_unique()

        if adata.n_obs == 0 or adata.n_vars == 0:
            raise ValueError(f"Loaded empty AnnData ({adata.n_obs} cells x {adata.n_vars} genes) from {p}")

        if min_cells > 0:
            sc.pp.filter_genes(adata, min_cells=min_cells)
        if min_genes > 0:
            sc.pp.filter_cells(adata, min_genes=min_genes)

        if "counts" not in adata.layers:
            sem = infer_value_semantics(adata.X)
            if sem == "raw_counts":
                adata.layers["counts"] = (
                    adata.X.copy() if sp.issparse(adata.X) else np.array(adata.X, copy=True)
                )

    return adata


def save_adata(adata: Any, path: str | Path) -> str:
    """Persist AnnData to `.h5ad`, creating parent directories as needed."""
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    with redirect_to_stderr():
        adata.write_h5ad(str(out))
    return str(out)


def get_expression_matrix(adata: Any, layer: str | None = None) -> tuple[Any, str]:
    """Select an unscaled expression matrix (preferring `lognorm` -> `adata.raw` -> `adata.X`)."""
    if layer and layer in adata.layers:
        return adata.layers[layer], f"layers[{layer}]"
    if "lognorm" in adata.layers:
        return adata.layers["lognorm"], "layers[lognorm]"
    if adata.raw is not None and adata.raw.n_vars == adata.n_vars:
        return adata.raw.X, "raw.X"
    return adata.X, "X"


def bh_fdr(pvalues: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR adjustment handling NaNs gracefully."""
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
