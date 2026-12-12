"""Contract-1.0.0 artifact descriptor writer supporting all 6 Phi artifact kinds."""
from __future__ import annotations

import json
import os
import struct
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable

from .io import write_text
from .provenance import file_sha256

EXTENSION_MAP: dict[str, tuple[str, str]] = {
    ".png": ("figure", "image/png"),
    ".pdf": ("figure", "application/pdf"),
    ".svg": ("figure", "image/svg+xml"),
    ".tsv": ("table", "text/tab-separated-values"),
    ".csv": ("table", "text/csv"),
    ".html": ("report", "text/html"),
    ".htm": ("report", "text/html"),
    ".md": ("report", "text/markdown"),
    ".pdb": ("structure", "chemical/x-pdb"),
    ".cif": ("structure", "chemical/x-mmcif"),
    ".mmcif": ("structure", "chemical/x-mmcif"),
    ".sdf": ("molecule", "chemical/x-mdl-sdfile"),
    ".mol2": ("molecule", "chemical/x-mol2"),
    ".graphml": ("network", "application/graphml+xml"),
    ".gml": ("network", "text/plain"),
}


def _read_png_dimensions(path: Path) -> tuple[int, int] | None:
    try:
        with open(path, "rb") as fh:
            header = fh.read(24)
        if len(header) >= 24 and header[:8] == b"\x89PNG\r\n\x1a\n":
            w, h = struct.unpack(">II", header[16:24])
            if w > 0 and h > 0:
                return int(w), int(h)
    except OSError:
        pass
    return None


def write_artifact(
    path: str | os.PathLike[str],
    tool: str,
    title: str,
    *,
    skill: str | None = None,
    description: str | None = None,
    inputs: Iterable[str | os.PathLike[str]] = (),
    parameters: dict[str, Any] | None = None,
    script: str | None = None,
    shape: Any = None,
    scientific_context: dict[str, Any] | None = None,
    max_hash_bytes: int | None = None,
    hash_cache_file: str | os.PathLike[str] | None = None,
) -> str:
    """Write a contract-1.0.0 .phi-artifact.json descriptor next to path."""
    p = Path(path)
    ext = p.suffix.lower()
    if ext not in EXTENSION_MAP:
        raise ValueError(f"unsupported artifact extension: {ext!r}")
    kind, media = EXTENSION_MAP[ext]

    provenance: dict[str, Any] = {
        "createdAt": datetime.now(timezone.utc).isoformat(),
        "tool": tool,
    }
    if skill:
        provenance["skill"] = skill
    if script:
        provenance["script"] = script

    descriptor: dict[str, Any] = {
        "contractVersion": "1.0.0",
        "kind": kind,
        "file": p.name,
        "mediaType": media,
        "title": str(title)[:200],
        "provenance": provenance,
    }
    if description:
        descriptor["description"] = str(description)[:2000]

    if kind == "figure":
        block: dict[str, Any] = {"format": ext[1:]}
        if ext == ".png":
            dims = _read_png_dimensions(p)
            if dims is not None:
                block["widthPx"], block["heightPx"] = dims
        descriptor["figure"] = block
    elif kind == "table" and shape is not None:
        if isinstance(shape, dict):
            rows_n = int(shape.get("rows", 0))
            cols_val = shape.get("columns", shape.get("cols", 0))
            cols = list(cols_val) if isinstance(cols_val, (list, tuple)) else int(cols_val)
        else:
            rows_n = int(shape[0])
            cols = list(shape[1]) if isinstance(shape[1], (list, tuple)) else int(shape[1])
        descriptor["table"] = {"rows": rows_n, "columns": cols}

    if scientific_context:
        descriptor["x-scientificContext"] = scientific_context

    cwd = Path.cwd().resolve()
    prov_inputs: list[dict[str, Any]] = []
    skipped_large_inputs: list[dict[str, Any]] = []
    for raw_ip in inputs:
        ip = Path(raw_ip)
        try:
            rel = ip.resolve().relative_to(cwd)
        except ValueError:
            continue
        entry: dict[str, Any] = {"path": rel.as_posix()}
        if ip.is_file():
            digest = file_sha256(ip, max_bytes=max_hash_bytes, cache_file=hash_cache_file)
            if digest is not None:
                entry["sha256"] = digest
            else:
                st = ip.stat()
                skipped_large_inputs.append(
                    {"path": rel.as_posix(), "size": st.st_size, "mtimeNs": st.st_mtime_ns}
                )
        prov_inputs.append(entry)

    if prov_inputs:
        provenance["inputs"] = prov_inputs
    if skipped_large_inputs:
        descriptor["x-hash"] = "skipped-large"
        descriptor["x-skippedHashInputs"] = skipped_large_inputs
    if parameters:
        provenance["parameters"] = parameters

    target = p.with_name(p.name + ".phi-artifact.json")
    write_text(target, json.dumps(descriptor, ensure_ascii=False, indent=2) + "\n")
    return str(p)
