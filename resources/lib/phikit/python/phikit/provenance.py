"""Streaming SHA-256 provenance hashing with in-process and optional project-level caching."""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
from typing import Any

from .io import write_text

DEFAULT_HASH_MAX_BYTES = 2 * 1024 * 1024 * 1024  # 2 GiB
CHUNK_SIZE = 1024 * 1024  # 1 MiB

_MEM_CACHE: dict[tuple[str, int, int], str] = {}


def _resolve_max_bytes(max_bytes: int | None) -> int:
    if max_bytes is not None:
        return int(max_bytes)
    raw = os.environ.get("PHI_HASH_MAX_BYTES")
    if raw:
        try:
            return max(0, int(raw))
        except ValueError:
            pass
    return DEFAULT_HASH_MAX_BYTES


def clear_hash_cache() -> None:
    """Clear the in-process SHA-256 cache (primarily for tests)."""
    _MEM_CACHE.clear()


def _load_disk_cache(cache_file: Path) -> dict[str, Any]:
    if not cache_file.is_file():
        return {}
    try:
        data = json.loads(cache_file.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else {}
    except (OSError, json.JSONDecodeError):
        return {}


def _save_disk_cache(cache_file: Path, data: dict[str, Any]) -> None:
    try:
        write_text(cache_file, json.dumps(data, ensure_ascii=False, indent=2) + "\n")
    except OSError:
        pass


def _stream_sha256(path: Path) -> str:
    with open(path, "rb") as fh:
        if hasattr(hashlib, "file_digest"):
            return hashlib.file_digest(fh, "sha256").hexdigest()
        h = hashlib.sha256()
        while True:
            chunk = fh.read(CHUNK_SIZE)
            if not chunk:
                break
            h.update(chunk)
        return h.hexdigest()


def file_sha256(
    path: str | os.PathLike[str],
    *,
    max_bytes: int | None = None,
    cache_file: str | os.PathLike[str] | None = None,
) -> str | None:
    """Return hex SHA-256 of path via streaming I/O, or None if file exceeds max_bytes."""
    p = Path(path)
    st = p.stat()
    limit = _resolve_max_bytes(max_bytes)
    if st.st_size > limit:
        return None

    real = os.path.realpath(p)
    mem_key = (real, st.st_size, st.st_mtime_ns)
    cached = _MEM_CACHE.get(mem_key)
    if cached is not None:
        return cached

    disk_path = Path(cache_file) if cache_file is not None else None
    disk_data: dict[str, Any] = {}
    disk_key = f"{real}|{st.st_size}|{st.st_mtime_ns}"
    if disk_path is not None:
        disk_data = _load_disk_cache(disk_path)
        hit = disk_data.get(disk_key)
        if isinstance(hit, str) and len(hit) == 64:
            _MEM_CACHE[mem_key] = hit
            return hit

    digest = _stream_sha256(p)
    _MEM_CACHE[mem_key] = digest
    if disk_path is not None:
        disk_data[disk_key] = digest
        _save_disk_cache(disk_path, disk_data)
    return digest
