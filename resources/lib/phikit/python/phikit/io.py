"""UTF-8 safe I/O, atomic file replacement, and stdout/stderr JSON emitters for Phi plugins."""
from __future__ import annotations

import json
import os
import sys
import tempfile
import time
from pathlib import Path
from typing import Any, IO

from .redact import is_sensitive_key, redact_secrets


def read_text(path: str | os.PathLike[str], *, encoding: str = "utf-8", errors: str = "strict") -> str:
    return Path(path).read_text(encoding=encoding, errors=errors)


def open_text(
    path: str | os.PathLike[str],
    mode: str = "r",
    *,
    encoding: str = "utf-8",
    newline: str | None = "",
) -> IO[str]:
    return open(path, mode, encoding=encoding, newline=newline)


def replace_with_retry(
    src: str | os.PathLike[str],
    dst: str | os.PathLike[str],
    *,
    retries: int = 6,
    delay: float = 0.05,
) -> None:
    """Atomically replace dst with src, retrying transient Windows file-lock errors."""
    last_err: OSError | None = None
    for attempt in range(max(1, retries)):
        try:
            os.replace(src, dst)
            return
        except PermissionError as exc:
            last_err = exc
            if attempt + 1 >= retries:
                raise
            time.sleep(delay * (attempt + 1))
    if last_err is not None:
        raise last_err


def write_text(
    path: str | os.PathLike[str],
    text: str,
    *,
    encoding: str = "utf-8",
    newline: str = "\n",
) -> Path:
    """Atomically write UTF-8 text to path using a same-directory temp file."""
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(prefix=f".{target.name}.", suffix=".tmp", dir=str(target.parent))
    tmp_path = Path(tmp_name)
    try:
        with os.fdopen(fd, "w", encoding=encoding, newline=newline) as fh:
            fh.write(text)
        replace_with_retry(tmp_path, target)
    except BaseException:
        try:
            tmp_path.unlink(missing_ok=True)
        except OSError:
            pass
        raise
    return target


def _write_utf8_stream(stream: Any, payload: str) -> None:
    data = payload.encode("utf-8")
    buf = getattr(stream, "buffer", None)
    if buf is not None:
        buf.write(data)
        buf.flush()
    else:
        stream.write(payload)
        stream.flush()


def _json_default(value: Any) -> Any:
    if isinstance(value, Path):
        return str(value)
    try:
        return float(value)
    except (TypeError, ValueError):
        return str(value)


def emit(obj: Any, *, exit_code: int = 0) -> None:
    """Emit a single UTF-8 JSON object to stdout and exit."""
    payload = json.dumps(obj, ensure_ascii=False, default=_json_default) + "\n"
    _write_utf8_stream(sys.stdout, payload)
    sys.exit(exit_code)


def _redact_value(value: Any, _seen: set[int] | None = None) -> Any:
    if isinstance(value, str):
        return redact_secrets(value)
    if not isinstance(value, (list, tuple, dict)):
        return value
    seen = set() if _seen is None else _seen
    obj_id = id(value)
    if obj_id in seen:
        return "[CYCLIC]"
    seen.add(obj_id)
    try:
        if isinstance(value, (list, tuple)):
            return [_redact_value(item, seen) for item in value]
        out: dict[Any, Any] = {}
        for k, v in value.items():
            if isinstance(k, str) and is_sensitive_key(k) and isinstance(v, str) and v:
                out[k] = "[REDACTED]"
            else:
                out[k] = _redact_value(v, seen)
        return out
    finally:
        seen.discard(obj_id)


def fail(
    msg: str,
    *,
    code: str | None = None,
    fix: str | None = None,
    details: Any = None,
    exit_code: int = 1,
) -> None:
    """Emit a structured UTF-8 JSON error object to stdout and exit non-zero."""
    body: dict[str, Any] = {"error": redact_secrets(str(msg))}
    if code is not None:
        body["code"] = code
    if fix is not None:
        body["fix"] = redact_secrets(str(fix))
    if details is not None:
        body["details"] = _redact_value(details)
    emit(body, exit_code=exit_code)


def info(msg: str) -> None:
    """Write a UTF-8 diagnostic line to stderr with secret redaction."""
    _write_utf8_stream(sys.stderr, redact_secrets(str(msg)).rstrip("\n") + "\n")
