"""Standard module output envelope builder (§8.5.4)."""
from __future__ import annotations

import os
import platform
import sys
from typing import Any, Iterable

_STATUS_RANK = {"ok": 0, "pass": 0, "warn": 1, "fail": 2}


def _detect_host() -> dict[str, str]:
    sys_name = sys.platform
    machine = platform.machine().lower()
    if sys_name.startswith("win"):
        plat = "win-x64"
    elif sys_name == "darwin":
        plat = "darwin-arm64" if machine in ("arm64", "aarch64") else "darwin-x64"
    else:
        plat = "linux-x64"
    return {
        "platform": os.environ.get("PHI_HOST_PLATFORM", plat),
        "executor": os.environ.get("PHI_EXECUTOR", "native"),
    }


def make_envelope(
    module: str,
    topic: str,
    stack: str,
    *,
    method: dict[str, Any] | None = None,
    gates: Iterable[dict[str, Any]] = (),
    metrics: dict[str, Any] | None = None,
    outputs: dict[str, Any] | None = None,
    artifacts: Iterable[str] = (),
    next_topics: Iterable[str] = (),
    scientific_context: dict[str, Any] | None = None,
    host: dict[str, str] | None = None,
) -> dict[str, Any]:
    gate_list = list(gates)
    worst = 0
    for g in gate_list:
        worst = max(worst, _STATUS_RANK.get(str(g.get("status", "pass")).lower(), 0))
    status = "fail" if worst >= 2 else ("warn" if worst == 1 else "ok")

    env: dict[str, Any] = {
        "module": module,
        "topic": topic,
        "stack": stack,
        "host": host or _detect_host(),
        "status": status,
        "gates": gate_list,
        "metrics": dict(metrics or {}),
        "outputs": dict(outputs or {}),
        "artifacts": list(artifacts),
        "next": list(next_topics),
    }
    if method is not None:
        env["method"] = method
    if scientific_context:
        env["x-scientificContext"] = scientific_context
    return env
