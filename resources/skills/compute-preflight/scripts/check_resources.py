#!/usr/bin/env python3
"""Zero-dependency cross-platform compute resource preflight probe for Phi workflows."""

from __future__ import annotations

import argparse
import ctypes
import json
import math
import os
import platform
import re
import shutil
import subprocess
import sys
from pathlib import Path
from typing import Any


def _run_cmd(argv: list[str], timeout: float = 2.0) -> str | None:
    try:
        proc = subprocess.run(
            argv,
            capture_output=True,
            text=True,
            timeout=timeout,
            check=False,
        )
        if proc.returncode == 0:
            return proc.stdout.strip()
    except (OSError, subprocess.SubprocessError):
        return None
    return None


def parse_macos_memory(memsize_raw: str | None, vm_stat_raw: str | None) -> tuple[float, float]:
    """Parse macOS total and available RAM in GB from sysctl hw.memsize and vm_stat output."""
    total_bytes = int(memsize_raw.strip()) if memsize_raw and memsize_raw.strip().isdigit() else 0
    total_gb = total_bytes / (1024**3)
    if not vm_stat_raw:
        return round(total_gb, 2), round(total_gb * 0.5, 2)

    page_match = re.search(r"page size of (\d+) bytes", vm_stat_raw)
    page_size = int(page_match.group(1)) if page_match else 4096

    def pages(label: str) -> int:
        m = re.search(rf"{re.escape(label)}:\s+(\d+)\.", vm_stat_raw)
        return int(m.group(1)) if m else 0

    avail_pages = (
        pages("Pages free")
        + pages("Pages inactive")
        + pages("Pages speculative")
        + pages("Pages purgeable")
    )
    avail_gb = (avail_pages * page_size) / (1024**3)
    if total_gb > 0:
        avail_gb = min(avail_gb, total_gb)
    return round(total_gb, 2), round(max(0.0, avail_gb), 2)


def parse_linux_meminfo(meminfo_raw: str) -> tuple[float, float]:
    """Parse Linux /proc/meminfo into (total_gb, available_gb)."""
    values: dict[str, int] = {}
    for line in meminfo_raw.splitlines():
        m = re.match(r"^(\w+):\s+(\d+)\s+kB", line)
        if m:
            values[m.group(1)] = int(m.group(2))
    total_kb = values.get("MemTotal", 0)
    avail_kb = values.get("MemAvailable", values.get("MemFree", 0) + values.get("Buffers", 0) + values.get("Cached", 0))
    if total_kb > 0:
        avail_kb = min(avail_kb, total_kb)
    return round(total_kb / (1024**2), 2), round(max(0, avail_kb) / (1024**2), 2)


def detect_memory_gb(system_name: str) -> tuple[float, float]:
    if system_name == "Darwin":
        memsize = _run_cmd(["sysctl", "-n", "hw.memsize"])
        vm_stat = _run_cmd(["vm_stat"])
        return parse_macos_memory(memsize, vm_stat)
    if system_name == "Linux":
        try:
            raw = Path("/proc/meminfo").read_text(encoding="utf-8")
            return parse_linux_meminfo(raw)
        except OSError:
            return 0.0, 0.0
    if system_name == "Windows":
        try:
            class MEMORYSTATUSEX(ctypes.Structure):
                _fields_ = [
                    ("dwLength", ctypes.c_ulong),
                    ("dwMemoryLoad", ctypes.c_ulong),
                    ("ullTotalPhys", ctypes.c_ulonglong),
                    ("ullAvailPhys", ctypes.c_ulonglong),
                    ("ullTotalPageFile", ctypes.c_ulonglong),
                    ("ullAvailPageFile", ctypes.c_ulonglong),
                    ("ullTotalVirtual", ctypes.c_ulonglong),
                    ("ullAvailVirtual", ctypes.c_ulonglong),
                    ("ullAvailExtendedVirtual", ctypes.c_ulonglong),
                ]

            stat = MEMORYSTATUSEX()
            stat.dwLength = ctypes.sizeof(MEMORYSTATUSEX)
            if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(stat)):  # type: ignore[attr-defined]
                return (
                    round(stat.ullTotalPhys / (1024**3), 2),
                    round(stat.ullAvailPhys / (1024**3), 2),
                )
        except Exception:
            pass
    return 0.0, 0.0


def parse_linux_physical_cores(cpuinfo_raw: str) -> int | None:
    """Count unique (physical id, core id) pairs per processor stanza in /proc/cpuinfo."""
    core_ids: set[tuple[str, str]] = set()
    for stanza in cpuinfo_raw.split("\n\n"):
        phys = re.search(r"^physical id\s*:\s*(\d+)", stanza, re.MULTILINE)
        core = re.search(r"^core id\s*:\s*(\d+)", stanza, re.MULTILINE)
        if phys and core:
            core_ids.add((phys.group(1), core.group(1)))
    return len(core_ids) if core_ids else None


def detect_cpu_counts(system_name: str) -> tuple[int, int]:
    logical = max(1, os.cpu_count() or 1)
    physical = logical
    if system_name == "Darwin":
        raw = _run_cmd(["sysctl", "-n", "hw.physicalcpu"])
        if raw and raw.isdigit() and int(raw) >= 1:
            physical = int(raw)
    elif system_name == "Linux":
        try:
            raw = Path("/proc/cpuinfo").read_text(encoding="utf-8")
            parsed = parse_linux_physical_cores(raw)
            if parsed is not None:
                physical = parsed
        except OSError:
            pass
    return logical, max(1, min(physical, logical))


def detect_gpu(system_name: str, machine: str) -> tuple[bool, str, str | None, float | None]:
    if shutil.which("nvidia-smi"):
        out = _run_cmd(
            ["nvidia-smi", "--query-gpu=name,memory.total", "--format=csv,noheader,nounits"],
            timeout=2.0,
        )
        if out:
            first = out.splitlines()[0].split(",")
            name = first[0].strip() if first else "NVIDIA GPU"
            vram_gb = None
            if len(first) > 1:
                try:
                    vram_mb = float(first[1].strip())
                    if math.isfinite(vram_mb) and vram_mb > 0:
                        vram_gb = round(vram_mb / 1024.0, 2)
                except ValueError:
                    vram_gb = None
            return True, "cuda", name, vram_gb
    if system_name == "Darwin" and machine.lower() in {"arm64", "aarch64"}:
        brand = _run_cmd(["sysctl", "-n", "machdep.cpu.brand_string"]) or "Apple Silicon"
        return True, "mps", brand, None
    return False, "none", None, None


def compute_recommendations(
    cpu_logical: int,
    cpu_physical: int,
    ram_total_gb: float,
    ram_available_gb: float,
    disk_free_gb: float,
    workload_tier: str,
    input_size_mb: float | None = None,
) -> dict[str, Any]:
    warnings: list[str] = []

    if workload_tier == "light":
        rec_threads = max(1, min(4, cpu_physical))
        mem_fraction = 0.5
        min_disk_gb = 2.0
        min_ram_gb = 2.0
    elif workload_tier == "medium":
        rec_threads = max(1, min(8, max(1, cpu_physical - 1)))
        mem_fraction = 0.7
        min_disk_gb = 10.0
        min_ram_gb = 6.0
    else:  # heavy
        rec_threads = max(1, min(16, max(1, cpu_logical - 2)))
        mem_fraction = 0.8
        min_disk_gb = 30.0
        min_ram_gb = 14.0

    # Reserve at least 1.5 GB for OS when RAM info is available.
    safe_ram = max(0.5, min(ram_available_gb * mem_fraction, max(0.5, ram_available_gb - 1.5)))
    if ram_available_gb <= 0 and ram_total_gb > 0:
        safe_ram = max(0.5, ram_total_gb * 0.5)
    max_memory_gb = round(safe_ram, 2)

    required_disk_gb = min_disk_gb
    if input_size_mb is not None and input_size_mb > 0:
        input_gb = input_size_mb / 1024.0
        required_disk_gb = max(required_disk_gb, round(input_gb * 3.0, 2))
        if ram_available_gb > 0 and input_gb * 4.0 > ram_available_gb:
            warnings.append(
                f"Input size ({input_gb:.2f} GB) may expand to ~{input_gb * 4.0:.1f} GB in memory "
                f"versus {ram_available_gb:.1f} GB available RAM; prefer backed/chunked mode or reduce threads."
            )

    disk_headroom_ok = disk_free_gb >= required_disk_gb
    if not disk_headroom_ok:
        warnings.append(
            f"Low disk headroom: {disk_free_gb:.1f} GB free, recommended >= {required_disk_gb:.1f} GB "
            f"for {workload_tier} workload."
        )

    if ram_total_gb <= 0 and ram_available_gb <= 0:
        warnings.append(
            "Unable to detect system RAM; defaulting max_memory_gb to 0.5 GB — verify available memory manually."
        )
    elif ram_available_gb > 0 and ram_available_gb < min_ram_gb:
        warnings.append(
            f"Low available RAM ({ram_available_gb:.1f} GB) for {workload_tier} workload "
            f"(recommended >= {min_ram_gb:.0f} GB); cap worker threads to avoid OOM."
        )
        rec_threads = max(1, min(rec_threads, 2))

    return {
        "recommended_threads": rec_threads,
        "max_memory_gb": max_memory_gb,
        "disk_headroom_ok": disk_headroom_ok,
        "risk_warnings": warnings,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Check local compute resources before heavy scientific jobs.")
    parser.add_argument("--work_dir", default=".", help="Directory whose filesystem free space should be checked.")
    parser.add_argument(
        "--workload_tier",
        choices=["light", "medium", "heavy"],
        default="medium",
        help="Expected workload intensity tier.",
    )
    parser.add_argument(
        "--input_size_mb",
        type=float,
        default=None,
        help="Optional size in MB of the primary input dataset/directory.",
    )
    args = parser.parse_args(argv)

    if args.input_size_mb is not None and (not math.isfinite(args.input_size_mb) or args.input_size_mb < 0):
        print(json.dumps({"error": "input_size_mb must be a finite number >= 0"}, allow_nan=False))
        return 1

    target = Path(args.work_dir).resolve()
    if not target.exists():
        print(json.dumps({"error": f"work_dir does not exist: {target}"}, allow_nan=False))
        return 1
    disk_target = target.parent if target.is_file() else target
    try:
        disk_free_gb = round(shutil.disk_usage(disk_target).free / (1024**3), 2)
    except OSError as exc:
        print(json.dumps({"error": f"unable to inspect disk usage for {disk_target}: {exc}"}, allow_nan=False))
        return 1

    system_name = platform.system()
    machine = platform.machine()
    cpu_logical, cpu_physical = detect_cpu_counts(system_name)
    ram_total_gb, ram_available_gb = detect_memory_gb(system_name)
    gpu_available, gpu_backend, gpu_name, gpu_vram_gb = detect_gpu(system_name, machine)

    recs = compute_recommendations(
        cpu_logical=cpu_logical,
        cpu_physical=cpu_physical,
        ram_total_gb=ram_total_gb,
        ram_available_gb=ram_available_gb,
        disk_free_gb=disk_free_gb,
        workload_tier=args.workload_tier,
        input_size_mb=args.input_size_mb,
    )

    result = {
        "os": system_name,
        "arch": machine,
        "cpu_logical": cpu_logical,
        "cpu_physical": cpu_physical,
        "ram_total_gb": ram_total_gb,
        "ram_available_gb": ram_available_gb,
        "disk_free_gb": disk_free_gb,
        "gpu_available": gpu_available,
        "gpu_backend": gpu_backend,
        "gpu_name": gpu_name,
        "gpu_vram_gb": gpu_vram_gb,
        "workload_tier": args.workload_tier,
        **recs,
    }
    print(json.dumps(result, ensure_ascii=False, allow_nan=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
