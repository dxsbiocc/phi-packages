#!/usr/bin/env python3
"""Unit tests for resources/skills/compute-preflight/scripts/check_resources.py."""

from __future__ import annotations

import importlib.util
import json
import subprocess
import sys
import time
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
SCRIPT_PATH = REPO_ROOT / "resources/skills/compute-preflight/scripts/check_resources.py"
SCHEMA_PATH = REPO_ROOT / "resources/skills/compute-preflight/schemas/check-resources-result.json"

spec = importlib.util.spec_from_file_location("check_resources", SCRIPT_PATH)
assert spec is not None and spec.loader is not None
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


class ComputePreflightTests(unittest.TestCase):
    def test_parse_macos_memory(self) -> None:
        vm_stat = (
            "Mach Virtual Memory Statistics: (page size of 16384 bytes)\n"
            "Pages free:                               100000.\n"
            "Pages active:                             200000.\n"
            "Pages inactive:                           150000.\n"
            "Pages speculative:                         10000.\n"
            "Pages purgeable:                           40000.\n"
        )
        total_bytes = str(16 * (1024**3))
        total_gb, avail_gb = mod.parse_macos_memory(total_bytes, vm_stat)
        self.assertEqual(total_gb, 16.0)
        # (100000 + 150000 + 10000 + 40000) * 16384 / 1024^3 = 4.58 GB
        self.assertAlmostEqual(avail_gb, 4.58, places=2)

    def test_parse_linux_meminfo(self) -> None:
        meminfo = (
            "MemTotal:       32768000 kB\n"
            "MemFree:         4194304 kB\n"
            "MemAvailable:   16777216 kB\n"
        )
        total_gb, avail_gb = mod.parse_linux_meminfo(meminfo)
        self.assertAlmostEqual(total_gb, 31.25, places=2)
        self.assertEqual(avail_gb, 16.0)

    def test_compute_recommendations_tiers_and_warnings(self) -> None:
        light = mod.compute_recommendations(8, 4, 16.0, 10.0, 50.0, "light")
        self.assertEqual(light["recommended_threads"], 4)
        self.assertTrue(light["disk_headroom_ok"])
        self.assertEqual(light["risk_warnings"], [])

        heavy_low = mod.compute_recommendations(16, 8, 16.0, 4.0, 12.0, "heavy", input_size_mb=2048.0)
        self.assertFalse(heavy_low["disk_headroom_ok"])
        self.assertLessEqual(heavy_low["recommended_threads"], 2)
        self.assertGreaterEqual(len(heavy_low["risk_warnings"]), 3)
        self.assertTrue(any("expand to" in w for w in heavy_low["risk_warnings"]))
        self.assertTrue(any("Low disk headroom" in w for w in heavy_low["risk_warnings"]))
        self.assertTrue(any("Low available RAM" in w for w in heavy_low["risk_warnings"]))

    def test_cli_execution_and_schema_compliance(self) -> None:
        schema = json.loads(SCHEMA_PATH.read_text(encoding="utf-8"))
        t0 = time.monotonic()
        proc = subprocess.run(
            [sys.executable, str(SCRIPT_PATH), "--work_dir", str(REPO_ROOT), "--workload_tier", "medium"],
            capture_output=True,
            text=True,
            check=False,
        )
        elapsed = time.monotonic() - t0
        self.assertEqual(proc.returncode, 0, msg=proc.stderr)
        self.assertLess(elapsed, 2.0, msg=f"CLI took too long: {elapsed:.2f}s")

        payload = json.loads(proc.stdout)
        for key in schema["required"]:
            self.assertIn(key, payload)
        self.assertEqual(set(payload.keys()), set(schema["properties"].keys()))
        self.assertGreaterEqual(payload["cpu_logical"], 1)
        self.assertGreaterEqual(payload["cpu_physical"], 1)
        self.assertLessEqual(payload["cpu_physical"], payload["cpu_logical"])
        self.assertEqual(payload["workload_tier"], "medium")
        self.assertIn(payload["gpu_backend"], ["cuda", "mps", "none"])
        self.assertIsInstance(payload["risk_warnings"], list)

    def test_cli_missing_work_dir_fails_cleanly(self) -> None:
        proc = subprocess.run(
            [sys.executable, str(SCRIPT_PATH), "--work_dir", str(REPO_ROOT / "nonexistent_dir_xyz_999")],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 1)
        payload = json.loads(proc.stdout)
        self.assertIn("error", payload)

    def test_cli_file_path_work_dir_and_negative_input_size(self) -> None:
        ok_proc = subprocess.run(
            [sys.executable, str(SCRIPT_PATH), "--work_dir", str(SCRIPT_PATH), "--workload_tier", "light"],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(ok_proc.returncode, 0, msg=ok_proc.stderr)
        ok_payload = json.loads(ok_proc.stdout)
        self.assertGreaterEqual(ok_payload["disk_free_gb"], 0)

        bad_proc = subprocess.run(
            [sys.executable, str(SCRIPT_PATH), "--work_dir", str(REPO_ROOT), "--input_size_mb", "-5"],
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(bad_proc.returncode, 1)
        self.assertIn("error", json.loads(bad_proc.stdout))

    def test_parse_linux_physical_cores_stanza_isolation(self) -> None:
        cpuinfo = (
            "processor\t: 0\nphysical id\t: 0\ncore id\t\t: 0\n\n"
            "processor\t: 1\nphysical id\t: 0\ncore id\t\t: 0\n\n"
            "processor\t: 2\nphysical id\t: 0\ncore id\t\t: 1\n\n"
            "processor\t: 3\nphysical id\t: 1\n\n"
            "processor\t: 4\ncore id\t\t: 9\n"
        )
        self.assertEqual(mod.parse_linux_physical_cores(cpuinfo), 2)

    def test_non_finite_input_size_and_linux_mem_clamping(self) -> None:
        for bad_val in ("nan", "inf", "-inf"):
            proc = subprocess.run(
                [sys.executable, str(SCRIPT_PATH), "--work_dir", str(REPO_ROOT), f"--input_size_mb={bad_val}"],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc.returncode, 1)
            self.assertIn("error", json.loads(proc.stdout))

        meminfo_overflow = (
            "MemTotal:        8388608 kB\n"
            "MemFree:         5242880 kB\n"
            "Buffers:         2097152 kB\n"
            "Cached:          4194304 kB\n"
        )
        total_gb, avail_gb = mod.parse_linux_meminfo(meminfo_overflow)
        self.assertEqual(total_gb, 8.0)
        self.assertLessEqual(avail_gb, total_gb)

        unknown_ram = mod.compute_recommendations(4, 4, 0.0, 0.0, 50.0, "medium")
        self.assertEqual(unknown_ram["max_memory_gb"], 0.5)
        self.assertTrue(any("Unable to detect system RAM" in w for w in unknown_ram["risk_warnings"]))


if __name__ == "__main__":
    unittest.main()
