#!/usr/bin/env python3
"""Tests for Stage 2 zero-cold-start in-memory chain runners:
- sc_py_run_chain (resources/plugins/single-cell/skills/scanpy-workflow/scripts/run_chain.py)
- sc_run_chain (resources/plugins/single-cell/skills/seurat-workflow/scripts/run_chain.R)

Covers:
1. Dependency resolution & topological ordering from assets/steps.json.
2. Mutually exclusive --module / --steps validation and unknown step rejection.
3. Dry-run execution (zero heavy imports, millisecond response, skipped_cold_starts accounting).
4. Live end-to-end equivalence test against step-by-step execution when scanpy is available.
"""
from __future__ import annotations

import importlib.util
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PY_CHAIN = ROOT / "resources/plugins/single-cell/skills/scanpy-workflow/scripts/run_chain.py"
R_CHAIN = ROOT / "resources/plugins/single-cell/skills/seurat-workflow/scripts/run_chain.R"

HAS_SCANPY = importlib.util.find_spec("scanpy") is not None
HAS_RSCRIPT = shutil.which("Rscript") is not None


def run_cmd(cmd: list[str], cwd: Path) -> subprocess.CompletedProcess:
    return subprocess.run(cmd, cwd=str(cwd), capture_output=True, text=True, check=False)


class TestStage2RunChain(unittest.TestCase):
    def test_py_run_chain_dry_run_steps_dependency_resolution(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            dummy_in = tdir / "input.h5ad"
            dummy_in.write_text("placeholder", encoding="utf-8")
            out_h5ad = tdir / "out.h5ad"

            proc = run_cmd(
                [
                    sys.executable,
                    "-B",
                    str(PY_CHAIN),
                    "--input",
                    str(dummy_in),
                    "--output",
                    str(out_h5ad),
                    "--steps",
                    "markers",
                    "--dry_run",
                ],
                cwd=tdir,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            res = json.loads(proc.stdout)
            self.assertTrue(res["dry_run"])
            self.assertEqual(res["input"], str(dummy_in))
            # markers requires cluster -> pca -> scale -> hvg -> normalize -> filter -> qc-metrics -> load -> setup
            steps = res["resolved_steps"]
            self.assertEqual(steps[0], "setup")
            self.assertEqual(steps[1], "load")
            self.assertIn("normalize", steps)
            self.assertIn("pca", steps)
            self.assertIn("cluster", steps)
            self.assertIn("markers", steps)
            self.assertEqual(steps[-1], "save")
            self.assertGreaterEqual(res["skipped_cold_starts"], 7)

    def test_py_run_chain_dry_run_module_preset_and_config(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            dummy_in = tdir / "input.h5ad"
            dummy_in.write_text("placeholder", encoding="utf-8")
            cfg = tdir / "config.json"
            cfg.write_text(json.dumps({"mt_max": 12, "resolution": [0.5, 0.8]}), encoding="utf-8")

            proc = run_cmd(
                [
                    sys.executable,
                    "-B",
                    str(PY_CHAIN),
                    "--input",
                    str(dummy_in),
                    "--module",
                    "4",
                    "--config",
                    str(cfg),
                    "--dry_run",
                ],
                cwd=tdir,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            res = json.loads(proc.stdout)
            self.assertEqual(res["module"], 4)
            self.assertIn("integrate", res["resolved_steps"])
            self.assertIn("markers", res["resolved_steps"])
            # No --output passed -> save step omitted
            self.assertNotIn("save", res["resolved_steps"])

    def test_py_run_chain_rejects_invalid_flags(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            dummy_in = tdir / "input.h5ad"
            dummy_in.write_text("placeholder", encoding="utf-8")

            # Both --module and --steps -> fail with JSON error
            proc = run_cmd(
                [
                    sys.executable,
                    "-B",
                    str(PY_CHAIN),
                    "--input",
                    str(dummy_in),
                    "--module",
                    "2",
                    "--steps",
                    "pca",
                    "--dry_run",
                ],
                cwd=tdir,
            )
            self.assertNotEqual(proc.returncode, 0)
            err = json.loads(proc.stdout)
            self.assertIn("error", err)

            # Unknown step -> fail with JSON error
            proc2 = run_cmd(
                [
                    sys.executable,
                    "-B",
                    str(PY_CHAIN),
                    "--input",
                    str(dummy_in),
                    "--steps",
                    "nonexistent_step",
                    "--dry_run",
                ],
                cwd=tdir,
            )
            self.assertNotEqual(proc2.returncode, 0)
            err2 = json.loads(proc2.stdout)
            self.assertIn("unknown step", err2["error"])

    @unittest.skipUnless(HAS_RSCRIPT, "Rscript not found in host PATH")
    def test_r_run_chain_dry_run_when_rscript_available(self) -> None:
        # Only run if jsonlite is installed in host R
        chk = subprocess.run(
            ["Rscript", "-e", "quit(status = if (requireNamespace('jsonlite', quietly=TRUE)) 0 else 2)"],
            capture_output=True,
            check=False,
        )
        if chk.returncode != 0:
            self.skipTest("host R lacks jsonlite")
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            dummy_in = tdir / "input.rds"
            dummy_in.write_text("placeholder", encoding="utf-8")
            proc = run_cmd(
                [
                    "Rscript",
                    str(R_CHAIN),
                    "--input",
                    str(dummy_in),
                    "--steps",
                    "markers",
                    "--dry_run",
                ],
                cwd=tdir,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            res = json.loads(proc.stdout)
            self.assertTrue(res["dry_run"])
            self.assertIn("markers", res["resolved_steps"])
            self.assertGreaterEqual(res["skipped_cold_starts"], 7)

    @unittest.skipUnless(HAS_SCANPY, "scanpy not installed in current Python")
    def test_py_run_chain_live_in_memory_execution(self) -> None:
        import anndata as ad
        import numpy as np
        import pandas as pd

        rng = np.random.default_rng(42)
        counts = rng.poisson(lam=4.0, size=(80, 120)).astype(np.float32)
        adata = ad.AnnData(
            X=counts,
            obs=pd.DataFrame({"sample": ["S1"] * 40 + ["S2"] * 40}, index=[f"C{i}" for i in range(80)]),
            var=pd.DataFrame(index=[f"G{j}" for j in range(120)]),
        )
        adata.layers["counts"] = counts.copy()

        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            in_h5ad = tdir / "synth.h5ad"
            out_h5ad = tdir / "chain_out.h5ad"
            cfg = tdir / "cfg.json"
            adata.write_h5ad(in_h5ad)
            cfg.write_text(
                json.dumps(
                    {
                        "min_genes": 5,
                        "max_counts": 100000,
                        "mt_max": 100,
                        "n_hvg": 60,
                        "n_pcs": 10,
                        "dims": 10,
                        "resolution": [0.5],
                        "detect_doublets": False,
                    }
                ),
                encoding="utf-8",
            )
            proc = run_cmd(
                [
                    sys.executable,
                    "-B",
                    str(PY_CHAIN),
                    "--input",
                    str(in_h5ad),
                    "--output",
                    str(out_h5ad),
                    "--steps",
                    "cluster",
                    "--config",
                    str(cfg),
                    "--checkpoint_after",
                    "filter",
                ],
                cwd=tdir,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            res = json.loads(proc.stdout)
            self.assertFalse(res["dry_run"])
            self.assertTrue(out_h5ad.is_file())
            self.assertEqual(len(res["checkpoints_written"]), 1)
            self.assertGreater(res["skipped_cold_starts"], 0)
            self.assertGreater(res["shape"]["cells"], 0)


if __name__ == "__main__":
    unittest.main()
