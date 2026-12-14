#!/usr/bin/env python3
"""Regression tests for spatial-transcriptomics (1.0.0, 4-skill Click + Scanpy/Squidpy architecture)."""

from __future__ import annotations

import ast
import importlib.util
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
ST_PLUGIN = REPO_ROOT / "resources" / "plugins" / "spatial-transcriptomics"
ST_SKILLS = ST_PLUGIN / "skills"
ST_LIB = ST_PLUGIN / "lib"

SKILL_SCRIPTS = {
    "spatial-preprocess": ["st_inspect.py", "st_qc.py", "st_preprocess.py"],
    "spatial-domains-annotation": ["st_markers.py", "st_annotate.py", "st_deconvolve.py"],
    "spatial-downstream": ["st_spatial.py", "st_niche.py", "st_trajectory.py", "st_communication.py"],
}


def _script_path(name: str) -> Path:
    for skill, files in SKILL_SCRIPTS.items():
        if name in files:
            return ST_SKILLS / skill / "scripts" / name
    raise KeyError(name)


def _run_json(cmd: list[str]) -> dict:
    env = {**os.environ, "MPLBACKEND": "Agg", "PYTHONDONTWRITEBYTECODE": "1"}
    proc = subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=180)
    if proc.returncode != 0:
        raise AssertionError(f"Command failed (rc={proc.returncode}): {' '.join(cmd)}\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}")
    text = proc.stdout.strip()
    return json.loads(text) if text.startswith("{") else json.loads(text.splitlines()[-1])


class TestSpatialPlugin(unittest.TestCase):
    def test_01_four_skill_structure_and_click_syntax(self) -> None:
        self.assertTrue((ST_PLUGIN / "environments" / "pyproject.toml").is_file())
        self.assertTrue((ST_LIB / "_common.py").is_file())
        self.assertTrue((ST_LIB / "readers" / "__init__.py").is_file())
        self.assertTrue((ST_SKILLS / "spatial-workflow" / "SKILL.md").is_file())
        ast.parse((ST_LIB / "_common.py").read_text(encoding="utf-8"), filename="_common.py")

        for skill, scripts in SKILL_SCRIPTS.items():
            sdir = ST_SKILLS / skill
            self.assertTrue((sdir / "SKILL.md").is_file(), f"Missing {skill}/SKILL.md")
            self.assertTrue((sdir / "tools.yaml").is_file(), f"Missing {skill}/tools.yaml")
            for fname in scripts:
                sp = sdir / "scripts" / fname
                self.assertTrue(sp.is_file(), f"Missing {skill}/{fname}")
                src = sp.read_text(encoding="utf-8")
                ast.parse(src, filename=str(sp))
                self.assertIn("import click", src)
                self.assertIn("@click.command", src)

    def test_02_live_spatial_chain_if_squidpy_installed(self) -> None:
        missing = [m for m in ("click", "scanpy", "squidpy", "anndata", "scipy", "pandas", "matplotlib", "seaborn") if importlib.util.find_spec(m) is None]
        if missing:
            self.skipTest(f"Missing packages for live spatial test: {', '.join(missing)}")

        import anndata as ad
        import numpy as np
        import pandas as pd

        rng = np.random.default_rng(7)
        gx, gy = np.meshgrid(np.arange(12), np.arange(12))
        coords = np.column_stack([gx.ravel(), gy.ravel()]).astype(np.float32)
        n_obs = len(coords)
        genes = ["TGFB1", "TGFBR1", "TGFBR2", "VEGFA", "KDR", "MT-CO1"] + [f"G{i:03d}" for i in range(60)]
        counts = rng.poisson(2.0, size=(n_obs, len(genes))).astype(np.float32)
        counts[coords[:, 0] < 6, 0:3] += rng.poisson(10, size=(int((coords[:, 0] < 6).sum()), 3))
        counts[coords[:, 0] >= 6, 3:5] += rng.poisson(10, size=(int((coords[:, 0] >= 6).sum()), 2))

        adata = ad.AnnData(
            X=counts,
            obs=pd.DataFrame(index=[f"spot_{i:04d}" for i in range(n_obs)]),
            var=pd.DataFrame(index=genes),
            obsm={"spatial": coords},
        )
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            raw = tdir / "raw.h5ad"
            adata.write_h5ad(raw)
            qc = tdir / "qc.h5ad"
            prep = tdir / "prep.h5ad"
            niche = tdir / "niche.h5ad"

            insp = _run_json([sys.executable, "-B", str(_script_path("st_inspect.py")), "--input", str(raw)])
            self.assertTrue(insp["has_spatial_coords"])
            _run_json([sys.executable, "-B", str(_script_path("st_qc.py")), "--input", str(raw), "--output", str(qc), "--min_counts", "5", "--min_genes", "5"])
            _run_json([sys.executable, "-B", str(_script_path("st_preprocess.py")), "--input", str(qc), "--output", str(prep), "--n_top_genes", "40", "--n_pcs", "10"])
            _run_json([sys.executable, "-B", str(_script_path("st_markers.py")), "--input", str(prep), "--output_dir", str(tdir / "markers")])
            _run_json([sys.executable, "-B", str(_script_path("st_spatial.py")), "--input", str(prep), "--output_dir", str(tdir / "spatial"), "--n_perms", "20"])
            _run_json([sys.executable, "-B", str(_script_path("st_niche.py")), "--input", str(prep), "--output", str(niche), "--output_dir", str(tdir / "niche"), "--n_niches", "3"])
            _run_json([sys.executable, "-B", str(_script_path("st_trajectory.py")), "--input", str(niche), "--output_dir", str(tdir / "traj"), "--n_dcs", "5"])
            _run_json([sys.executable, "-B", str(_script_path("st_communication.py")), "--input", str(niche), "--output_dir", str(tdir / "ccc"), "--stratify_by", "niche", "--n_perms", "20"])


if __name__ == "__main__":
    unittest.main()
