#!/usr/bin/env python3
"""End-to-end and regression tests for single-cell (pure Python/Scanpy + Click) and literature-library plugins:
- literature-library offline chain: collection -> BibTeX ingest + deduplication -> status -> query -> export -> wiki_pending
- single-cell (scanpy-workflow): pure-Python Click CLI syntax & structure, contract-1.0.0 .phi-artifact.json sidecar
  generation, and full live Scanpy chain when scanpy/anndata/click are installed:
  sc_inspect -> sc_qc -> sc_dimred -> sc_integrate -> sc_cluster -> sc_dge -> sc_celltype -> sc_trajectory
  -> sc_pseudobulk -> sc_composition -> sc_geneset -> sc_communication -> sc_regulon
"""

from __future__ import annotations

import ast
import importlib.util
import json
import os
import struct
import subprocess
import sys
import tempfile
import unittest
import zlib
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
LIT_SCRIPTS = REPO_ROOT / "resources" / "plugins" / "literature-library" / "skills" / "manage-library" / "scripts"
LIT_WIKI_SCRIPTS = REPO_ROOT / "resources" / "plugins" / "literature-library" / "skills" / "compile-wiki" / "scripts"
SC_PLUGIN = REPO_ROOT / "resources" / "plugins" / "single-cell"
SC_ROOT = SC_PLUGIN / "skills"
SC_LIB = SC_PLUGIN / "lib"

SKILL_SCRIPTS = {
    "scrnaseq-preprocess": ["sc_inspect.py", "sc_qc.py", "sc_dimred.py", "sc_integrate.py", "sc_cluster.py"],
    "scrnaseq-annotation-dge": ["sc_dge.py", "sc_celltype.py", "sc_geneset.py", "sc_fetch_genesets.py"],
    "scrnaseq-downstream": ["sc_trajectory.py", "sc_pseudobulk.py", "sc_composition.py", "sc_communication.py", "sc_regulon.py"],
}


def _script_path(name: str) -> Path:
    for skill, files in SKILL_SCRIPTS.items():
        if name in files:
            return SC_ROOT / skill / "scripts" / name
    raise KeyError(f"Unknown single-cell script: {name}")


def _run_json(cmd: list[str], cwd: str | None = None) -> dict:
    env = {**os.environ, "MPLBACKEND": "Agg", "PYTHONDONTWRITEBYTECODE": "1"}
    proc = subprocess.run(cmd, capture_output=True, text=True, cwd=cwd, env=env, timeout=180)
    if proc.returncode != 0:
        raise AssertionError(
            f"Command failed (rc={proc.returncode}): {' '.join(cmd)}\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )
    text = proc.stdout.strip()
    if text.startswith("{"):
        return json.loads(text)
    lines = [ln for ln in text.splitlines() if ln.strip()]
    return json.loads(lines[-1])


def _write_tiny_png(path: Path, width: int = 32, height: int = 24) -> None:
    def chunk(tag: bytes, data: bytes) -> bytes:
        return struct.pack(">I", len(data)) + tag + data + struct.pack(">I", zlib.crc32(tag + data) & 0xFFFFFFFF)

    ihdr = struct.pack(">IIBBBBB", width, height, 8, 2, 0, 0, 0)
    raw = b"".join(b"\x00" + b"\x20\x60\xa0" * width for _ in range(height))
    png = b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", ihdr) + chunk(b"IDAT", zlib.compress(raw)) + chunk(b"IEND", b"")
    path.write_bytes(png)


class TestLiteratureLibraryPlugin(unittest.TestCase):
    def test_offline_collection_ingest_query_export_and_wiki_batch(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            proj = Path(tmp) / "lit_proj"
            proj.mkdir()

            col_res = _run_json(
                [sys.executable, str(LIT_SCRIPTS / "collection.py"), "--project_root", str(proj), "--action", "create", "--name", "Single-Cell Atlas"]
            )
            cid = col_res.get("collection_id") or col_res.get("collection", {}).get("id")
            self.assertTrue(cid)
            self.assertTrue((proj / "library.sqlite").is_file())

            bib_path = Path(tmp) / "refs.bib"
            bib_path.write_text(
                """@article{hao2024seurat,
  title = {Dictionary learning for integrative, multimodal and scalable single-cell analysis},
  author = {Hao, Yuhan and Stuart, Tim and Kowalski, Madeline H and Satija, Rahul},
  journal = {Nature Biotechnology},
  year = {2024},
  doi = {10.1038/s41587-023-01767-y},
  abstract = {Multimodal single-cell RNA and chromatin integration with Seurat bridge mapping.}
}

@article{virshup2023scverse,
  title = {The scverse project provides a computational ecosystem for single-cell omics data analysis},
  author = {Virshup, Isaac and Bredikhin, Danila and Heumos, Lukas and Theis, Fabian J},
  journal = {Nature Biotechnology},
  year = {2023},
  doi = {10.1038/s41587-023-01733-8},
  abstract = {Scanpy, AnnData, and SpatialData core data structures for single-cell transcriptomics.}
}

@article{hao2024dup,
  title = {Dictionary learning for integrative, multimodal and scalable single-cell analysis},
  author = {Hao, Yuhan and Satija, Rahul},
  year = {2024},
  doi = {10.1038/s41587-023-01767-y}
}
""",
                encoding="utf-8",
            )
            ing_res = _run_json(
                [
                    sys.executable,
                    str(LIT_SCRIPTS / "ingest.py"),
                    "--project_root",
                    str(proj),
                    "--collection_id",
                    cid,
                    "--input_path",
                    str(bib_path),
                    "--no_enrich",
                ]
            )
            self.assertTrue(ing_res.get("ok", True))

            st_res = _run_json([sys.executable, str(LIT_SCRIPTS / "status.py"), "--project_root", str(proj)])
            cols = st_res.get("collections", [])
            self.assertEqual(len(cols), 1)

            q_res = _run_json(
                [sys.executable, str(LIT_SCRIPTS / "query.py"), "--project_root", str(proj), "--query", "scverse"]
            )
            self.assertEqual(len(q_res["papers"]), 1)
            self.assertIn("10.1038/s41587-023-01733-8", (q_res["papers"][0].get("doi") or "").lower())

            csl_out = Path(tmp) / "exported.csl.json"
            exp_res = _run_json(
                [
                    sys.executable,
                    str(LIT_SCRIPTS / "export.py"),
                    "--project_root",
                    str(proj),
                    "--format",
                    "csl-json",
                    "--out_path",
                    str(csl_out),
                ]
            )
            self.assertEqual(exp_res["n"], 2)
            csl_items = json.loads(csl_out.read_text(encoding="utf-8"))
            self.assertEqual(len(csl_items), 2)

            wp_res = _run_json([sys.executable, str(LIT_WIKI_SCRIPTS / "wiki_pending.py"), "--project_root", str(proj)])
            self.assertEqual(wp_res["n_pending"], 2)


def _has_scanpy_stack() -> tuple[bool, str]:
    missing = [m for m in ("click", "scanpy", "anndata", "scipy", "pandas", "matplotlib", "seaborn") if importlib.util.find_spec(m) is None]
    if missing:
        return False, f"Missing Python packages for live Scanpy test: {', '.join(missing)}"
    return True, ""


class TestSingleCellPlugin(unittest.TestCase):
    def test_01_pure_python_structure_and_click_syntax(self) -> None:
        self.assertFalse((SC_ROOT / "seurat-workflow").exists(), "seurat-workflow must be removed")
        self.assertFalse(
            (SC_PLUGIN / "environments" / "single-cell-seurat").exists(),
            "single-cell-seurat environment must be removed",
        )
        self.assertTrue((SC_PLUGIN / "environments" / "pyproject.toml").is_file())
        self.assertTrue((SC_ROOT / "scrnaseq-workflow" / "SKILL.md").is_file())
        common_path = SC_LIB / "_common.py"
        self.assertTrue(common_path.is_file(), "Missing lib/_common.py")
        ast.parse(common_path.read_text(encoding="utf-8"), filename=str(common_path))

        for skill, scripts in SKILL_SCRIPTS.items():
            skill_dir = SC_ROOT / skill
            self.assertTrue((skill_dir / "SKILL.md").is_file(), f"Missing {skill}/SKILL.md")
            self.assertTrue((skill_dir / "tools.yaml").is_file(), f"Missing {skill}/tools.yaml")
            for name in scripts:
                path = skill_dir / "scripts" / name
                self.assertTrue(path.is_file(), f"Missing script: {skill}/{name}")
                src = path.read_text(encoding="utf-8")
                ast.parse(src, filename=str(path))
                self.assertIn("import click", src, f"{name} must import click")
                self.assertIn("@click.command", src, f"{name} must declare a @click.command")

    def test_02_artifact_sidecar_contract(self) -> None:
        if importlib.util.find_spec("click") is None or importlib.util.find_spec("numpy") is None:
            self.skipTest("click/numpy not installed in current Python")
        spec = importlib.util.spec_from_file_location("sc_common_mod", str(SC_LIB / "_common.py"))
        assert spec and spec.loader
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)

        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            fig = tdir / "umap_clusters.png"
            _write_tiny_png(fig, width=48, height=32)
            tbl = tdir / "markers.tsv"
            tbl.write_text("gene\tlogfc\nCD3D\t2.1\nMS4A1\t1.9\n", encoding="utf-8")

            sidecar_fig = mod.write_artifact_sidecar(fig, tool="sc_cluster")
            sidecar_tbl = mod.write_artifact_sidecar(
                tbl, tool="sc_dge", scientific_context={"valueSemantics": "log_normalized"}
            )
            self.assertTrue(sidecar_fig and Path(sidecar_fig).is_file())
            self.assertTrue(sidecar_tbl and Path(sidecar_tbl).is_file())

            fig_meta = json.loads(Path(sidecar_fig).read_text(encoding="utf-8"))
            self.assertEqual(fig_meta["contractVersion"], "1.0.0")
            self.assertEqual(fig_meta["figure"]["widthPx"], 48)
            self.assertEqual(fig_meta["figure"]["heightPx"], 32)

            tbl_meta = json.loads(Path(sidecar_tbl).read_text(encoding="utf-8"))
            self.assertEqual(tbl_meta["table"], {"rows": 2, "columns": 2})
            self.assertIn("x-scientificContext", tbl_meta)

    def test_03_live_scanpy_end_to_end_chain(self) -> None:
        ok, reason = _has_scanpy_stack()
        if not ok:
            self.skipTest(reason)

        import anndata as ad
        import numpy as np
        import pandas as pd

        rng = np.random.default_rng(42)
        n_cells = 160
        # Include canonical markers, MT/Ribo genes, and L-R / TF target genes
        named_genes = [
            "CD3D", "CD3E", "IL7R", "CD8A", "MS4A1", "CD79A", "LYZ", "CD14", "S100A8",
            "GNLY", "NKG7", "MT-CO1", "MT-ND1", "RPL10", "RPS12", "HBA1",
            "TNF", "TNFRSF1A", "CCL5", "CCR5", "IFNG", "IFNGR1", "IFNGR2",
            "STAT1", "IRF1", "CXCL10", "GBP1", "ISG15", "MX1", "OAS1",
        ]
        extra_genes = [f"GENE{i:03d}" for i in range(120)]
        genes = named_genes + extra_genes
        n_genes = len(genes)

        counts = rng.poisson(lam=1.5, size=(n_cells, n_genes)).astype(np.float32)
        # Create 3 distinct synthetic populations
        counts[:55, [0, 1, 2, 18, 20]] += rng.poisson(12, size=(55, 5))          # T cells
        counts[55:110, [4, 5, 19, 21, 22]] += rng.poisson(12, size=(55, 5))      # B cells
        counts[110:, [6, 7, 8, 16, 17, 24, 25, 26, 27, 28, 29]] += rng.poisson(12, size=(50, 11))  # Monocytes
        # Add mild batch shift on half the cells
        batch = np.array(["B1" if i % 2 == 0 else "B2" for i in range(n_cells)])
        sample = np.array([f"S{(i % 4) + 1}" for i in range(n_cells)])
        condition = np.array(["ctrl" if (i % 4) < 2 else "stim" for i in range(n_cells)])
        counts[batch == "B2", 30:50] += rng.poisson(4, size=(int((batch == "B2").sum()), 20))

        adata = ad.AnnData(
            X=counts,
            obs=pd.DataFrame(
                {"batch": batch, "sample": sample, "condition": condition},
                index=[f"cell_{i:04d}" for i in range(n_cells)],
            ),
            var=pd.DataFrame(index=genes),
        )

        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            raw_h5ad = tdir / "raw.h5ad"
            adata.write_h5ad(raw_h5ad)

            # 1. sc_inspect
            insp = _run_json([sys.executable, "-B", str(_script_path("sc_inspect.py")), "--input", str(raw_h5ad)])
            self.assertEqual(insp["n_cells"], n_cells)
            self.assertEqual(insp["mt_genes_detected"]["inferred_species"], "human")

            # 2. sc_qc
            qc_h5ad = tdir / "qc.h5ad"
            qc_dir = tdir / "qc"
            qc_res = _run_json([
                sys.executable, "-B", str(_script_path("sc_qc.py")),
                "--input", str(raw_h5ad), "--output", str(qc_h5ad), "--output_dir", str(qc_dir),
                "--min_genes", "10", "--mt_max", "50", "--min_cells", "1",
            ])
            self.assertGreater(qc_res["cells_after"], 100)
            self.assertTrue(qc_h5ad.is_file())

            # 3. sc_dimred
            dim_h5ad = tdir / "dimred.h5ad"
            dim_res = _run_json([
                sys.executable, "-B", str(_script_path("sc_dimred.py")),
                "--input", str(qc_h5ad), "--output", str(dim_h5ad), "--output_dir", str(tdir / "dimred"),
                "--n_top_genes", "80", "--n_pcs", "15", "--hvg_flavor", "seurat",
            ])
            self.assertIn("X_umap", dim_res["embeddings"])

            # 4. sc_integrate (combat works without harmonypy if needed; prefer harmony if installed)
            int_method = "harmony" if importlib.util.find_spec("harmonypy") is not None else "combat"
            int_h5ad = tdir / "integrated.h5ad"
            int_res = _run_json([
                sys.executable, "-B", str(_script_path("sc_integrate.py")),
                "--input", str(dim_h5ad), "--output", str(int_h5ad), "--output_dir", str(tdir / "integrate"),
                "--batch_key", "batch", "--method", int_method, "--n_pcs", "15",
            ])
            self.assertEqual(int_res["n_batches"], 2)

            # 5. sc_cluster
            cl_h5ad = tdir / "clustered.h5ad"
            cl_res = _run_json([
                sys.executable, "-B", str(_script_path("sc_cluster.py")),
                "--input", str(int_h5ad), "--output", str(cl_h5ad), "--output_dir", str(tdir / "cluster"),
                "--resolutions", "0.5", "--resolutions", "1.0",
            ])
            self.assertGreaterEqual(cl_res["n_clusters_primary"], 2)

            # 6. sc_dge
            dge_dir = tdir / "dge"
            dge_res = _run_json([
                sys.executable, "-B", str(_script_path("sc_dge.py")),
                "--input", str(cl_h5ad), "--output_dir", str(dge_dir), "--group_by", "leiden",
            ])
            self.assertGreater(dge_res["n_total_tests"], 0)

            # 7. sc_celltype
            ann_h5ad = tdir / "annotated.h5ad"
            ann_res = _run_json([
                sys.executable, "-B", str(_script_path("sc_celltype.py")),
                "--input", str(cl_h5ad), "--output", str(ann_h5ad), "--output_dir", str(tdir / "celltype"),
                "--method", "panel", "--min_score", "0.0",
            ])
            self.assertGreaterEqual(len(ann_res["cell_type_counts"]), 1)

            # 8. sc_trajectory
            traj_res = _run_json([
                sys.executable, "-B", str(_script_path("sc_trajectory.py")),
                "--input", str(ann_h5ad), "--output_dir", str(tdir / "trajectory"), "--group_by", "leiden", "--n_dcs", "5",
            ])
            self.assertIsNotNone(traj_res["pseudotime"]["max"])

            # 9. sc_pseudobulk
            pb_res = _run_json([
                sys.executable, "-B", str(_script_path("sc_pseudobulk.py")),
                "--input", str(ann_h5ad), "--output_dir", str(tdir / "pseudobulk"),
                "--sample_col", "sample", "--condition_col", "condition", "--min_cells", "5",
            ])
            self.assertEqual(pb_res["n_profiles"], 4)

            # 10. sc_composition
            comp_res = _run_json([
                sys.executable, "-B", str(_script_path("sc_composition.py")),
                "--input", str(ann_h5ad), "--output_dir", str(tdir / "composition"),
                "--group_by", "leiden", "--sample_col", "sample", "--condition_col", "condition", "--min_cells_per_sample", "5",
            ])
            self.assertEqual(comp_res["n_samples"], 4)

            # 11. sc_geneset
            gmt = tdir / "sets.gmt"
            gmt.write_text("IFN_RESPONSE\tdesc\tSTAT1\tIRF1\tCXCL10\tGBP1\tISG15\nT_CELL\tdesc\tCD3D\tCD3E\tIL7R\n", encoding="utf-8")
            gs_res = _run_json([
                sys.executable, "-B", str(_script_path("sc_geneset.py")),
                "--input", str(ann_h5ad), "--genesets", str(gmt), "--output_dir", str(tdir / "geneset"),
                "--group_by", "leiden", "--markers_table", str(dge_dir / "dge_significant.tsv"),
            ])
            self.assertEqual(gs_res["n_genesets_scored"], 2)

            # 12. sc_communication
            ccc_res = _run_json([
                sys.executable, "-B", str(_script_path("sc_communication.py")),
                "--input", str(ann_h5ad), "--output_dir", str(tdir / "ccc"),
                "--group_by", "leiden", "--n_perms", "20", "--min_pct", "0.05",
            ])
            self.assertGreater(ccc_res["n_pairs_matched"], 0)

            # 13. sc_regulon
            net = tdir / "net.tsv"
            net.write_text(
                "source\ttarget\tweight\n"
                "STAT1\tIRF1\t1\nSTAT1\tCXCL10\t1\nSTAT1\tGBP1\t1\nSTAT1\tISG15\t1\nSTAT1\tMX1\t1\nSTAT1\tOAS1\t1\n",
                encoding="utf-8",
            )
            reg_res = _run_json([
                sys.executable, "-B", str(_script_path("sc_regulon.py")),
                "--input", str(ann_h5ad), "--network", str(net), "--output_dir", str(tdir / "regulon"),
                "--group_by", "leiden", "--method", "ulm", "--min_targets", "5",
            ])
            self.assertEqual(reg_res["n_tfs_scored"], 1)


if __name__ == "__main__":
    unittest.main()
