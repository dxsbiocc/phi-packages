#!/usr/bin/env python3
"""End-to-end runtime tests for spatial-transcriptomics 0.2.0 upgrades:
- st_py_spatial (SVG, nhood enrichment, co-occurrence, interaction_matrix,
  centrality_scores, Ripley's L, cross-sample spatial_diff)
- st_py_niche (composition + expression modes, cross-condition niche dynamics)
- st_py_communication (global + stratify_by niche-specific ligrec)
- st_py_trajectory (PAGA + spatial DPT + score_genes gene programs)
- st_py_notebook (rendering + self_check execution for niche & trajectory)
"""

import json
import os
import subprocess
import sys
import tempfile
import unittest

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SCRIPTS_DIR = os.path.join(
    REPO_ROOT,
    "resources",
    "plugins",
    "spatial-transcriptomics",
    "skills",
    "spatial-workflow",
    "scripts",
)


def run_tool(script_name, args):
    cmd = [sys.executable, os.path.join(SCRIPTS_DIR, script_name)] + args
    env = {**os.environ, "MPLBACKEND": "Agg"}
    proc = subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=300)
    if proc.returncode != 0:
        raise AssertionError(
            f"{script_name} failed (rc={proc.returncode})\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )
    return json.loads(proc.stdout)


def make_synthetic_spatial_h5ad(path):
    """Create a 120-spot, 60-gene clustered spatial AnnData with 3 domains and 2 conditions."""
    rng = np.random.default_rng(42)
    nx, ny = 12, 10
    n_obs = nx * ny
    gx, gy = np.meshgrid(np.arange(nx, dtype=float), np.arange(ny, dtype=float))
    coords = np.column_stack([gx.ravel() * 10.0, gy.ravel() * 10.0])

    # Three spatial regions along the x-axis.
    region = np.where(gx.ravel() < 4, "0", np.where(gx.ravel() < 8, "1", "2"))
    # Two conditions along the y-axis with slight region shift.
    condition = np.where(gy.ravel() < 5, "control", "treated")

    lr_genes = [
        "TGFB1", "TGFBR1", "CCL2", "CCR2", "VEGFA", "KDR",
        "SPP1", "CD44", "FN1", "ITGB1", "IL6", "IL6R",
    ]
    extra_genes = [f"GENE{i:02d}" for i in range(48)]
    genes = lr_genes + extra_genes
    n_vars = len(genes)

    counts = rng.poisson(lam=2.0, size=(n_obs, n_vars)).astype(np.float32)
    # Inject domain-specific expression + a smooth continuous spatial gradient along x
    # so the expression manifold connects domains 0 -> 1 -> 2 for PAGA/DPT.
    r0 = region == "0"
    r1 = region == "1"
    r2 = region == "2"
    x_norm = gx.ravel() / float(nx - 1)
    counts[r0, 0] += rng.poisson(25, size=r0.sum())   # TGFB1 high in domain 0
    counts[r1, 1] += rng.poisson(25, size=r1.sum())   # TGFBR1 high in domain 1
    counts[r1, 2] += rng.poisson(22, size=r1.sum())   # CCL2 high in domain 1
    counts[r2, 3] += rng.poisson(22, size=r2.sum())   # CCR2 high in domain 2
    counts[r0, 4] += rng.poisson(18, size=r0.sum())   # VEGFA
    counts[r2, 5] += rng.poisson(18, size=r2.sum())   # KDR
    for j in range(12, 24):
        counts[:, j] += rng.poisson(np.clip(12.0 * (1.0 - x_norm), 0.1, 20.0))
    for j in range(24, 36):
        counts[:, j] += rng.poisson(np.clip(12.0 * x_norm, 0.1, 20.0))

    adata = ad.AnnData(
        X=counts.copy(),
        obs=pd.DataFrame(
            {
                "leiden": pd.Categorical(region),
                "condition": pd.Categorical(condition),
                "sample": pd.Categorical(condition),
            },
            index=[f"spot_{i}" for i in range(n_obs)],
        ),
        var=pd.DataFrame(index=genes),
    )
    adata.obsm["spatial"] = coords
    adata.layers["counts"] = counts.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    adata.layers["lognorm"] = adata.X.copy()
    adata.var["highly_variable"] = True
    sc.pp.pca(adata, n_comps=10, random_state=42)
    sc.pp.neighbors(adata, n_neighbors=10, random_state=42)
    adata.write_h5ad(path)
    return path


class TestSpatialPlugin020(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmpdir = tempfile.TemporaryDirectory()
        cls.work = cls.tmpdir.name
        cls.h5ad = make_synthetic_spatial_h5ad(os.path.join(cls.work, "input.h5ad"))
        cls.gene_sets_path = os.path.join(cls.work, "gene_sets.json")
        with open(cls.gene_sets_path, "w", encoding="utf-8") as handle:
            json.dump(
                {
                    "domain0_prog": ["TGFB1", "VEGFA", "GENE00", "GENE01", "GENE02"],
                    "domain2_prog": ["CCR2", "KDR", "GENE16", "GENE17", "GENE18"],
                },
                handle,
            )

    @classmethod
    def tearDownClass(cls):
        cls.tmpdir.cleanup()

    def test_01_spatial_statistics_topology_and_ripley(self):
        out_h5 = os.path.join(self.work, "spatial_out.h5ad")
        figs = os.path.join(self.work, "figs_spatial")
        res = run_tool(
            "spatial_statistics.py",
            [
                "--input", self.h5ad,
                "--output", out_h5,
                "--figures_dir", figs,
                "--group_by", "leiden",
                "--n_perms", "50",
                "--cooc_interval", "10",
                "--ripley_mode", "L",
                "--ripley_simulations", "20",
                "--group_column", "condition",
            ],
        )
        self.assertIn("nhood_enrichment", res)
        self.assertIn("interaction_matrix", res)
        self.assertNotIn("skipped", res["interaction_matrix"])
        self.assertGreater(len(res["interaction_matrix"]["top_contact_pairs"]), 0)
        self.assertIn("centrality", res)
        self.assertNotIn("skipped", res["centrality"])
        self.assertIn("0", res["centrality"]["scores"])
        self.assertIn("ripley", res)
        self.assertNotIn("skipped", res["ripley"])
        self.assertEqual(res["ripley"]["mode"], "L")
        self.assertIn("0", res["ripley"]["per_cluster"])
        self.assertTrue(os.path.exists(out_h5))
        self.assertGreaterEqual(len(res["figures"]), 5)
        self.assertGreaterEqual(len(res["artifacts"]), 5)
        for art in res["artifacts"]:
            self.assertTrue(os.path.exists(art + ".phi-artifact.json"))

    def test_02_niche_and_stratified_communication(self):
        niche_h5 = os.path.join(self.work, "niche_out.h5ad")
        figs_niche = os.path.join(self.work, "figs_niche")
        res_comp = run_tool(
            "niche.py",
            [
                "--input", self.h5ad,
                "--output", niche_h5,
                "--figures_dir", figs_niche,
                "--group_by", "leiden",
                "--niche_mode", "composition",
                "--niche_resolution", "0.5",
                "--group_column", "condition",
            ],
        )
        self.assertGreaterEqual(res_comp["niche"]["n_niches"], 2)
        self.assertIsNotNone(res_comp["niche"]["condition_dynamics"])
        self.assertEqual(res_comp["niche"]["condition_dynamics"]["group_column"], "condition")
        self.assertTrue(os.path.exists(niche_h5))

        # Expression mode smoke check.
        res_expr = run_tool(
            "niche.py",
            [
                "--input", self.h5ad,
                "--group_by", "leiden",
                "--niche_mode", "expression",
                "--niche_resolution", "0.5",
            ],
        )
        self.assertEqual(res_expr["niche"]["mode"], "expression")
        self.assertGreaterEqual(res_expr["niche"]["n_niches"], 2)

        # Niche-stratified cell-cell communication on niche_out.h5ad.
        ccc_h5 = os.path.join(self.work, "ccc_out.h5ad")
        figs_ccc = os.path.join(self.work, "figs_ccc")
        res_ccc = run_tool(
            "communication.py",
            [
                "--input", niche_h5,
                "--output", ccc_h5,
                "--figures_dir", figs_ccc,
                "--group_by", "leiden",
                "--stratify_by", "niche",
                "--n_perms", "50",
                "--ccc_threshold", "0.2",
            ],
        )
        self.assertEqual(res_ccc["communication"]["method"], "ligrec")
        self.assertEqual(res_ccc["communication"]["stratify_by"], "niche")
        self.assertIn("by_stratum", res_ccc["communication"])
        self.assertTrue(os.path.exists(ccc_h5))

    def test_03_trajectory_and_gene_scores(self):
        traj_h5 = os.path.join(self.work, "traj_out.h5ad")
        figs_traj = os.path.join(self.work, "figs_traj")
        res = run_tool(
            "trajectory.py",
            [
                "--input", self.h5ad,
                "--output", traj_h5,
                "--figures_dir", figs_traj,
                "--group_by", "leiden",
                "--root_cluster", "0",
                "--gene_sets_path", self.gene_sets_path,
                "--paga_threshold", "0.01",
            ],
        )
        self.assertEqual(res["trajectory"]["root_cluster"], "0")
        self.assertEqual(res["trajectory"]["root_selection"], "explicit")
        self.assertIn("0", res["trajectory"]["median_pseudotime_by_group"])
        self.assertEqual(res["gene_scores"]["programs_scored"], 2)
        self.assertTrue(os.path.exists(traj_h5))
        saved = ad.read_h5ad(traj_h5)
        self.assertIn("dpt_pseudotime", saved.obs.columns)
        self.assertIn("score_domain0_prog", saved.obs.columns)

    def test_04_notebook_render_and_self_check(self):
        nb_dir = os.path.join(self.work, "nb_run")
        os.makedirs(nb_dir, exist_ok=True)
        nb_path = os.path.join(nb_dir, "spatial_020.ipynb")
        res = run_tool(
            "build_notebook.py",
            [
                "--steps", "setup,load,spatial-neighbors,nhood,niche,trajectory,save",
                "--data", self.h5ad,
                "--output", nb_path,
                "--min_genes", "10",
                "--n_hvg", "40",
                "--n_pcs", "10",
                "--dims", "10",
                "--group_by", "leiden",
                "--n_perms", "30",
                "--cooc_interval", "10",
                "--ripley_simulations", "15",
                "--root_cluster", "0",
                "--self-check",
            ],
        )
        self.assertEqual(res["self_check"], "passed")
        self.assertTrue(os.path.exists(nb_path))
        self.assertIn("niche", res["steps"])
        self.assertIn("trajectory", res["steps"])

    def test_05_imaging_readers_and_replicate_niche_da(self):
        # 1) 10x Xenium directory reader
        xdir = os.path.join(self.work, "xenium_sample")
        mtx_dir = os.path.join(xdir, "cell_feature_matrix")
        os.makedirs(mtx_dir, exist_ok=True)
        # 4 cells x 4 features (1 NegControl + 3 real genes)
        with open(os.path.join(mtx_dir, "barcodes.tsv"), "w", encoding="utf-8") as fh:
            fh.write("c1\nc2\nc3\nc4\n")
        with open(os.path.join(mtx_dir, "features.tsv"), "w", encoding="utf-8") as fh:
            fh.write("G1\tEPCAM\tGene Expression\nG2\tCD3D\tGene Expression\nG3\tMS4A1\tGene Expression\nNC1\tNegControlProbe_1\tNegative Control Probe\n")
        # MatrixMarket (features x cells): 4x4 diagonal of 5 reads each
        with open(os.path.join(mtx_dir, "matrix.mtx"), "w", encoding="utf-8") as fh:
            fh.write("%%MatrixMarket matrix coordinate integer general\n4 4 4\n1 1 5\n2 2 6\n3 3 7\n4 4 2\n")
        pd.DataFrame({
            "cell_id": ["c1", "c2", "c3", "c4"],
            "x_centroid": [10.0, 20.0, 30.0, 40.0],
            "y_centroid": [15.0, 25.0, 35.0, 45.0],
            "cell_area": [80.0, 90.0, 70.0, 85.0],
        }).to_csv(os.path.join(xdir, "cells.csv"), index=False)

        x_out = os.path.join(self.work, "xenium.h5ad")
        x_res = run_tool("project_inspect.py", ["--input", xdir, "--output", x_out])
        self.assertEqual(x_res["platform"]["platform"], "xenium")
        x_ad = ad.read_h5ad(x_out)
        self.assertEqual(x_ad.shape, (4, 3))
        self.assertEqual(float(x_ad.obs["control_probe_counts"].sum()), 2.0)

        # 2) NanoString CosMx directory reader
        cdir = os.path.join(self.work, "cosmx_sample")
        os.makedirs(cdir, exist_ok=True)
        pd.DataFrame({
            "fov": [1, 1, 2],
            "cell_ID": [1, 2, 1],
            "EPCAM": [10, 1, 8],
            "CD3D": [0, 9, 2],
            "NegPrb1": [1, 0, 2],
        }).to_csv(os.path.join(cdir, "Run1_exprMat_file.csv"), index=False)
        pd.DataFrame({
            "fov": [1, 1, 2],
            "cell_ID": [1, 2, 1],
            "CenterX_global_px": [100.0, 110.0, 500.0],
            "CenterY_global_px": [200.0, 210.0, 520.0],
        }).to_csv(os.path.join(cdir, "Run1_metadata_file.csv"), index=False)
        c_out = os.path.join(self.work, "cosmx.h5ad")
        c_res = run_tool("project_inspect.py", ["--input", cdir, "--output", c_out])
        self.assertEqual(c_res["platform"]["platform"], "cosmx")
        c_ad = ad.read_h5ad(c_out)
        self.assertEqual(c_ad.shape, (3, 2))
        self.assertEqual(float(c_ad.obs["negprobe_counts"].sum()), 3.0)

        # 3) Vizgen MERSCOPE directory reader
        mdir = os.path.join(self.work, "merscope_sample")
        os.makedirs(mdir, exist_ok=True)
        pd.DataFrame({
            "cell": ["m1", "m2", "m3"],
            "EPCAM": [12, 3, 9],
            "CD3D": [2, 11, 1],
            "Blank-001": [1, 0, 1],
        }).to_csv(os.path.join(mdir, "cell_by_gene.csv"), index=False)
        pd.DataFrame({
            "EntityID": ["m1", "m2", "m3"],
            "center_x": [5.0, 15.0, 25.0],
            "center_y": [8.0, 18.0, 28.0],
            "volume": [200.0, 210.0, 190.0],
        }).to_csv(os.path.join(mdir, "cell_metadata.csv"), index=False)
        m_out = os.path.join(self.work, "merscope.h5ad")
        m_res = run_tool("project_inspect.py", ["--input", mdir, "--output", m_out])
        self.assertEqual(m_res["platform"]["platform"], "merscope")
        m_ad = ad.read_h5ad(m_out)
        self.assertEqual(m_ad.shape, (3, 2))
        self.assertEqual(float(m_ad.obs["blank_counts"].sum()), 2.0)

        # 4) Multi-replicate spatial niche differential abundance (propeller logit EB)
        rep_ad = ad.read_h5ad(self.h5ad)
        # Create 4 biological replicates (S1, S2 control; S3, S4 treated) where treated expands domain "2" / shrinks "0"
        xs = rep_ad.obsm["spatial"][:, 0]
        ys = rep_ad.obsm["spatial"][:, 1]
        rep_ids = []
        rep_conds = []
        new_clusters = []
        for x, y, cl in zip(xs, ys, rep_ad.obs["leiden"].astype(str)):
            if y < 50:
                rep_ids.append("S1" if x < 60 else "S2")
                rep_conds.append("control")
                new_clusters.append("0" if x < 60 else cl)
            else:
                rep_ids.append("S3" if x < 60 else "S4")
                rep_conds.append("treated")
                new_clusters.append("2" if x >= 30 else cl)
        rep_ad.obs["sample"] = pd.Categorical(rep_ids)
        rep_ad.obs["condition"] = pd.Categorical(rep_conds)
        rep_ad.obs["leiden"] = pd.Categorical(new_clusters)
        rep_h5 = os.path.join(self.work, "rep_spatial.h5ad")
        rep_ad.write_h5ad(rep_h5)

        da_tsv = os.path.join(self.work, "niche_da.tsv")
        da_res = run_tool(
            "niche.py",
            [
                "--input", rep_h5,
                "--output", os.path.join(self.work, "rep_niche.h5ad"),
                "--figures_dir", os.path.join(self.work, "figs_rep_niche"),
                "--sample_column", "sample",
                "--group_column", "condition",
                "--niche_da_output", da_tsv,
                "--niche_resolution", "0.4",
            ],
        )
        da_block = da_res["niche"]["differential_abundance"]
        self.assertEqual(da_block["method"], "propeller_logit_eb")
        self.assertEqual(da_block["replicates_per_condition"], {"control": 2, "treated": 2})
        self.assertTrue(os.path.isfile(da_tsv))
        self.assertTrue(os.path.isfile(os.path.join(self.work, "figs_rep_niche", "niche-replicate-proportions.png")))


if __name__ == "__main__":
    unittest.main()
