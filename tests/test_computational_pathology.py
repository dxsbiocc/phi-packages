"""End-to-end integration tests for the computational-pathology plugin and local/modules/wsi_tiling wrapper."""

from __future__ import annotations

import importlib.util
import json
import math
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
PLUGIN_ROOT = REPO_ROOT / "resources" / "plugins" / "computational-pathology"
INGEST_SCRIPTS = PLUGIN_ROOT / "skills" / "pathology-ingest-qc" / "scripts"
BRIDGE_SCRIPTS = PLUGIN_ROOT / "skills" / "pathology-spatial-bridge" / "scripts"
MORPH_SCRIPTS = PLUGIN_ROOT / "skills" / "pathology-morphology-features" / "scripts"
MIL_SCRIPTS = PLUGIN_ROOT / "skills" / "pathology-cohort-mil" / "scripts"
TILE_WSI_SCRIPT = REPO_ROOT / "resources" / "wrappers" / "modules" / "local" / "wsi_tiling" / "bin" / "tile_wsi.py"
STAIN_FEAT_SCRIPT = REPO_ROOT / "resources" / "wrappers" / "modules" / "local" / "wsi_stain_features" / "bin" / "extract_tile_features.py"
COHORT_AGG_SCRIPT = REPO_ROOT / "resources" / "wrappers" / "workflows" / "local" / "wsi_pathology_cohort" / "bin" / "aggregate_cohort_summaries.py"

CORE_DEPS = ("click", "numpy", "pandas", "scipy", "PIL", "matplotlib")
HAS_CORE_DEPS = all(importlib.util.find_spec(mod) is not None for mod in CORE_DEPS)
HAS_ANNDATA = importlib.util.find_spec("anndata") is not None


def _run_py(script: Path, *args: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(script), *args],
        capture_output=True,
        text=True,
        check=False,
    )


@unittest.skipUnless(HAS_CORE_DEPS, "Requires click, numpy, pandas, scipy, pillow, and matplotlib")
class ComputationalPathologyE2ETest(unittest.TestCase):
    def setUp(self) -> None:
        self._tmpdir = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmpdir.name)
        self.slide_path = self.tmp / "slides" / "SLIDE_001.png"
        self.slide_path.parent.mkdir(parents=True, exist_ok=True)
        self._create_synthetic_slide(self.slide_path)

    def tearDown(self) -> None:
        self._tmpdir.cleanup()

    def _create_synthetic_slide(self, path: Path) -> None:
        import numpy as np
        from PIL import Image

        rng = np.random.default_rng(42)
        # 512x512 white background
        img = np.full((512, 512, 3), 248, dtype=np.uint8)
        # Left half: textured H&E-like tissue (pink/purple with high-frequency nuclear texture)
        tissue = np.zeros((512, 256, 3), dtype=np.int16)
        tissue[:, :, 0] = rng.integers(145, 205, size=(512, 256))
        tissue[:, :, 1] = rng.integers(85, 135, size=(512, 256))
        tissue[:, :, 2] = rng.integers(140, 195, size=(512, 256))
        # Add sharper nuclear dots for strong Laplacian variance
        tissue[::8, ::8, :] = [75, 45, 120]
        img[:, :256, :] = np.clip(tissue, 0, 255).astype(np.uint8)
        Image.fromarray(img, mode="RGB").save(path)

    def test_01_wsi_tiling_and_h5path_guard(self) -> None:
        import pandas as pd

        out_tsv = self.tmp / "tiling" / "SLIDE_001.tiles.tsv"
        out_json = self.tmp / "tiling" / "SLIDE_001.tiling_summary.json"
        tiles_dir = self.tmp / "tiling" / "tiles_png"
        out_tsv.parent.mkdir(parents=True, exist_ok=True)

        proc = _run_py(
            TILE_WSI_SCRIPT,
            "--input", str(self.slide_path),
            "--slide-id", "SLIDE_001",
            "--tile-size-px", "128",
            "--mpp", "0.5",
            "--min-tissue-frac", "0.30",
            "--stain-norm", "reinhard",
            "--save-tiles-dir", str(tiles_dir),
            "--out-tsv", str(out_tsv),
            "--out-json", str(out_json),
        )
        self.assertEqual(proc.returncode, 0, msg=f"tile_wsi failed:\nSTDOUT:{proc.stdout}\nSTDERR:{proc.stderr}")
        self.assertTrue(out_tsv.exists())
        self.assertTrue(out_json.exists())

        df = pd.read_csv(out_tsv, sep="\t")
        # Left 256x512 half -> 2x4 = 8 tissue tiles
        self.assertEqual(len(df), 8)
        for col in ("tile_id", "slide_id", "x_px", "y_px", "x_um", "y_um", "tissue_frac", "blank_frac", "blur_score", "mean_r", "mean_g", "mean_b"):
            self.assertIn(col, df.columns)
        self.assertTrue((df["tissue_frac"] >= 0.30).all())
        self.assertTrue((df["blur_score"] > 10.0).all())

        summary = json.loads(out_json.read_text(encoding="utf-8"))
        self.assertEqual(summary["slide_id"], "SLIDE_001")
        self.assertEqual(summary["n_tiles_emitted"], 8)
        self.assertEqual(summary["downsample"], 1)
        self.assertEqual(len(list(tiles_dir.glob("*.png"))), 8)

        # Verify .h5path is rejected
        fake_h5path = self.tmp / "legacy.h5path"
        fake_h5path.write_bytes(b"not-supported")
        bad = _run_py(
            TILE_WSI_SCRIPT,
            "--input", str(fake_h5path),
            "--slide-id", "LEGACY",
            "--out-tsv", str(self.tmp / "bad.tsv"),
            "--out-json", str(self.tmp / "bad.json"),
        )
        self.assertNotEqual(bad.returncode, 0)

    def test_02_idc_manifest_and_phi_stripping(self) -> None:
        import pandas as pd

        meta_csv = self.tmp / "idc_meta.csv"
        pd.DataFrame(
            [
                {
                    "slide_id": "SLIDE_001",
                    "collection_id": "tcga_luad",
                    "Modality": "SM",
                    "SeriesInstanceUID": "1.2.840.10008.5.1.4.1.1.77.1.6.1",
                    "PatientName": "DOE^JANE",
                    "PatientBirthDate": "19700101",
                }
            ]
        ).to_csv(meta_csv, index=False)

        out_tsv = self.tmp / "manifest.tsv"
        proc = _run_py(
            INGEST_SCRIPTS / "path_idc_manifest.py",
            "--input-dir", str(self.slide_path.parent),
            "--metadata", str(meta_csv),
            "--output", str(out_tsv),
        )
        self.assertEqual(proc.returncode, 0, msg=f"path_idc_manifest failed:\nSTDOUT:{proc.stdout}\nSTDERR:{proc.stderr}")
        self.assertTrue(out_tsv.exists())
        self.assertTrue(Path(f"{out_tsv}.phi-artifact.json").exists())

        df = pd.read_csv(out_tsv, sep="\t")
        self.assertEqual(len(df), 1)
        self.assertEqual(df.loc[0, "slide_id"], "SLIDE_001")
        self.assertNotIn("PatientName", df.columns)
        self.assertNotIn("PatientBirthDate", df.columns)

        payload = json.loads(proc.stdout)
        self.assertEqual(payload["status"], "ok")
        self.assertIn("PatientName", payload["phi_columns_dropped"])

    def test_03_inspect_slide_and_h5path_rejection(self) -> None:
        out_json = self.tmp / "inspect.json"
        proc = _run_py(
            INGEST_SCRIPTS / "path_inspect_slide.py",
            "--input", str(self.slide_path),
            "--output", str(out_json),
        )
        self.assertEqual(proc.returncode, 0, msg=f"path_inspect_slide failed:\nSTDOUT:{proc.stdout}\nSTDERR:{proc.stderr}")
        self.assertTrue(out_json.exists())

        info = json.loads(out_json.read_text(encoding="utf-8"))
        self.assertEqual(info["width_px"], 512)
        self.assertEqual(info["height_px"], 512)

        fake_h5path = self.tmp / "legacy.h5path"
        fake_h5path.write_bytes(b"legacy")
        bad = _run_py(INGEST_SCRIPTS / "path_inspect_slide.py", "--input", str(fake_h5path))
        self.assertNotEqual(bad.returncode, 0)

    def test_04_tile_qc_filtering(self) -> None:
        import pandas as pd

        tiles_tsv = self.tmp / "raw_tiles.tsv"
        rows = []
        # 10 good tiles
        for i in range(10):
            rows.append(
                {
                    "tile_id": f"good_{i}",
                    "slide_id": "SLIDE_001",
                    "x_um": float(i * 64),
                    "y_um": float((i % 2) * 64),
                    "tissue_frac": 0.80 + 0.01 * (i % 3),
                    "blank_frac": 0.15,
                    "blur_score": 120.0 + i * 2.0,
                    "mean_r": 175.0 + (i % 3),
                    "mean_g": 110.0 + (i % 2),
                    "mean_b": 165.0 + (i % 3),
                }
            )
        # 3 bad tiles: low tissue, blurry, stain outlier
        rows.append({"tile_id": "bad_tissue", "slide_id": "SLIDE_001", "x_um": 700.0, "y_um": 0.0, "tissue_frac": 0.05, "blank_frac": 0.92, "blur_score": 120.0, "mean_r": 175.0, "mean_g": 110.0, "mean_b": 165.0})
        rows.append({"tile_id": "bad_blur", "slide_id": "SLIDE_001", "x_um": 764.0, "y_um": 0.0, "tissue_frac": 0.85, "blank_frac": 0.10, "blur_score": 2.0, "mean_r": 175.0, "mean_g": 110.0, "mean_b": 165.0})
        rows.append({"tile_id": "bad_stain", "slide_id": "SLIDE_001", "x_um": 828.0, "y_um": 0.0, "tissue_frac": 0.85, "blank_frac": 0.10, "blur_score": 120.0, "mean_r": 10.0, "mean_g": 245.0, "mean_b": 10.0})
        pd.DataFrame(rows).to_csv(tiles_tsv, sep="\t", index=False)

        qc_dir = self.tmp / "qc_out"
        proc = _run_py(
            INGEST_SCRIPTS / "path_tile_qc.py",
            "--input", str(tiles_tsv),
            "--output-dir", str(qc_dir),
        )
        self.assertEqual(proc.returncode, 0, msg=f"path_tile_qc failed:\nSTDOUT:{proc.stdout}\nSTDERR:{proc.stderr}")
        passed = pd.read_csv(qc_dir / "tiles_qc_passed.tsv", sep="\t")
        self.assertEqual(len(passed), 10)
        self.assertTrue((qc_dir / "slide_qc_summary.tsv").exists())
        self.assertTrue((qc_dir / "tile_qc_summary.png").exists())
        self.assertTrue((qc_dir / "tiles_qc_passed.tsv.phi-artifact.json").exists())

    def test_05_register_aggregate_and_anndata_chain(self) -> None:
        import numpy as np
        import pandas as pd

        # Known similarity transform: scale=1.25, theta=30 deg, t=(120, -45)
        scale = 1.25
        theta = math.radians(30.0)
        c, s = math.cos(theta), math.sin(theta)
        M = scale * np.array([[c, -s], [s, c]])
        t = np.array([120.0, -45.0])

        src_pts = np.array(
            [
                [0.0, 0.0],
                [200.0, 0.0],
                [0.0, 200.0],
                [200.0, 200.0],
                [100.0, 50.0],
                [50.0, 150.0],
            ]
        )
        dst_pts = src_pts @ M.T + t

        landmarks_tsv = self.tmp / "landmarks.tsv"
        pd.DataFrame(
            {
                "landmark_id": [f"LM_{i}" for i in range(len(src_pts))],
                "src_x": src_pts[:, 0],
                "src_y": src_pts[:, 1],
                "dst_x": dst_pts[:, 0],
                "dst_y": dst_pts[:, 1],
            }
        ).to_csv(landmarks_tsv, sep="\t", index=False)

        tiles_tsv = self.tmp / "tiles_for_reg.tsv"
        tiles_df = pd.DataFrame(
            {
                "tile_id": [f"T_{i}" for i in range(len(src_pts))],
                "slide_id": ["SLIDE_001"] * len(src_pts),
                "x_um": src_pts[:, 0],
                "y_um": src_pts[:, 1],
                "tissue_frac": [0.85] * len(src_pts),
                "blur_score": [120.0 + i * 5.0 for i in range(len(src_pts))],
                "mean_r": [170.0 + i for i in range(len(src_pts))],
                "mean_g": [110.0 + i for i in range(len(src_pts))],
                "mean_b": [160.0 + i for i in range(len(src_pts))],
            }
        )
        tiles_df.to_csv(tiles_tsv, sep="\t", index=False)

        reg_dir = self.tmp / "reg_out"
        proc_reg = _run_py(
            BRIDGE_SCRIPTS / "path_register_coords.py",
            "--landmarks", str(landmarks_tsv),
            "--output-dir", str(reg_dir),
            "--mode", "similarity",
            "--coords-table", str(tiles_tsv),
        )
        self.assertEqual(proc_reg.returncode, 0, msg=f"path_register_coords failed:\nSTDOUT:{proc_reg.stdout}\nSTDERR:{proc_reg.stderr}")

        tfm = json.loads((reg_dir / "registration_transform.json").read_text(encoding="utf-8"))
        self.assertLess(tfm["train_rmse"], 1e-6)
        self.assertLess(tfm["loocv_rmse"], 1e-6)
        self.assertTrue((reg_dir / "registration_qc.png").exists())

        reg_tiles_for_agg = reg_dir / "registered_coords.tsv"
        reg_coords = pd.read_csv(reg_tiles_for_agg, sep="\t")
        np.testing.assert_allclose(reg_coords[["x_um", "y_um"]].to_numpy(), dst_pts, atol=1e-4)
        np.testing.assert_allclose(reg_coords[["src_x_orig", "src_y_orig"]].to_numpy(), src_pts, atol=1e-4)

        # Optional embeddings .npz
        emb_npz = self.tmp / "tile_embeddings.npz"
        np.savez(
            emb_npz,
            tile_ids=np.array(tiles_df["tile_id"].tolist()),
            embeddings=np.arange(len(src_pts) * 4, dtype=np.float32).reshape(len(src_pts), 4),
        )

        # Spatial spots near dst_pts
        spots_tsv = self.tmp / "spots.tsv"
        pd.DataFrame(
            {
                "spot_id": [f"SPOT_{i}" for i in range(4)],
                "x_um": dst_pts[:4, 0] + 5.0,
                "y_um": dst_pts[:4, 1] - 5.0,
            }
        ).to_csv(spots_tsv, sep="\t", index=False)

        agg_out = self.tmp / "spot_pathology.tsv"
        proc_agg = _run_py(
            BRIDGE_SCRIPTS / "path_tile_aggregate.py",
            "--tiles", str(reg_tiles_for_agg),
            "--spots", str(spots_tsv),
            "--embeddings-npz", str(emb_npz),
            "--method", "radius",
            "--radius-um", "100.0",
            "--weighting", "gaussian",
            "--output", str(agg_out),
        )
        self.assertEqual(proc_agg.returncode, 0, msg=f"path_tile_aggregate failed:\nSTDOUT:{proc_agg.stdout}\nSTDERR:{proc_agg.stderr}")
        self.assertTrue(agg_out.exists())
        self.assertTrue(Path(f"{agg_out}.phi-artifact.json").exists())

        spot_df = pd.read_csv(agg_out, sep="\t")
        self.assertEqual(len(spot_df), 4)
        self.assertTrue((spot_df["n_tiles_matched"] >= 1).all())
        self.assertIn("emb_0", spot_df.columns)

        # Test AnnData export when anndata is installed
        if HAS_ANNDATA:
            import anndata as ad

            standalone_h5ad = self.tmp / "pathology_only.h5ad"
            proc_ad = _run_py(
                BRIDGE_SCRIPTS / "path_to_anndata.py",
                "--features", str(agg_out),
                "--output", str(standalone_h5ad),
                "--mpp", "0.5",
            )
            self.assertEqual(proc_ad.returncode, 0, msg=f"path_to_anndata standalone failed:\nSTDOUT:{proc_ad.stdout}\nSTDERR:{proc_ad.stderr}")
            adata = ad.read_h5ad(standalone_h5ad)
            self.assertEqual(adata.n_obs, 4)
            self.assertIn("spatial", adata.obsm)

            # Enrich an existing spatial .h5ad
            base_h5ad = self.tmp / "base_spatial.h5ad"
            base = ad.AnnData(
                X=np.ones((4, 3), dtype=np.float32),
                obs=pd.DataFrame(index=[f"SPOT_{i}" for i in range(4)]),
                var=pd.DataFrame(index=["G1", "G2", "G3"]),
            )
            base.obsm["spatial"] = dst_pts[:4]
            base.write_h5ad(base_h5ad)

            enriched_h5ad = self.tmp / "enriched_spatial.h5ad"
            proc_enr = _run_py(
                BRIDGE_SCRIPTS / "path_to_anndata.py",
                "--features", str(agg_out),
                "--base-h5ad", str(base_h5ad),
                "--output", str(enriched_h5ad),
                "--mpp", "0.5",
            )
            self.assertEqual(proc_enr.returncode, 0, msg=f"path_to_anndata enrich failed:\nSTDOUT:{proc_enr.stdout}\nSTDERR:{proc_enr.stderr}")
            enriched = ad.read_h5ad(enriched_h5ad)
            self.assertIn("X_pathology", enriched.obsm)
            self.assertIn("pathology_provenance", enriched.uns["spatial"])



    def test_06_adversarial_manifest_dedup_and_radiology_warning(self) -> None:
        import pandas as pd

        # Add an uppercase .DCM file in a subfolder to test case-insensitive discovery
        dcm_dir = self.slide_path.parent / "SERIES_UPPER"
        dcm_dir.mkdir(exist_ok=True)
        (dcm_dir / "IMG001.DCM").write_bytes(b"fake-dicom")

        # Duplicate metadata rows (simulating multi-level IDC DICOM instances) + CT modality
        meta_csv = self.tmp / "idc_dup_ct.csv"
        pd.DataFrame(
            [
                {"slide_id": "SLIDE_001", "Modality": "CT", "collection_id": "tcga_luad"},
                {"slide_id": "SLIDE_001", "Modality": "CT", "collection_id": "tcga_luad"},
                {"slide_id": "SLIDE_001", "Modality": "CT", "collection_id": "tcga_luad"},
            ]
        ).to_csv(meta_csv, index=False)

        out_tsv = self.tmp / "manifest_adv.tsv"
        proc = _run_py(
            INGEST_SCRIPTS / "path_idc_manifest.py",
            "--input-dir", str(self.slide_path.parent),
            "--metadata", str(meta_csv),
            "--output", str(out_tsv),
        )
        self.assertEqual(proc.returncode, 0, msg=f"STDOUT:{proc.stdout}\nSTDERR:{proc.stderr}")
        df = pd.read_csv(out_tsv, sep="\t")
        # Must NOT fan out SLIDE_001 into 3 rows: 1 PNG + 1 uppercase DCM folder = 2 rows
        self.assertEqual(len(df), 2)
        payload = json.loads(proc.stdout)
        joined_warn = " ".join(payload["warnings"])
        self.assertIn("duplicate metadata rows", joined_warn)
        self.assertIn("non-pathology radiology", joined_warn)

    def test_07_adversarial_tile_qc_nan_and_zero_pass(self) -> None:
        import numpy as np
        import pandas as pd

        # Case A: constant stain (MAD=0) + one tile with NaN RGB (must fail as stain_missing)
        tiles_a = self.tmp / "tiles_const_nan.tsv"
        pd.DataFrame(
            [
                {"tile_id": "t0", "slide_id": "S1", "tissue_frac": 0.8, "blank_frac": 0.1, "blur_score": 50.0, "mean_r": 150.0, "mean_g": 100.0, "mean_b": 140.0},
                {"tile_id": "t1", "slide_id": "S1", "tissue_frac": 0.8, "blank_frac": 0.1, "blur_score": 50.0, "mean_r": 150.0, "mean_g": 100.0, "mean_b": 140.0},
                {"tile_id": "t_nan", "slide_id": "S1", "tissue_frac": 0.8, "blank_frac": 0.1, "blur_score": 50.0, "mean_r": np.nan, "mean_g": 100.0, "mean_b": 140.0},
            ]
        ).to_csv(tiles_a, sep="\t", index=False)

        qc_a = self.tmp / "qc_a"
        proc_a = _run_py(INGEST_SCRIPTS / "path_tile_qc.py", "--input", str(tiles_a), "--output-dir", str(qc_a))
        self.assertEqual(proc_a.returncode, 0, msg=f"STDOUT:{proc_a.stdout}\nSTDERR:{proc_a.stderr}")
        passed_a = pd.read_csv(qc_a / "tiles_qc_passed.tsv", sep="\t")
        self.assertEqual(len(passed_a), 2)
        ann_a = pd.read_csv(qc_a / "tiles_qc_annotated.tsv", sep="\t")
        nan_reason = ann_a.loc[ann_a["tile_id"] == "t_nan", "qc_reasons"].iloc[0]
        self.assertIn("stain_missing", nan_reason)

        # Case B: all tiles fail + all-NaN blur_score
        tiles_b = self.tmp / "tiles_all_fail.tsv"
        pd.DataFrame(
            [
                {"tile_id": "f0", "slide_id": "S2", "tissue_frac": 0.01, "blank_frac": 0.99, "blur_score": np.nan, "mean_r": np.nan, "mean_g": np.nan, "mean_b": np.nan},
            ]
        ).to_csv(tiles_b, sep="\t", index=False)
        qc_b = self.tmp / "qc_b"
        proc_b = _run_py(INGEST_SCRIPTS / "path_tile_qc.py", "--input", str(tiles_b), "--output-dir", str(qc_b))
        self.assertEqual(proc_b.returncode, 0, msg=f"STDOUT:{proc_b.stdout}\nSTDERR:{proc_b.stderr}")
        self.assertEqual(json.loads(proc_b.stdout)["n_tiles_passed"], 0)
        self.assertTrue((qc_b / "tile_qc_summary.png").exists())

    def test_08_adversarial_registration_degenerate_and_reflection(self) -> None:
        import numpy as np
        import pandas as pd

        # 1. Coincident landmarks -> rejected in rigid & similarity
        coinc = self.tmp / "lm_coinc.tsv"
        pd.DataFrame({"src_x": [10.0, 10.0, 10.0], "src_y": [20.0, 20.0, 20.0], "dst_x": [1.0, 2.0, 3.0], "dst_y": [1.0, 2.0, 3.0]}).to_csv(coinc, sep="\t", index=False)
        for mode in ("rigid", "similarity"):
            proc = _run_py(BRIDGE_SCRIPTS / "path_register_coords.py", "--landmarks", str(coinc), "--output-dir", str(self.tmp / f"reg_{mode}"), "--mode", mode)
            self.assertNotEqual(proc.returncode, 0)

        # 2. Pure mirror reflection -> affine succeeds with mirror warning
        refl = self.tmp / "lm_refl.tsv"
        pd.DataFrame(
            {
                "src_x": [0.0, 100.0, 0.0, 100.0],
                "src_y": [0.0, 0.0, 100.0, 100.0],
                "dst_x": [0.0, -100.0, 0.0, -100.0],
                "dst_y": [0.0, 0.0, 100.0, 100.0],
            }
        ).to_csv(refl, sep="\t", index=False)
        proc_aff = _run_py(BRIDGE_SCRIPTS / "path_register_coords.py", "--landmarks", str(refl), "--output-dir", str(self.tmp / "reg_refl_aff"), "--mode", "affine")
        self.assertEqual(proc_aff.returncode, 0, msg=f"STDOUT:{proc_aff.stdout}\nSTDERR:{proc_aff.stderr}")
        self.assertIn("mirror reflection", " ".join(json.loads(proc_aff.stdout)["warnings"]))

        # 3. NaN in coords_table -> rejected cleanly
        good_lm = self.tmp / "lm_good.tsv"
        pd.DataFrame({"src_x": [0.0, 10.0, 0.0], "src_y": [0.0, 0.0, 10.0], "dst_x": [0.0, 10.0, 0.0], "dst_y": [0.0, 0.0, 10.0]}).to_csv(good_lm, sep="\t", index=False)
        bad_coords = self.tmp / "bad_coords.tsv"
        pd.DataFrame({"tile_id": ["t0"], "x_um": [np.nan], "y_um": [5.0]}).to_csv(bad_coords, sep="\t", index=False)
        proc_nan = _run_py(BRIDGE_SCRIPTS / "path_register_coords.py", "--landmarks", str(good_lm), "--output-dir", str(self.tmp / "reg_nan"), "--coords-table", str(bad_coords))
        self.assertNotEqual(proc_nan.returncode, 0)

    def test_09_adversarial_aggregate_edge_cases(self) -> None:
        import numpy as np
        import pandas as pd

        tiles = self.tmp / "agg_tiles.tsv"
        pd.DataFrame(
            {
                "tile_id": ["T0", "T1"],
                "x_um": [0.0, 100.0],
                "y_um": [0.0, 0.0],
                "blur_score": [50.0, 150.0],
            }
        ).to_csv(tiles, sep="\t", index=False)

        # Spot exactly on top of T0 (distance=0) + k_neighbors > n_tiles
        spots = self.tmp / "agg_spots.tsv"
        pd.DataFrame({"spot_id": ["S0", "S_FAR"], "x_um": [0.0, 9999.0], "y_um": [0.0, 9999.0]}).to_csv(spots, sep="\t", index=False)

        out_knn = self.tmp / "agg_knn.tsv"
        proc_knn = _run_py(
            BRIDGE_SCRIPTS / "path_tile_aggregate.py",
            "--tiles", str(tiles),
            "--spots", str(spots),
            "--method", "knn",
            "--k-neighbors", "10",
            "--weighting", "inverse_distance",
            "--output", str(out_knn),
        )
        self.assertEqual(proc_knn.returncode, 0, msg=f"STDOUT:{proc_knn.stdout}\nSTDERR:{proc_knn.stderr}")
        df_knn = pd.read_csv(out_knn, sep="\t")
        self.assertEqual(df_knn.loc[0, "n_tiles_matched"], 2)
        self.assertTrue(np.isfinite(df_knn.loc[0, "blur_score"]))

        # Zero overlapping tile_ids in embeddings_npz -> clean error
        bad_npz = self.tmp / "no_overlap.npz"
        np.savez(bad_npz, tile_ids=np.array(["OTHER_1", "OTHER_2"]), embeddings=np.ones((2, 3), dtype=np.float32))
        proc_no_ov = _run_py(
            BRIDGE_SCRIPTS / "path_tile_aggregate.py",
            "--tiles", str(tiles),
            "--spots", str(spots),
            "--embeddings-npz", str(bad_npz),
            "--output", str(self.tmp / "agg_fail.tsv"),
        )
        self.assertNotEqual(proc_no_ov.returncode, 0)
        self.assertIn("No overlapping tile_ids", proc_no_ov.stdout + proc_no_ov.stderr)

        # Negative radius rejected
        proc_neg = _run_py(
            BRIDGE_SCRIPTS / "path_tile_aggregate.py",
            "--tiles", str(tiles),
            "--spots", str(spots),
            "--radius-um", "-10",
            "--output", str(self.tmp / "agg_neg.tsv"),
        )
        self.assertNotEqual(proc_neg.returncode, 0)

    def test_10_adversarial_tile_wsi_guards_and_blur_invariance(self) -> None:
        import numpy as np
        import pandas as pd
        from PIL import Image

        # 1. Path traversal in --slide-id rejected
        bad_id = _run_py(
            TILE_WSI_SCRIPT,
            "--input", str(self.slide_path),
            "--slide-id", "../evil",
            "--out-tsv", str(self.tmp / "evil.tsv"),
            "--out-json", str(self.tmp / "evil.json"),
        )
        self.assertNotEqual(bad_id.returncode, 0)

        # 2. Image smaller than tile-size-px -> exits 0 with 0 tiles + valid header
        tiny = self.tmp / "tiny.png"
        Image.fromarray(np.full((64, 64, 3), 150, dtype=np.uint8)).save(tiny)
        tiny_tsv = self.tmp / "tiny.tsv"
        tiny_json = self.tmp / "tiny.json"
        proc_tiny = _run_py(
            TILE_WSI_SCRIPT,
            "--input", str(tiny),
            "--slide-id", "TINY",
            "--tile-size-px", "256",
            "--out-tsv", str(tiny_tsv),
            "--out-json", str(tiny_json),
        )
        self.assertEqual(proc_tiny.returncode, 0, msg=f"STDOUT:{proc_tiny.stdout}\nSTDERR:{proc_tiny.stderr}")
        self.assertEqual(json.loads(tiny_json.read_text(encoding="utf-8"))["n_tiles_emitted"], 0)
        self.assertEqual(len(pd.read_csv(tiny_tsv, sep="\t")), 0)

        # 3. Blur score is invariant to --stain-norm reinhard (computed on raw tile)
        tsv_none = self.tmp / "blur_none.tsv"
        tsv_rein = self.tmp / "blur_rein.tsv"
        p1 = _run_py(TILE_WSI_SCRIPT, "--input", str(self.slide_path), "--slide-id", "S1", "--tile-size-px", "128", "--stain-norm", "none", "--out-tsv", str(tsv_none), "--out-json", str(self.tmp / "b1.json"))
        p2 = _run_py(TILE_WSI_SCRIPT, "--input", str(self.slide_path), "--slide-id", "S1", "--tile-size-px", "128", "--stain-norm", "reinhard", "--out-tsv", str(tsv_rein), "--out-json", str(self.tmp / "b2.json"))
        self.assertEqual(p1.returncode, 0)
        self.assertEqual(p2.returncode, 0)
        df1 = pd.read_csv(tsv_none, sep="\t")
        df2 = pd.read_csv(tsv_rein, sep="\t")
        np.testing.assert_allclose(df1["blur_score"].to_numpy(), df2["blur_score"].to_numpy(), atol=1e-6)



    def test_11_morphology_features_and_wsi_stain_module(self) -> None:
        import numpy as np
        import pandas as pd

        # 1. Tile synthetic slide with --save-tiles-dir
        tiling_dir = self.tmp / "p2_tiling"
        tiles_tsv = tiling_dir / "SLIDE_001.tiles.tsv"
        tiles_dir = tiling_dir / "tiles_png"
        proc_t = _run_py(
            TILE_WSI_SCRIPT,
            "--input", str(self.slide_path),
            "--slide-id", "SLIDE_001",
            "--tile-size-px", "128",
            "--mpp", "0.5",
            "--save-tiles-dir", str(tiles_dir),
            "--out-tsv", str(tiles_tsv),
            "--out-json", str(tiling_dir / "summary.json"),
        )
        self.assertEqual(proc_t.returncode, 0, msg=f"STDOUT:{proc_t.stdout}\nSTDERR:{proc_t.stderr}")

        # 2. Run plugin path_extract_tile_features.py
        morph_dir = self.tmp / "p2_morph"
        proc_m = _run_py(
            MORPH_SCRIPTS / "path_extract_tile_features.py",
            "--tiles", str(tiles_tsv),
            "--output-dir", str(morph_dir),
        )
        self.assertEqual(proc_m.returncode, 0, msg=f"STDOUT:{proc_m.stdout}\nSTDERR:{proc_m.stderr}")
        mdf = pd.read_csv(morph_dir / "tile_morphology_features.tsv", sep="\t")
        self.assertEqual(len(mdf), 8)
        for col in ("hema_od_mean", "eosin_od_mean", "nuclear_area_frac", "he_od_ratio", "gray_entropy", "grad_energy"):
            self.assertIn(col, mdf.columns)
            self.assertTrue(np.all(np.isfinite(mdf[col].to_numpy())))
        self.assertTrue((morph_dir / "tile_morphology_embeddings.npz").exists())
        self.assertTrue((morph_dir / "morphology_feature_summary.png").exists())
        self.assertTrue((morph_dir / "tile_morphology_features.tsv.phi-artifact.json").exists())

        # 3. Run standalone Nextflow bin/extract_tile_features.py and verify exact numeric match
        nf_out_tsv = self.tmp / "p2_nf" / "SLIDE_001.tile_features.tsv"
        nf_out_npz = self.tmp / "p2_nf" / "SLIDE_001.tile_embeddings.npz"
        nf_out_json = self.tmp / "p2_nf" / "SLIDE_001.feature_summary.json"
        proc_nf = _run_py(
            STAIN_FEAT_SCRIPT,
            "--tiles-tsv", str(tiles_tsv),
            "--tiles-dir", str(tiles_dir),
            "--slide-id", "SLIDE_001",
            "--out-tsv", str(nf_out_tsv),
            "--out-npz", str(nf_out_npz),
            "--out-json", str(nf_out_json),
        )
        self.assertEqual(proc_nf.returncode, 0, msg=f"STDOUT:{proc_nf.stdout}\nSTDERR:{proc_nf.stderr}")
        nf_df = pd.read_csv(nf_out_tsv, sep="\t")
        np.testing.assert_allclose(nf_df["hema_od_mean"].to_numpy(), mdf["hema_od_mean"].to_numpy(), atol=1e-5)
        np.testing.assert_allclose(nf_df["nuclear_area_frac"].to_numpy(), mdf["nuclear_area_frac"].to_numpy(), atol=1e-5)

        # 4. Unsafe slide-id rejected in container script
        bad_nf = _run_py(
            STAIN_FEAT_SCRIPT,
            "--tiles-tsv", str(tiles_tsv),
            "--tiles-dir", str(tiles_dir),
            "--slide-id", "../escape",
            "--out-tsv", str(self.tmp / "bad.tsv"),
            "--out-npz", str(self.tmp / "bad.npz"),
            "--out-json", str(self.tmp / "bad.json"),
        )
        self.assertNotEqual(bad_nf.returncode, 0)

    def test_12_spatial_corr_and_fdr_control(self) -> None:
        import numpy as np
        import pandas as pd

        rng = np.random.default_rng(7)
        n_spots = 30
        spot_ids = [f"SPOT_{i:02d}" for i in range(n_spots)]
        hema = np.linspace(0.1, 0.9, n_spots)
        eosin = rng.normal(0.5, 0.1, n_spots)

        path_tsv = self.tmp / "spot_path.tsv"
        pd.DataFrame(
            {
                "spot_id": spot_ids,
                "x_um": np.arange(n_spots, dtype=float) * 50.0,
                "y_um": np.zeros(n_spots, dtype=float),
                "n_tiles_matched": [4] * n_spots,
                "hema_od_mean": hema,
                "eosin_od_mean": eosin,
            }
        ).to_csv(path_tsv, sep="\t", index=False)

        # MKI67 strongly positively correlated with hema_od_mean; COL1A1 negatively; NOISE independent; CONST constant
        expr_tsv = self.tmp / "spot_expr.tsv"
        pd.DataFrame(
            {
                "spot_id": spot_ids,
                "MKI67": 5.0 * hema + rng.normal(0, 0.05, n_spots),
                "COL1A1": -4.0 * hema + 5.0 + rng.normal(0, 0.05, n_spots),
                "NOISE_1": rng.normal(0, 1.0, n_spots),
                "CONST_GENE": np.ones(n_spots),
            }
        ).to_csv(expr_tsv, sep="\t", index=False)

        corr_dir = self.tmp / "p2_corr"
        proc_c = _run_py(
            MORPH_SCRIPTS / "path_spatial_corr.py",
            "--pathology", str(path_tsv),
            "--expression", str(expr_tsv),
            "--method", "spearman",
            "--output-dir", str(corr_dir),
        )
        self.assertEqual(proc_c.returncode, 0, msg=f"STDOUT:{proc_c.stdout}\nSTDERR:{proc_c.stderr}")
        cdf = pd.read_csv(corr_dir / "pathology_gene_correlations.tsv", sep="\t")
        # n_tiles_matched & x_um must be excluded; CONST_GENE skipped cleanly
        self.assertNotIn("n_tiles_matched", set(cdf["pathology_feature"]))
        self.assertNotIn("CONST_GENE", set(cdf["gene"]))

        mki = cdf[(cdf["pathology_feature"] == "hema_od_mean") & (cdf["gene"] == "MKI67")].iloc[0]
        col1 = cdf[(cdf["pathology_feature"] == "hema_od_mean") & (cdf["gene"] == "COL1A1")].iloc[0]
        self.assertGreater(mki["r"], 0.95)
        self.assertLess(mki["q_value"], 0.001)
        self.assertLess(col1["r"], -0.95)
        self.assertLess(col1["q_value"], 0.001)
        self.assertTrue((corr_dir / "pathology_spatial_corr_heatmap.png").exists())
        self.assertTrue((corr_dir / "pathology_gene_correlations.tsv.phi-artifact.json").exists())

    def test_13_adversarial_morphology_features(self) -> None:
        import numpy as np
        import pandas as pd
        from PIL import Image

        # Build tiles table with 2 real tiles (1 pure-Hematoxylin purple, 1 white) + 1 missing tile
        tdir = self.tmp / "adv_tiles"
        tdir.mkdir(parents=True, exist_ok=True)
        # Pure dark-purple Hematoxylin-like tile (near-zero Eosin) to test he_od_ratio stability
        hema_img = np.full((64, 64, 3), [70, 55, 140], dtype=np.uint8)
        Image.fromarray(hema_img, mode="RGB").save(tdir / "T_HEMA.png")
        white_img = np.full((64, 64, 3), 255, dtype=np.uint8)
        Image.fromarray(white_img, mode="RGB").save(tdir / "T_WHITE.png")

        # Include pre-existing hema_od_mean column to verify re-run does NOT duplicate columns
        tiles_tsv = self.tmp / "adv_tiles.tsv"
        pd.DataFrame(
            [
                {"tile_id": "T_HEMA", "x_um": 0.0, "y_um": 0.0, "hema_od_mean": -999.0},
                {"tile_id": "T_WHITE", "x_um": 64.0, "y_um": 0.0, "hema_od_mean": -999.0},
                {"tile_id": "T_MISSING", "x_um": 128.0, "y_um": 0.0, "hema_od_mean": -999.0},
            ]
        ).to_csv(tiles_tsv, sep="\t", index=False)

        out_dir = self.tmp / "adv_morph_out"
        proc = _run_py(
            MORPH_SCRIPTS / "path_extract_tile_features.py",
            "--tiles", str(tiles_tsv),
            "--tiles-dir", str(tdir),
            "--output-dir", str(out_dir),
        )
        self.assertEqual(proc.returncode, 0, msg=f"STDOUT:{proc.stdout}\nSTDERR:{proc.stderr}")
        payload = json.loads(proc.stdout)
        self.assertEqual(payload["n_tiles_extracted"], 2)
        self.assertEqual(payload["n_tiles_missing"], 1)
        self.assertTrue(len(payload["warnings"]) >= 1)

        # Verify no duplicate hema_od_mean column and he_od_ratio is bounded (not 1e5+)
        mdf = pd.read_csv(out_dir / "tile_morphology_features.tsv", sep="\t")
        self.assertEqual(list(mdf.columns).count("hema_od_mean"), 1)
        self.assertLess(float(mdf.loc[0, "he_od_ratio"]), 200.0)
        self.assertTrue(np.isnan(mdf.loc[2, "hema_od_mean"]))

        # Verify NPZ omits the missing tile and preserves semantic feature_names into path_tile_aggregate
        with np.load(out_dir / "tile_morphology_embeddings.npz", allow_pickle=False) as npz:
            self.assertEqual(list(npz["tile_ids"].tolist()), ["T_HEMA", "T_WHITE"])
            self.assertEqual(npz["embeddings"].shape, (2, 10))
            self.assertIn("hema_od_mean", npz["feature_names"].tolist())
        self.assertTrue((out_dir / "tile_morphology_features.tsv.phi-artifact.json").exists())
        self.assertTrue((out_dir / "morphology_feature_summary.png.phi-artifact.json").exists())
        self.assertEqual(payload["embeddings_npz"], str(out_dir / "tile_morphology_embeddings.npz"))

        # Bridge check: path_tile_aggregate preserves semantic feature_names from NPZ
        spots_tsv = self.tmp / "adv_spots.tsv"
        pd.DataFrame({"spot_id": ["S0"], "x_um": [10.0], "y_um": [0.0]}).to_csv(spots_tsv, sep="\t", index=False)
        agg_out = self.tmp / "adv_agg.tsv"
        proc_agg = _run_py(
            BRIDGE_SCRIPTS / "path_tile_aggregate.py",
            "--tiles", str(out_dir / "tile_morphology_features.tsv"),
            "--spots", str(spots_tsv),
            "--embeddings-npz", str(out_dir / "tile_morphology_embeddings.npz"),
            "--radius-um", "200.0",
            "--output", str(agg_out),
        )
        self.assertEqual(proc_agg.returncode, 0, msg=f"STDOUT:{proc_agg.stdout}\nSTDERR:{proc_agg.stderr}")
        agg_df = pd.read_csv(agg_out, sep="\t")
        self.assertIn("hema_od_mean", agg_df.columns)
        self.assertEqual(int(agg_df.loc[0, "n_tiles_matched"]), 2)

        # Reject NaN threshold
        bad_nan = _run_py(
            MORPH_SCRIPTS / "path_extract_tile_features.py",
            "--tiles", str(tiles_tsv),
            "--tiles-dir", str(tdir),
            "--hematoxylin-threshold", "nan",
            "--output-dir", str(self.tmp / "bad_nan"),
        )
        self.assertNotEqual(bad_nan.returncode, 0)

        # Reject tile_id path traversal
        evil_tsv = self.tmp / "evil_tiles.tsv"
        pd.DataFrame([{"tile_id": "../escape"}]).to_csv(evil_tsv, sep="\t", index=False)
        bad_trav = _run_py(
            MORPH_SCRIPTS / "path_extract_tile_features.py",
            "--tiles", str(evil_tsv),
            "--tiles-dir", str(tdir),
            "--output-dir", str(self.tmp / "bad_trav"),
        )
        self.assertNotEqual(bad_trav.returncode, 0)

        # Container script: fail loudly when non-empty TSV matches 0 tile files
        empty_dir = self.tmp / "empty_tiles_dir"
        empty_dir.mkdir(exist_ok=True)
        bad_zero = _run_py(
            STAIN_FEAT_SCRIPT,
            "--tiles-tsv", str(tiles_tsv),
            "--tiles-dir", str(empty_dir),
            "--slide-id", "SLIDE_ZERO",
            "--out-tsv", str(self.tmp / "z.tsv"),
            "--out-npz", str(self.tmp / "z.npz"),
            "--out-json", str(self.tmp / "z.json"),
        )
        self.assertNotEqual(bad_zero.returncode, 0)

    def test_14_adversarial_spatial_corr(self) -> None:
        import numpy as np
        import pandas as pd

        rng = np.random.default_rng(19)
        n = 20
        # Whitespace around spot IDs + extra coordinate column in expression table
        path_tsv = self.tmp / "corr_adv_path.tsv"
        hema = np.linspace(0.2, 0.8, n)
        pd.DataFrame(
            {
                "spot_id": [f" SPOT_{i:02d} " for i in range(n)],
                "hema_od_mean": hema,
                "eosin_od_mean": rng.normal(0.4, 0.05, n),
            }
        ).to_csv(path_tsv, sep="\t", index=False)

        expr_tsv = self.tmp / "corr_adv_expr.tsv"
        pd.DataFrame(
            {
                "spot_id": [f"SPOT_{i:02d}" for i in range(n)],
                "x_um": np.arange(n, dtype=float) * 10.0,
                "MKI67": 3.0 * hema + rng.normal(0, 0.02, n),
                "EPCAM": -2.0 * hema + 4.0 + rng.normal(0, 0.02, n),
            }
        ).to_csv(expr_tsv, sep="\t", index=False)

        # Duplicate --genes + missing gene + Pearson method -> must deduplicate, warn, and NOT crash pivot
        out_dir = self.tmp / "corr_adv_out"
        proc = _run_py(
            MORPH_SCRIPTS / "path_spatial_corr.py",
            "--pathology", str(path_tsv),
            "--expression", str(expr_tsv),
            "--genes", "MKI67,MKI67,MISSING_GENE,EPCAM",
            "--method", "pearson",
            "--output-dir", str(out_dir),
        )
        self.assertEqual(proc.returncode, 0, msg=f"STDOUT:{proc.stdout}\nSTDERR:{proc.stderr}")
        payload = json.loads(proc.stdout)
        self.assertEqual(payload["n_genes_tested"], 2)
        self.assertEqual(payload["n_pairs_tested"], 4)
        self.assertIn("MISSING_GENE", " ".join(payload["warnings"]))
        self.assertTrue((out_dir / "pathology_spatial_corr_heatmap.png").exists())

        # Without --genes, x_um in expression table must be excluded automatically
        out_dir2 = self.tmp / "corr_adv_out2"
        proc2 = _run_py(
            MORPH_SCRIPTS / "path_spatial_corr.py",
            "--pathology", str(path_tsv),
            "--expression", str(expr_tsv),
            "--output-dir", str(out_dir2),
        )
        self.assertEqual(proc2.returncode, 0, msg=f"STDOUT:{proc2.stdout}\nSTDERR:{proc2.stderr}")
        cdf2 = pd.read_csv(out_dir2 / "pathology_gene_correlations.tsv", sep="\t")
        self.assertNotIn("x_um", set(cdf2["gene"]))

    def test_15_cohort_aggregator_and_slide_pooling(self) -> None:
        import numpy as np
        import pandas as pd

        # Run tile_wsi + extract_tile_features for 2 synthetic slides, then aggregate via cohort workflow bin script
        cohort_dir = self.tmp / "p3_cohort"
        tiling_jsons: list[str] = []
        feat_jsons: list[str] = []
        feat_tsvs: list[str] = []
        sheet_rows: list[dict[str, str]] = []

        for idx, (sid, pid) in enumerate([("SLIDE_A", "PAT_01"), ("SLIDE_B", "PAT_02")]):
            s_dir = cohort_dir / sid
            t_tsv = s_dir / f"{sid}.tiles.tsv"
            t_json = s_dir / f"{sid}.tiling_summary.json"
            t_png = s_dir / "tiles_png"
            p1 = _run_py(
                TILE_WSI_SCRIPT,
                "--input", str(self.slide_path),
                "--slide-id", sid,
                "--tile-size-px", "128",
                "--mpp", "0.5",
                "--save-tiles-dir", str(t_png),
                "--out-tsv", str(t_tsv),
                "--out-json", str(t_json),
            )
            self.assertEqual(p1.returncode, 0, msg=f"STDOUT:{p1.stdout}\nSTDERR:{p1.stderr}")

            f_tsv = s_dir / f"{sid}.tile_features.tsv"
            f_npz = s_dir / f"{sid}.tile_embeddings.npz"
            f_json = s_dir / f"{sid}.feature_summary.json"
            p2 = _run_py(
                STAIN_FEAT_SCRIPT,
                "--tiles-tsv", str(t_tsv),
                "--tiles-dir", str(t_png),
                "--slide-id", sid,
                "--out-tsv", str(f_tsv),
                "--out-npz", str(f_npz),
                "--out-json", str(f_json),
            )
            self.assertEqual(p2.returncode, 0, msg=f"STDOUT:{p2.stdout}\nSTDERR:{p2.stderr}")
            tiling_jsons.append(str(t_json))
            feat_jsons.append(str(f_json))
            feat_tsvs.append(str(f_tsv))
            sheet_rows.append({"slide_id": sid, "patient_id": pid, "file_path": str(self.slide_path)})

        slidesheet = cohort_dir / "slidesheet.csv"
        pd.DataFrame(sheet_rows).to_csv(slidesheet, index=False)

        out_sum = cohort_dir / "cohort_summary.tsv"
        out_tiles = cohort_dir / "cohort_tile_features.tsv"
        out_man = cohort_dir / "cohort_manifest.json"
        p_agg = _run_py(
            COHORT_AGG_SCRIPT,
            "--tiling-jsons", *tiling_jsons,
            "--feature-jsons", *feat_jsons,
            "--feature-tsvs", *feat_tsvs,
            "--slidesheet", str(slidesheet),
            "--out-summary-tsv", str(out_sum),
            "--out-cohort-tiles-tsv", str(out_tiles),
            "--out-manifest-json", str(out_man),
        )
        self.assertEqual(p_agg.returncode, 0, msg=f"STDOUT:{p_agg.stdout}\nSTDERR:{p_agg.stderr}")
        sum_df = pd.read_csv(out_sum, sep="\t")
        self.assertEqual(len(sum_df), 2)
        self.assertEqual(set(sum_df["patient_id"]), {"PAT_01", "PAT_02"})
        merged_tiles = pd.read_csv(out_tiles, sep="\t")
        self.assertEqual(len(merged_tiles), 16)

        # Now test path_slide_pooling.py across summary_stats and nuclear_weighted modes
        pool_dir = self.tmp / "p3_pool"
        p_pool = _run_py(
            MIL_SCRIPTS / "path_slide_pooling.py",
            "--tiles", str(out_tiles),
            "--pooling", "nuclear_weighted",
            "--min-tiles-per-slide", "5",
            "--output-dir", str(pool_dir),
        )
        self.assertEqual(p_pool.returncode, 0, msg=f"STDOUT:{p_pool.stdout}\nSTDERR:{p_pool.stderr}")
        pdf = pd.read_csv(pool_dir / "slide_level_features.tsv", sep="\t")
        self.assertEqual(len(pdf), 2)
        self.assertIn("hema_od_mean__wmean", pdf.columns)
        self.assertTrue((pool_dir / "cohort_slide_pooling_qc.png").exists())
        self.assertTrue((pool_dir / "slide_level_features.tsv.phi-artifact.json").exists())

    def test_16_cohort_mil_patient_leakage_guard_and_attention_mil(self) -> None:
        import numpy as np
        import pandas as pd

        rng = np.random.default_rng(123)
        # 12 patients (6 pos, 6 neg), 2 slides per patient (24 slides total), 10 tiles per slide
        # Strong signal in hema_od_mean + nuclear_area_frac for positive patients
        label_rows: list[dict[str, object]] = []
        tile_rows: list[dict[str, object]] = []
        for p_idx in range(12):
            pid = f"PAT_{p_idx:02d}"
            y_val = 1 if p_idx >= 6 else 0
            for s_rep in range(2):
                sid = f"{pid}_S{s_rep}"
                label_rows.append({"slide_id": sid, "patient_id": pid, "subtype": y_val, "score": float(y_val * 2.0 + rng.normal(0, 0.2))})
                for t_idx in range(10):
                    # In positive slides, 3 "tumor" tiles carry high nuclear signal; remaining 7 are normal stroma
                    is_key = (y_val == 1) and (t_idx < 3)
                    hema = (0.75 if is_key else 0.25) + float(rng.normal(0, 0.04))
                    nuc = (0.65 if is_key else 0.15) + float(rng.normal(0, 0.04))
                    eosin = 0.40 + float(rng.normal(0, 0.05))
                    tile_rows.append(
                        {
                            "slide_id": sid,
                            "tile_id": f"{sid}_T{t_idx}",
                            "hema_od_mean": hema,
                            "nuclear_area_frac": nuc,
                            "eosin_od_mean": eosin,
                            "gray_entropy": 3.5 + float(rng.normal(0, 0.3)),
                        }
                    )

        labels_tsv = self.tmp / "mil_labels.tsv"
        tiles_tsv = self.tmp / "mil_tiles.tsv"
        pd.DataFrame(label_rows).to_csv(labels_tsv, sep="\t", index=False)
        pd.DataFrame(tile_rows).to_csv(tiles_tsv, sep="\t", index=False)

        # 1. Slide pooling + pooled_linear binary CV
        pool_dir = self.tmp / "mil_pool"
        p_pool = _run_py(
            MIL_SCRIPTS / "path_slide_pooling.py",
            "--tiles", str(tiles_tsv),
            "--pooling", "summary_stats",
            "--min-tiles-per-slide", "5",
            "--output-dir", str(pool_dir),
        )
        self.assertEqual(p_pool.returncode, 0, msg=f"STDOUT:{p_pool.stdout}\nSTDERR:{p_pool.stderr}")

        lin_dir = self.tmp / "mil_linear"
        p_lin = _run_py(
            MIL_SCRIPTS / "path_cohort_mil.py",
            "--slide-features", str(pool_dir / "slide_level_features.tsv"),
            "--labels", str(labels_tsv),
            "--target-col", "subtype",
            "--patient-col", "patient_id",
            "--mode", "pooled_linear",
            "--n-splits", "3",
            "--n-permutations", "50",
            "--output-dir", str(lin_dir),
        )
        self.assertEqual(p_lin.returncode, 0, msg=f"STDOUT:{p_lin.stdout}\nSTDERR:{p_lin.stderr}")
        lin_out = json.loads(p_lin.stdout)
        self.assertTrue(lin_out["patient_leakage_verified"])
        self.assertGreater(lin_out["metrics"]["oof_auroc"], 0.90)
        self.assertLess(lin_out["metrics"]["permutation_p_value"], 0.10)
        self.assertTrue((lin_dir / "mil_cv_performance.png").exists())

        # Verify strictly zero patient overlap across folds in emitted predictions
        pred_df = pd.read_csv(lin_dir / "mil_cv_predictions.tsv", sep="\t")
        for pid, grp in pred_df.groupby("patient_id"):
            self.assertEqual(grp["fold"].nunique(), 1, msg=f"Patient {pid} leaked across folds!")

        # 2. attention_mil mode on tile-level bags -> high AUROC + per-tile attention export
        attn_dir = self.tmp / "mil_attn"
        p_attn = _run_py(
            MIL_SCRIPTS / "path_cohort_mil.py",
            "--tile-features", str(tiles_tsv),
            "--labels", str(labels_tsv),
            "--target-col", "subtype",
            "--patient-col", "patient_id",
            "--mode", "attention_mil",
            "--n-splits", "3",
            "--attention-dim", "6",
            "--output-dir", str(attn_dir),
        )
        self.assertEqual(p_attn.returncode, 0, msg=f"STDOUT:{p_attn.stdout}\nSTDERR:{p_attn.stderr}")
        attn_out = json.loads(p_attn.stdout)
        self.assertGreater(attn_out["metrics"]["oof_auroc"], 0.85)
        attn_df = pd.read_csv(attn_dir / "mil_tile_attention.tsv", sep="\t")
        self.assertEqual(len(attn_df), 240)

        # 3. Missing patient_id rejected cleanly unless --allow-slide-as-patient is passed
        no_pat_labels = self.tmp / "mil_labels_nopat.tsv"
        pd.DataFrame(label_rows).drop(columns=["patient_id"]).to_csv(no_pat_labels, sep="\t", index=False)
        bad_leak = _run_py(
            MIL_SCRIPTS / "path_cohort_mil.py",
            "--slide-features", str(pool_dir / "slide_level_features.tsv"),
            "--labels", str(no_pat_labels),
            "--target-col", "subtype",
            "--output-dir", str(self.tmp / "mil_bad_leak"),
        )
        self.assertNotEqual(bad_leak.returncode, 0)

    def test_17_adversarial_phase3_cohort_and_mil(self) -> None:
        import numpy as np
        import pandas as pd

        # 1. Cohort aggregator: strips PHI columns (PatientName, MRN) & preserves dotted slide_id
        adv_c = self.tmp / "p3_adv_cohort"
        adv_c.mkdir(parents=True, exist_ok=True)
        dotted_sid = "TCGA-05-4244.01Z"
        t_json = adv_c / f"{dotted_sid}.tiling_summary.json"
        f_json = adv_c / f"{dotted_sid}.feature_summary.json"
        f_tsv = adv_c / f"{dotted_sid}.tile_features.tsv"
        t_json.write_text(json.dumps({"n_tiles_emitted": 6, "level": 0, "mpp_used": 0.5}), encoding="utf-8")
        f_json.write_text(json.dumps({"n_tiles_extracted": 6, "n_tiles_missing": 0}), encoding="utf-8")
        pd.DataFrame(
            {
                "tile_id": [f"T{i}" for i in range(6)],
                "hema_od_mean": [0.4 + 0.01 * i for i in range(6)],
                "PatientName": ["DOE^JOHN"] * 6,
            }
        ).to_csv(f_tsv, sep="\t", index=False)
        sheet = adv_c / "slidesheet.csv"
        pd.DataFrame(
            [{"slide_id": dotted_sid, "patient_id": "PAT_DOT", "file_path": "/tmp/a.svs", "MRN": "123456"}]
        ).to_csv(sheet, index=False)

        out_sum = adv_c / "cohort_summary.tsv"
        out_tiles = adv_c / "cohort_tile_features.tsv"
        out_man = adv_c / "cohort_manifest.json"
        p_agg = _run_py(
            COHORT_AGG_SCRIPT,
            "--tiling-jsons", str(t_json),
            "--feature-jsons", str(f_json),
            "--feature-tsvs", str(f_tsv),
            "--slidesheet", str(sheet),
            "--out-summary-tsv", str(out_sum),
            "--out-cohort-tiles-tsv", str(out_tiles),
            "--out-manifest-json", str(out_man),
        )
        self.assertEqual(p_agg.returncode, 0, msg=f"STDOUT:{p_agg.stdout}\nSTDERR:{p_agg.stderr}")
        sum_df = pd.read_csv(out_sum, sep="\t")
        self.assertEqual(sum_df.loc[0, "slide_id"], dotted_sid)
        self.assertNotIn("MRN", sum_df.columns)
        tiles_df = pd.read_csv(out_tiles, sep="\t")
        self.assertEqual(tiles_df.loc[0, "slide_id"], dotted_sid)
        self.assertNotIn("PatientName", tiles_df.columns)
        man = json.loads(out_man.read_text(encoding="utf-8"))
        self.assertIn("MRN", man["phi_columns_dropped"])
        self.assertIn("PatientName", man["phi_columns_dropped"])

        # 2. path_slide_pooling: reject duplicate column names & duplicate NPZ slide_id; test embeddings-dir pooling
        dup_col_tsv = adv_c / "dup_col.tsv"
        dup_col_tsv.write_text("slide_id\thema\thema\nS1\t0.5\t0.6\n", encoding="utf-8")
        p_dup_col = _run_py(
            MIL_SCRIPTS / "path_slide_pooling.py",
            "--tiles", str(dup_col_tsv),
            "--output-dir", str(adv_c / "pool_dup_col"),
        )
        self.assertNotEqual(p_dup_col.returncode, 0)

        emb_dir = adv_c / "embs_ok"
        emb_dir.mkdir(exist_ok=True)
        np.savez(
            emb_dir / "SLIDE_1.tile_embeddings.npz",
            tile_ids=np.array([f"t{i}" for i in range(6)]),
            embeddings=np.ones((6, 3), dtype=np.float32) * 2.0,
            feature_names=np.array(["f0", "f1", "f2"]),
        )
        p_emb = _run_py(
            MIL_SCRIPTS / "path_slide_pooling.py",
            "--embeddings-dir", str(emb_dir),
            "--min-tiles-per-slide", "5",
            "--output-dir", str(adv_c / "pool_emb_ok"),
        )
        self.assertEqual(p_emb.returncode, 0, msg=f"STDOUT:{p_emb.stdout}\nSTDERR:{p_emb.stderr}")
        emb_df = pd.read_csv(adv_c / "pool_emb_ok" / "slide_level_features.tsv", sep="\t")
        self.assertEqual(len(emb_df), 1)
        self.assertIn("f0__mean", emb_df.columns)

        emb_dup = adv_c / "embs_dup"
        emb_dup.mkdir(exist_ok=True)
        np.savez(emb_dup / "S1.tile_embeddings.npz", embeddings=np.ones((6, 2), dtype=np.float32))
        np.savez(emb_dup / "S1.embeddings.npz", embeddings=np.ones((6, 2), dtype=np.float32))
        p_emb_dup = _run_py(
            MIL_SCRIPTS / "path_slide_pooling.py",
            "--embeddings-dir", str(emb_dup),
            "--output-dir", str(adv_c / "pool_emb_dup"),
        )
        self.assertNotEqual(p_emb_dup.returncode, 0)

        # 3. path_cohort_mil: continuous regression (pooled_linear + attention_mil) with permutation test,
        #    all-NaN feature column resilience, colliding target_col + PHI column in features, and mutual exclusion guard
        rng = np.random.default_rng(77)
        reg_labels: list[dict[str, object]] = []
        reg_slides: list[dict[str, object]] = []
        reg_tiles: list[dict[str, object]] = []
        for p_idx in range(12):
            pid = f"RPAT_{p_idx:02d}"
            base_signal = float(p_idx) / 11.0
            for s_rep in range(2):
                sid = f"{pid}_S{s_rep}"
                y_val = 5.0 * base_signal + float(rng.normal(0, 0.15))
                reg_labels.append({"slide_id": sid, "patient_id": pid, "ki67_score": y_val})
                reg_slides.append(
                    {
                        "slide_id": sid,
                        "ki67_score": -999.0,  # colliding column name in features must not crash merge
                        "MRN": 900000 + p_idx,  # numeric PHI column must be stripped
                        "hema_mean": base_signal + float(rng.normal(0, 0.03)),
                        "all_nan_col": np.nan,
                        "noise_col": float(rng.normal(0, 1.0)),
                    }
                )
                for t_idx in range(6):
                    reg_tiles.append(
                        {
                            "slide_id": sid,
                            "tile_id": f"{sid}_T{t_idx}",
                            "hema_od_mean": base_signal + float(rng.normal(0, 0.05)),
                            "all_nan_col": np.nan,
                            "noise_col": float(rng.normal(0, 0.5)),
                        }
                    )

        rl_tsv = adv_c / "reg_labels.tsv"
        rs_tsv = adv_c / "reg_slides.tsv"
        rt_tsv = adv_c / "reg_tiles.tsv"
        pd.DataFrame(reg_labels).to_csv(rl_tsv, sep="\t", index=False)
        pd.DataFrame(reg_slides).to_csv(rs_tsv, sep="\t", index=False)
        pd.DataFrame(reg_tiles).to_csv(rt_tsv, sep="\t", index=False)

        # Mutual exclusion guard when both --slide-features and --tile-features are passed
        p_both = _run_py(
            MIL_SCRIPTS / "path_cohort_mil.py",
            "--slide-features", str(rs_tsv),
            "--tile-features", str(rt_tsv),
            "--labels", str(rl_tsv),
            "--target-col", "ki67_score",
            "--output-dir", str(adv_c / "mil_both"),
        )
        self.assertNotEqual(p_both.returncode, 0)

        # Regression pooled_linear + permutation test + all-NaN column + PHI stripping
        p_reg_lin = _run_py(
            MIL_SCRIPTS / "path_cohort_mil.py",
            "--slide-features", str(rs_tsv),
            "--labels", str(rl_tsv),
            "--target-col", "ki67_score",
            "--mode", "pooled_linear",
            "--n-splits", "3",
            "--n-permutations", "50",
            "--output-dir", str(adv_c / "mil_reg_lin"),
        )
        self.assertEqual(p_reg_lin.returncode, 0, msg=f"STDOUT:{p_reg_lin.stdout}\nSTDERR:{p_reg_lin.stderr}")
        reg_lin_out = json.loads(p_reg_lin.stdout)
        self.assertEqual(reg_lin_out["task"], "regression")
        self.assertGreater(reg_lin_out["metrics"]["oof_r2"], 0.80)
        self.assertLess(reg_lin_out["metrics"]["permutation_p_value"], 0.10)
        imp_reg = pd.read_csv(adv_c / "mil_reg_lin" / "mil_feature_importance.tsv", sep="\t")
        self.assertNotIn("MRN", set(imp_reg["feature"]))

        # Regression attention_mil + all-NaN column
        p_reg_attn = _run_py(
            MIL_SCRIPTS / "path_cohort_mil.py",
            "--tile-features", str(rt_tsv),
            "--labels", str(rl_tsv),
            "--target-col", "ki67_score",
            "--mode", "attention_mil",
            "--n-splits", "3",
            "--attention-dim", "4",
            "--output-dir", str(adv_c / "mil_reg_attn"),
        )
        self.assertEqual(p_reg_attn.returncode, 0, msg=f"STDOUT:{p_reg_attn.stdout}\nSTDERR:{p_reg_attn.stderr}")
        reg_attn_out = json.loads(p_reg_attn.stdout)
        self.assertEqual(reg_attn_out["task"], "regression")
        self.assertGreater(reg_attn_out["metrics"]["oof_r2"], 0.70)


if __name__ == "__main__":
    unittest.main(verbosity=2)
