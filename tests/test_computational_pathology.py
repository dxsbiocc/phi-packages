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
TILE_WSI_SCRIPT = REPO_ROOT / "resources" / "wrappers" / "modules" / "local" / "wsi_tiling" / "bin" / "tile_wsi.py"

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


if __name__ == "__main__":
    unittest.main(verbosity=2)
