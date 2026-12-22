#!/usr/bin/env python3
"""Contract, packaging & downstream R handoff tests for vendored nf-core/metaboigniter v2.1.0."""
from __future__ import annotations

import json
import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MB_DIR = ROOT / "resources/wrappers/workflows/nf-core/metaboigniter"
WRAPPER_DIR = MB_DIR / "wrapper"
MB_INSPECT = ROOT / "resources/plugins/metabolomics/skills/metabolomics-preprocess/scripts/mb_inspect.R"


def _has_r_mb_deps() -> bool:
    if shutil.which("Rscript") is None:
        return False
    proc = subprocess.run(
        ["Rscript", "-e", "quit(status = if (requireNamespace('jsonlite', quietly=TRUE) && requireNamespace('data.table', quietly=TRUE)) 0 else 1)"],
        capture_output=True,
        text=True,
    )
    return proc.returncode == 0


HAS_R_MB = _has_r_mb_deps()


class TestMetaboigniterWrapper(unittest.TestCase):
    def test_wrapper_files_and_mirrored_project_dir_assets(self) -> None:
        for rel in (
            "wrapper/wrapper.yaml",
            "wrapper/main.nf",
            "wrapper/nextflow.config",
            "wrapper/params.json",
            "wrapper/dag.mmd",
            "wrapper/nextflow_schema.json",
            "wrapper/assets/schema_input.json",
            "wrapper/assets/multiqc_config.yml",
            "wrapper/assets/m2query_model_positive.csv",
            "wrapper/assets/m2query_model_negative.csv",
            "wrapper/bin/cleanup.py",
            "wrapper/bin/gapfill_consensus.py",
            "wrapper/bin/requantification_qc.py",
            "wrapper/bin/conc_tsv.py",
        ):
            self.assertTrue((MB_DIR / rel).is_file(), f"Missing expected file: {rel}")

        main_nf = (WRAPPER_DIR / "main.nf").read_text(encoding="utf-8")
        self.assertIn("from '../workflows/metaboigniter'", main_nf)
        self.assertNotIn("from './", main_nf)

    def test_all_bin_python_scripts_use_python3_shebang_and_executable_mode(self) -> None:
        for sub in ("bin", "wrapper/bin"):
            bdir = MB_DIR / sub
            py_files = sorted(bdir.glob("*.py"))
            self.assertGreaterEqual(len(py_files), 15)
            for p in py_files:
                first_line = p.read_text(encoding="utf-8").splitlines()[0]
                self.assertEqual(first_line, "#!/usr/bin/env python3", f"Expected python3 shebang in {sub}/{p.name}")
                self.assertTrue(os.access(p, os.X_OK), f"Expected executable bit (+x) on {sub}/{p.name}")

    def test_wrapper_yaml_contract_and_outputs(self) -> None:
        wy = (WRAPPER_DIR / "wrapper.yaml").read_text(encoding="utf-8")
        self.assertIn("id: nf-core/workflows/metaboigniter", wy)
        self.assertIn("name: nf-core/metaboigniter", wy)
        for token in (
            'glob: "TABLE_OUTPUT/output_*.tsv"',
            'glob: "quantification/*/*.featureXML"',
            'glob: "linker/output/*.consensusXML"',
            'glob: "multiqc/multiqc_report.html"',
        ):
            self.assertIn(token, wy)

        params = json.loads((WRAPPER_DIR / "params.json").read_text(encoding="utf-8"))
        self.assertEqual(params["polarity"], "positive")
        self.assertTrue(params["skip_centroiding"])

    @unittest.skipUnless(HAS_R_MB, "Rscript with jsonlite and data.table required for mb_inspect.R E2E test")
    def test_mb_inspect_native_metaboigniter_table_output_handoff(self) -> None:
        """Verify mb_inspect.R natively parses metaboigniter TABLE_OUTPUT/output_quantification_*.tsv."""
        with tempfile.TemporaryDirectory() as tmp:
            tsv = Path(tmp) / "output_quantification_consensus.tsv"
            tsv.write_text(
                "id\tRT\tmz\tcharge\tquality\tadduct\tfeature_ids\tCTRL_1.mzML\tCTRL_2.mzML\tQC_1.mzML\n"
                "1001\t145.2\t205.0972\t1\t0.92\t[M+H]+\t[11, 12, 13]\t120500.5\t118900.2\t119800.0\n"
                "1002\t312.8\t412.2314\t1\t0.85\t[M+Na]+\t[21, 22, 23]\t84200.0\t79100.3\t81500.7\n",
                encoding="utf-8",
            )
            meta = Path(tmp) / "samples.tsv"
            meta.write_text(
                "sample\tgroup\n"
                "CTRL_1\tcontrol\n"
                "CTRL_2\tcontrol\n"
                "QC_1\tQC\n",
                encoding="utf-8",
            )
            proc = subprocess.run(
                ["Rscript", str(MB_INSPECT), "--feature_table", str(tsv), "--metadata", str(meta), "--group_col", "group"],
                capture_output=True,
                text=True,
                check=True,
            )
            payload = json.loads(proc.stdout)
            ft = payload["feature_table"]
            self.assertEqual(ft["detected_format"], "metaboigniter")
            self.assertEqual(ft["n_features"], 2)
            # quality and feature_ids must NOT be misclassified as sample columns!
            self.assertEqual(ft["n_samples"], 3)
            self.assertEqual(ft["rt_unit"], "seconds")
            self.assertEqual(ft["n_qc_samples"], 1)
            self.assertEqual(ft["metadata_alignment"]["n_matched"], 3)


if __name__ == "__main__":
    unittest.main()
