#!/usr/bin/env python3
"""Contract & packaging verification tests for vendored nf-core/hlatyping v2.2.0."""
from __future__ import annotations

import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
HLA_DIR = ROOT / "resources/wrappers/workflows/nf-core/hlatyping"
WRAPPER_DIR = HLA_DIR / "wrapper"


class TestHlatypingWrapper(unittest.TestCase):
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
            "wrapper/data/references/hla_reference_dna.fasta",
            "wrapper/data/references/hla_reference_rna.fasta",
            "subworkflows/local/utils_nfcore_hlatyping_pipeline/main.nf",
        ):
            self.assertTrue((HLA_DIR / rel).is_file(), f"Missing expected file: {rel}")

        main_nf = (WRAPPER_DIR / "main.nf").read_text(encoding="utf-8")
        self.assertIn("from '../workflows/hlatyping'", main_nf)
        self.assertNotIn("from './", main_nf)

        # Verify Nextflow 26 strict-parser def declarations in utils
        utils_nf = (HLA_DIR / "subworkflows/local/utils_nfcore_hlatyping_pipeline/main.nf").read_text(encoding="utf-8")
        self.assertIn("def seq_type_ok =", utils_nf)
        self.assertIn("def data_type_ok =", utils_nf)
        self.assertIn("def bam_count_ok =", utils_nf)

    def test_wrapper_yaml_contract_and_outputs(self) -> None:
        wy = (WRAPPER_DIR / "wrapper.yaml").read_text(encoding="utf-8")
        self.assertIn("id: nf-core/workflows/hlatyping", wy)
        self.assertIn("name: nf-core/hlatyping", wy)

        for line in wy.splitlines():
            if line.startswith("summary:"):
                self.assertLessEqual(len(line.split(":", 1)[1].strip()), 300)
                break
        else:
            self.fail("wrapper.yaml missing summary line")

        for token in (
            "path: ${outdir}/optitype",
            "path: ${outdir}/hlahd",
            "path: ${outdir}/yara",
            "path: ${outdir}/multiqc/multiqc_report.html",
        ):
            self.assertIn(token, wy)

        params = json.loads((WRAPPER_DIR / "params.json").read_text(encoding="utf-8"))
        self.assertEqual(params["tools"], "optitype")
        self.assertEqual(params["solver"], "glpk")

    def test_bin_scripts_use_python3_shebang(self) -> None:
        import os

        for rel in (
            "bin/configbuilder",
            "bin/markdown_to_html.py",
            "wrapper/bin/configbuilder",
            "wrapper/bin/markdown_to_html.py",
        ):
            p = HLA_DIR / rel
            first_line = p.read_text(encoding="utf-8").splitlines()[0]
            self.assertEqual(first_line, "#!/usr/bin/env python3", f"Expected python3 shebang in {rel}")
            self.assertTrue(os.access(p, os.X_OK), f"Expected executable bit (+x) on {rel}")


if __name__ == "__main__":
    unittest.main()
