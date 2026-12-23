#!/usr/bin/env python3
"""Contract & packaging verification tests for vendored nf-core/nanoseq v3.1.0."""
from __future__ import annotations

import json
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
NANO_DIR = ROOT / "resources/wrappers/workflows/nf-core/nanoseq"
WRAPPER_DIR = NANO_DIR / "wrapper"


class TestNanoseqWrapper(unittest.TestCase):
    def test_wrapper_files_and_mirrored_project_dir_assets(self) -> None:
        for rel in (
            "wrapper/wrapper.yaml",
            "wrapper/main.nf",
            "wrapper/nextflow.config",
            "wrapper/params.json",
            "wrapper/dag.mmd",
            "wrapper/nextflow_schema.json",
            "wrapper/assets/multiqc_config.yml",
            "wrapper/bin/check_samplesheet.py",
            "wrapper/lib/WorkflowMain.groovy",
            "wrapper/lib/WorkflowNanoseq.groovy",
            "conf/igenomes_ignored.config",
            "conf/modules.config",
        ):
            self.assertTrue((NANO_DIR / rel).is_file(), f"Missing expected file: {rel}")

        main_nf = (WRAPPER_DIR / "main.nf").read_text(encoding="utf-8")
        self.assertIn("from '../workflows/nanoseq'", main_nf)
        self.assertNotIn("from './", main_nf)

        # Verify Nextflow 26 strict-parser compatibility fixes
        nf_cfg = (NANO_DIR / "nextflow.config").read_text(encoding="utf-8")
        self.assertNotIn("def check_max(", nf_cfg)
        self.assertIn("conf/igenomes_ignored.config", nf_cfg)
        self.assertIn("trace_report_suffix", nf_cfg)

        mod_cfg = (NANO_DIR / "conf/modules.config").read_text(encoding="utf-8")
        self.assertIn("${params.quantification_method}/deseq2", mod_cfg)
        self.assertIn("${params.aligner}", mod_cfg)

    def test_wrapper_yaml_contract_and_outputs(self) -> None:
        wy = (WRAPPER_DIR / "wrapper.yaml").read_text(encoding="utf-8")
        self.assertIn("id: nf-core/workflows/nanoseq", wy)
        self.assertIn("name: nf-core/nanoseq", wy)

        for line in wy.splitlines():
            if line.startswith("summary:"):
                self.assertLessEqual(len(line.split(":", 1)[1].strip()), 300)
                break
        else:
            self.fail("wrapper.yaml missing summary line")

        for token in (
            "path: ${outdir}/minimap2",
            "path: ${outdir}/variant_calling",
            "path: ${outdir}/bambu",
            "path: ${outdir}/stringtie2",
            "path: ${outdir}/jaffal",
            "path: ${outdir}/rna_modifications",
            "path: ${outdir}/multiqc",
        ):
            self.assertIn(token, wy)

        params = json.loads((WRAPPER_DIR / "params.json").read_text(encoding="utf-8"))
        self.assertEqual(params["protocol"], "cDNA")
        self.assertEqual(params["aligner"], "minimap2")
        self.assertEqual(params["quantification_method"], "bambu")

    def test_bin_shebangs_and_cli_boolean_coercion(self) -> None:
        import os

        for rel in (
            "bin/check_samplesheet.py",
            "bin/create_yml.py",
            "wrapper/bin/check_samplesheet.py",
            "wrapper/bin/create_yml.py",
        ):
            p = NANO_DIR / rel
            first_line = p.read_text(encoding="utf-8").splitlines()[0]
            self.assertEqual(first_line, "#!/usr/bin/env python3", f"Expected python3 shebang in {rel}")
            self.assertTrue(os.access(p, os.X_OK), f"Expected executable bit (+x) on {rel}")

        for rel in ("lib/NfcoreSchema.groovy", "wrapper/lib/NfcoreSchema.groovy"):
            groovy = (NANO_DIR / rel).read_text(encoding="utf-8")
            self.assertIn("boolParams", groovy)
            self.assertIn("cleanParameters(params, boolParams)", groovy)


if __name__ == "__main__":
    unittest.main()
