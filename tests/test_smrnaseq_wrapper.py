#!/usr/bin/env python3
"""Contract & packaging verification tests for vendored nf-core/smrnaseq v3.0.0."""
from __future__ import annotations

import json
import os
import stat
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SMRNA_DIR = ROOT / "resources/wrappers/workflows/nf-core/smrnaseq"
WRAPPER_DIR = SMRNA_DIR / "wrapper"


class TestSmrnaseqWrapper(unittest.TestCase):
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
            "wrapper/assets/known_adapters.fa",
            "wrapper/assets/tool_citations.yml",
            "wrapper/bin/collapse_mirtop.r",
            "wrapper/bin/edgeR_miRBase.r",
            "wrapper/bin/mirna_ids.r",
            "workflows/smrnaseq.nf",
        ):
            self.assertTrue((SMRNA_DIR / rel).is_file(), f"Missing expected file: {rel}")

        # Verify executable bit on mirrored bin scripts
        for script in ("collapse_mirtop.r", "edgeR_miRBase.r", "mirna_ids.r"):
            mode = os.stat(WRAPPER_DIR / "bin" / script).st_mode
            self.assertTrue(bool(mode & stat.S_IXUSR), f"{script} must be executable")

        # Verify relative includes rewritten from ./ to ../
        main_nf = (WRAPPER_DIR / "main.nf").read_text(encoding="utf-8")
        self.assertIn("from '../workflows/smrnaseq'", main_nf)
        self.assertNotIn("from './", main_nf)

        # Verify wrapper citation_files fallback patch
        wf_nf = (SMRNA_DIR / "workflows/smrnaseq.nf").read_text(encoding="utf-8")
        self.assertIn('files("${projectDir}/../modules/**/meta.yml")', wf_nf)

    def test_wrapper_yaml_schema_enums_and_outputs(self) -> None:
        wy = (WRAPPER_DIR / "wrapper.yaml").read_text(encoding="utf-8")
        self.assertIn("id: nf-core/workflows/smrnaseq", wy)
        self.assertIn("name: nf-core/smrnaseq", wy)

        # Summary length contract (<= 300 chars)
        for line in wy.splitlines():
            if line.startswith("summary:"):
                summary = line.split(":", 1)[1].strip()
                self.assertLessEqual(len(summary), 300)
                break
        else:
            self.fail("wrapper.yaml missing summary line")

        # Schema-verified enums & outputs
        for token in (
            "- umitools",
            "- chelae",
            "- umicollapse",
            "- fgumi",
            "- identity",
            "- adjacency",
            "- edit",
            "path: ${outdir}/mirna_quant",
            "path: ${outdir}/mirna_quant/mirtop",
            "path: ${outdir}/mirna_quant/edger_qc",
            "path: ${outdir}/mirtrace",
            "path: ${outdir}/mirdeep2",
            "path: ${outdir}/multiqc/multiqc_report.html",
        ):
            self.assertIn(token, wy)

        # params.json valid JSON
        params = json.loads((WRAPPER_DIR / "params.json").read_text(encoding="utf-8"))
        self.assertEqual(params["mirtrace_species"], "hsa")
        self.assertTrue(params["trim_fastq"])


if __name__ == "__main__":
    unittest.main()
