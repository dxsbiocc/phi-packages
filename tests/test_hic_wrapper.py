#!/usr/bin/env python3
"""Contract & packaging verification tests for vendored nf-core/hic v3.0.0."""
from __future__ import annotations

import json
import os
import stat
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
HIC_DIR = ROOT / "resources/wrappers/workflows/nf-core/hic"
WRAPPER_DIR = HIC_DIR / "wrapper"


class TestHicWrapper(unittest.TestCase):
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
            "wrapper/bin/digest_genome.py",
            "wrapper/bin/cutsite_trimming.py",
            "wrapper/bin/hicpro_merge_validpairs.sh",
            "subworkflows/local/pairtools/main.nf",
        ):
            self.assertTrue((HIC_DIR / rel).is_file(), f"Missing expected file: {rel}")

        # Verify executable bit on mirrored bin scripts
        for script in ("digest_genome.py", "cutsite_trimming.py", "hicpro_merge_validpairs.sh"):
            mode = os.stat(WRAPPER_DIR / "bin" / script).st_mode
            self.assertTrue(bool(mode & stat.S_IXUSR), f"{script} must be executable")

        # Verify relative includes rewritten from ./ to ../
        main_nf = (WRAPPER_DIR / "main.nf").read_text(encoding="utf-8")
        self.assertIn("from '../workflows/hic'", main_nf)
        self.assertNotIn("from './", main_nf)

        # Verify upstream pairtools SAMTOOLS_INDEX.out.index fix
        pt_nf = (HIC_DIR / "subworkflows/local/pairtools/main.nf").read_text(encoding="utf-8")
        self.assertIn("SAMTOOLS_INDEX.out.index", pt_nf)
        self.assertNotIn("SAMTOOLS_INDEX.out.bai", pt_nf)

        # Verify upstream compartments CALDER2.out.versions fix & ch_comp.mix
        comp_nf = (HIC_DIR / "subworkflows/local/compartments/main.nf").read_text(encoding="utf-8")
        self.assertNotIn("CALDER2.out.versions", comp_nf)
        self.assertIn("ch_comp = ch_comp.mix(CALDER2.out.output_folder)", comp_nf)

    def test_wrapper_yaml_schema_enums_and_outputs(self) -> None:
        wy = (WRAPPER_DIR / "wrapper.yaml").read_text(encoding="utf-8")
        self.assertIn("id: nf-core/workflows/hic", wy)
        self.assertIn("name: nf-core/hic", wy)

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
            "- hicpro",
            "- pairtools",
            "- hindiii",
            "- mboi",
            "- dpnii",
            "- arima",
            "- arimaV2",
            "path: ${outdir}/contact_maps/cool",
            "path: ${outdir}/hicpro/valid_pairs",
            "path: ${outdir}/pairtools",
            "path: ${outdir}/compartments",
            "path: ${outdir}/tads",
            "path: ${outdir}/loops",
            "path: ${outdir}/multiqc/multiqc_report.html",
        ):
            self.assertIn(token, wy)

        # params.json valid JSON
        params = json.loads((WRAPPER_DIR / "params.json").read_text(encoding="utf-8"))
        self.assertEqual(params["processing"], "hicpro")
        self.assertEqual(params["digestion"], "dpnii")


if __name__ == "__main__":
    unittest.main()
