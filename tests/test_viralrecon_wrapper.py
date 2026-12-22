#!/usr/bin/env python3
"""Contract, Nextflow 26 compatibility, and metagenomics routing tests for nf-core/viralrecon v3.0.0."""
from __future__ import annotations

import json
import stat
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PKG = ROOT / "resources/wrappers/workflows/nf-core/viralrecon"
WRAPPER = PKG / "wrapper"
MG_AGENT = ROOT / "resources/plugins/metagenomics/agents/Metagenomics.md"
MG_SKILL = ROOT / "resources/plugins/metagenomics/skills/metagenomics-workflow/SKILL.md"


class TestViralreconWrapper(unittest.TestCase):
    def test_vendored_layout_and_wrapper_mirrors(self) -> None:
        self.assertTrue((PKG / "main.nf").is_file())
        self.assertTrue((PKG / "nextflow.config").is_file())
        self.assertTrue((PKG / "workflows/viralrecon.nf").is_file())
        for rel in (
            "wrapper.yaml",
            "params.json",
            "nextflow.config",
            "main.nf",
            "dag.mmd",
            "nextflow_schema.json",
            "assets/schema_input.json",
            "assets/multiqc_config_illumina.yml",
            "assets/multiqc_config_nanopore.yml",
            "assets/methods_description_template.yml",
            "assets/headers/blast_outfmt6_header.txt",
            "assets/headers/blast_filtered_outfmt6_header.txt",
            "assets/headers/ivar_variants_header_mqc.txt",
            "lib/WorkflowCommons.groovy",
            "lib/WorkflowIllumina.groovy",
            "lib/WorkflowNanopore.groovy",
        ):
            self.assertTrue((WRAPPER / rel).exists(), f"Missing mirrored wrapper file: {rel}")

        wrapper_main = (WRAPPER / "main.nf").read_text(encoding="utf-8")
        self.assertIn("from '../workflows/viralrecon'", wrapper_main)
        self.assertIn("from '../subworkflows/local/utils_nfcore_viralrecon_pipeline'", wrapper_main)

    def test_no_legacy_check_max_and_no_pycache(self) -> None:
        for cfg in PKG.rglob("*.config"):
            txt = cfg.read_text(encoding="utf-8", errors="ignore")
            self.assertNotIn("def check_max", txt, f"Legacy def check_max in {cfg}")
            self.assertNotIn("check_max(", txt, f"Legacy check_max() call in {cfg}")

        self.assertEqual(list(PKG.rglob("__pycache__")), [], "Found stray __pycache__ in vendored package")

    def test_bin_scripts_python3_shebang_and_executable_bits(self) -> None:
        for bdir in (PKG / "bin", WRAPPER / "bin"):
            scripts = [p for p in bdir.iterdir() if p.is_file()]
            self.assertEqual(len(scripts), 8)
            for script in scripts:
                mode = script.stat().st_mode
                self.assertTrue(bool(mode & stat.S_IXUSR), f"Missing +x on {script}")
                first_line = script.read_text(encoding="utf-8").splitlines()[0]
                if script.suffix == ".py":
                    self.assertEqual(first_line, "#!/usr/bin/env python3", f"Expected python3 shebang in {script}")
                elif script.suffix == ".r":
                    self.assertEqual(first_line, "#!/usr/bin/env Rscript", f"Expected Rscript shebang in {script}")

    def test_wrapper_yaml_and_params_json_contract(self) -> None:
        yaml_txt = (WRAPPER / "wrapper.yaml").read_text(encoding="utf-8")
        self.assertIn("id: nf-core/workflows/viralrecon", yaml_txt)
        for expected in (
            "platform:",
            "protocol:",
            "variant_caller:",
            "consensus_caller:",
            "spades_mode:",
            "skip_freyja:",
            "skip_pangolin:",
            "skip_nextclade:",
            "artic_minion_model:",
            "{variants/bowtie2,artic_minion}/*.bam",
            "{variants/ivar,variants/bcftools,artic_minion}/*.vcf.gz",
            "{variants/*/consensus/*,artic_minion}/*.{fa,fasta}",
            "multiqc/multiqc_report.html",
        ):
            self.assertIn(expected, yaml_txt)

        params = json.loads((WRAPPER / "params.json").read_text(encoding="utf-8"))
        self.assertEqual(params["platform"], "illumina")
        self.assertEqual(params["protocol"], "amplicon")
        self.assertIsNone(params["primer_set"])
        self.assertIsNone(params["primer_set_version"])
        self.assertEqual(params["variant_caller"], "ivar")
        self.assertEqual(params["consensus_caller"], "bcftools")

    def test_metagenomics_routing_wired(self) -> None:
        self.assertIn("nf-core/workflows/viralrecon", MG_SKILL.read_text(encoding="utf-8"))
        self.assertIn("viralrecon", MG_AGENT.read_text(encoding="utf-8"))

    def test_adversarial_config_and_nanopore_offline_contract(self) -> None:
        nf_cfg = (PKG / "nextflow.config").read_text(encoding="utf-8")
        # Upstream typo ebabled = true must be fixed to enabled = true
        self.assertNotIn("ebabled", nf_cfg)
        self.assertIn("enabled = true", nf_cfg)
        # Every includeConfig 'conf/...' target must exist on disk
        self.assertNotIn("conf/test_full_sispa.config", nf_cfg)

        yaml_txt = (WRAPPER / "wrapper.yaml").read_text(encoding="utf-8")
        # Nanopore runs can supply --fastq_dir without --input, so input must not be unconditionally required
        self.assertRegex(yaml_txt, r"  input:\n(?:    .*\n)*?    required: false\n")
        for expected in (
            "kraken2_db:",
            "artic_minion_model_dir:",
            "nextclade_dataset:",
            "freyja_barcodes:",
            "skip_freyja_boot:",
            "barcode MUST be an integer",
        ):
            self.assertIn(expected, yaml_txt)


if __name__ == "__main__":
    unittest.main()
