#!/usr/bin/env python3
"""Contract, Nextflow 26 compatibility, and chromatin-profiling handoff tests for nf-core/cutandrun v3.2.2."""
from __future__ import annotations

import json
import os
import re
import stat
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PKG = ROOT / "resources/wrappers/workflows/nf-core/cutandrun"
WRAPPER = PKG / "wrapper"
CHROMATIN_COMMON = ROOT / "resources/plugins/chromatin-profiling/lib/_common.R"
CHROMATIN_AGENT = ROOT / "resources/plugins/chromatin-profiling/agents/ChromatinProfiling.md"
CHROMATIN_SKILL = ROOT / "resources/plugins/chromatin-profiling/skills/chromatin-workflow/SKILL.md"


class TestCutandrunWrapper(unittest.TestCase):
    def test_vendored_layout_and_wrapper_mirrors(self) -> None:
        self.assertTrue((PKG / "main.nf").is_file())
        self.assertTrue((PKG / "nextflow.config").is_file())
        self.assertTrue((PKG / "workflows/cutandrun.nf").is_file())
        for rel in (
            "wrapper.yaml",
            "params.json",
            "nextflow.config",
            "main.nf",
            "dag.mmd",
            "nextflow_schema.json",
            "assets/schema_input.json",
            "assets/multiqc_config.yml",
            "assets/dummy_file.txt",
            "assets/blacklists/hg38-blacklist.bed",
            "assets/blacklists/mm10-blacklist.bed",
            "lib/WorkflowMain.groovy",
            "lib/WorkflowCutandrun.groovy",
            "lib/NfcoreTemplate.groovy",
            "lib/Utils.groovy",
        ):
            self.assertTrue((WRAPPER / rel).exists(), f"Missing mirrored wrapper file: {rel}")

        wrapper_main = (WRAPPER / "main.nf").read_text(encoding="utf-8")
        self.assertRegex(wrapper_main, r"include\s*\{\s*CUTANDRUN\s*\}\s*from\s*'\.\./workflows/cutandrun'")

    def test_nextflow26_resource_limits_and_no_check_max(self) -> None:
        for cfg in PKG.rglob("*.config"):
            txt = cfg.read_text(encoding="utf-8", errors="ignore")
            self.assertNotIn("def check_max", txt, f"Legacy def check_max in {cfg}")
            self.assertNotIn("check_max(", txt, f"Legacy check_max() call in {cfg}")

        nf_cfg = (PKG / "nextflow.config").read_text(encoding="utf-8")
        self.assertIn("process.resourceLimits", nf_cfg)

        # Ensure conf/resources.config avoids Nextflow-26-illegal top-level if(...) blocks and wraps selectors in process { }
        res_cfg = (PKG / "conf/resources.config").read_text(encoding="utf-8")
        self.assertNotRegex(res_cfg, r"(?m)^[ \t]*if\s*\(")
        self.assertIn("withName: '.*:ALIGN_BOWTIE2:BOWTIE2_ALIGN'", res_cfg)

        # Ensure undefined params.callers bug is fixed in workflows/cutandrun.nf and conf/modules.config
        wf_txt = (PKG / "workflows/cutandrun.nf").read_text(encoding="utf-8")
        mod_cfg = (PKG / "conf/modules.config").read_text(encoding="utf-8")
        self.assertNotIn("params.callers", wf_txt)
        self.assertNotIn("params.callers", mod_cfg)
        self.assertNotIn("Channel.from(", wf_txt)
        self.assertNotIn("Channel.from(", (PKG / "subworkflows/local/prepare_genome.nf").read_text(encoding="utf-8"))

    def test_bin_scripts_python3_shebang_and_executable_bits(self) -> None:
        for bdir in (PKG / "bin", WRAPPER / "bin"):
            scripts = [p for p in bdir.iterdir() if p.is_file()]
            self.assertGreaterEqual(len(scripts), 11)
            for script in scripts:
                mode = script.stat().st_mode
                self.assertTrue(bool(mode & stat.S_IXUSR), f"Missing +x on {script}")
                if script.suffix == ".py":
                    first_line = script.read_text(encoding="utf-8").splitlines()[0]
                    self.assertEqual(first_line, "#!/usr/bin/env python3", f"Expected python3 shebang in {script}")

    def test_wrapper_yaml_and_params_json_contract(self) -> None:
        yaml_txt = (WRAPPER / "wrapper.yaml").read_text(encoding="utf-8")
        self.assertIn("id: nf-core/workflows/cutandrun", yaml_txt)
        for expected in (
            "normalisation_mode:",
            "spikein_genome:",
            "peakcaller:",
            "seacr_stringent:",
            "dump_scale_factors:",
            "03_peak_calling/04_called_peaks/seacr",
            "03_peak_calling/04_called_peaks/macs2",
            "03_peak_calling/05_consensus_peaks",
            "03_peak_calling/03_bed_to_bigwig",
            "04_reporting/multiqc/multiqc_report.html",
        ):
            self.assertIn(expected, yaml_txt)

        params = json.loads((WRAPPER / "params.json").read_text(encoding="utf-8"))
        self.assertEqual(params["normalisation_mode"], "CPM")
        self.assertNotIn("spikein_genome", params)
        self.assertEqual(params["seacr_norm"], "norm")
        self.assertEqual(params["peakcaller"], "seacr")
        self.assertTrue(params["use_control"])
        # wrapper.yaml descriptions must agree with params.json defaults (no stale Spikein/non defaults)
        self.assertIn("default 'CPM'", yaml_txt)
        self.assertIn("default 'norm'", yaml_txt)
        self.assertNotIn("default 'Spikein'", yaml_txt)
        self.assertNotIn("default 'non'", yaml_txt)

    def test_chromatin_profiling_handoff_and_seacr_bed_parser(self) -> None:
        common_r = CHROMATIN_COMMON.read_text(encoding="utf-8")
        self.assertIn(".parse_seacr_or_consensus_bed", common_r)
        self.assertIn("max_signal_region", common_r)
        self.assertIn("replicate_count", common_r)
        # Ensure load_peaks delegates to import_peaks instead of bare rtracklayer::import
        m = re.search(r"load_peaks\s*<-\s*function.*?^\}", common_r, re.DOTALL | re.MULTILINE)
        self.assertIsNotNone(m)
        self.assertIn("import_peaks(p)", m.group(0))
        self.assertNotIn("rtracklayer::import(p)", m.group(0))

        agent_md = CHROMATIN_AGENT.read_text(encoding="utf-8")
        self.assertIn("nf-core/workflows/cutandrun", agent_md)
        self.assertIn("dump_scale_factors", agent_md)
        self.assertNotIn("local/workflows/cutandrun", agent_md)

        skill_md = CHROMATIN_SKILL.read_text(encoding="utf-8")
        self.assertIn("nf-core/workflows/cutandrun", skill_md)
        self.assertNotIn("local/workflows/cutandrun", skill_md)
        self.assertNotIn("nf-validation", skill_md)

        motif_r = (
            ROOT / "resources/plugins/chromatin-profiling/skills/chromatin-regulatory/scripts/chip_motif.R"
        ).read_text(encoding="utf-8")
        self.assertIn("import_peaks(data_path)", motif_r)
        self.assertIn("import_peaks(background_peaks_path)", motif_r)
        self.assertNotIn("rtracklayer::import(", motif_r)

    def test_adversarial_bed_track_empty_and_headerless_scale_factors(self) -> None:
        common_r = CHROMATIN_COMMON.read_text(encoding="utf-8")
        self.assertIn("text = data_lines", common_r)
        self.assertIn("empty BED file (0 peaks)", common_r)

        spikein_r = (
            ROOT / "resources/plugins/chromatin-profiling/skills/chromatin-diff-annotation/scripts/chip_spikein_diff.R"
        ).read_text(encoding="utf-8")
        self.assertIn("read_metadata_safe", spikein_r)
        self.assertIn("headerless 3-column nf-core/cutandrun scale-factors", spikein_r)
        self.assertIn('spikein_col <- "scale_factor"', spikein_r)
        # Metadata must be intersected with counted samples before inferring control/case levels
        # so IgG rows in nf-core/cutandrun scale-factors.csv cannot hijack auto-level selection.
        self.assertLess(
            spikein_r.index("shared_all <- intersect("),
            spikein_r.index("levels_avail <- sort(unique("),
        )

    def test_runtime_stage_switches_and_seacr_threshold_non_norm(self) -> None:
        wf_txt = (PKG / "workflows" / "cutandrun.nf").read_text(encoding="utf-8")
        # Stage switches must be evaluated at workflow runtime (not frozen in flowswitch.config)
        self.assertIn("def run_peak_calling", wf_txt)
        self.assertIn("def run_remove_linear_dups", wf_txt)
        self.assertNotRegex(wf_txt, r"\bif\s*\(\s*params\.run_")

        seacr_txt = (PKG / "modules" / "nf-core" / "seacr" / "callpeak" / "main.nf").read_text(encoding="utf-8")
        # Numeric threshold mode (no control or 0-byte control) must coerce norm -> non for SEACR_1.3.sh
        self.assertIn("def fallback_args = args.replaceAll(/\\bnorm\\b/, 'non')", seacr_txt)
        self.assertIn("def effective_args = ctrlbedgraph ? args : fallback_args", seacr_txt)


if __name__ == "__main__":
    unittest.main()
