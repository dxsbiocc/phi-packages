#!/usr/bin/env python3
"""Contract, packaging & downstream handoff tests for vendored nf-core/epitopeprediction v3.2.0."""
from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EPI_DIR = ROOT / "resources/wrappers/workflows/nf-core/epitopeprediction"
WRAPPER_DIR = EPI_DIR / "wrapper"
PRIORITIZE_SCRIPT = (
    ROOT / "resources/plugins/immunoinformatics/skills/immuno-hla-neoantigen/scripts/imm_neoantigen_prioritize.py"
)


class TestEpitopepredictionWrapper(unittest.TestCase):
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
            "wrapper/assets/supported_alleles.json",
            "wrapper/assets/netmhc_software_meta.json",
            "wrapper/assets/chr_map.tsv",
            "wrapper/bin/fasta2peptides.py",
            "wrapper/bin/pvacseq_variants_tsv.py",
            "wrapper/bin/split_peptides.py",
            "wrapper/bin/summarize_results.py",
        ):
            self.assertTrue((EPI_DIR / rel).is_file(), f"Missing expected file: {rel}")

        main_nf = (WRAPPER_DIR / "main.nf").read_text(encoding="utf-8")
        self.assertIn("from '../workflows/epitopeprediction'", main_nf)
        self.assertNotIn("from './", main_nf)

        # Verify incompatible nf-co2footprint plugin was stripped for Nextflow 26.10
        nf_cfg = (EPI_DIR / "nextflow.config").read_text(encoding="utf-8")
        self.assertNotIn("nf-co2footprint", nf_cfg)
        self.assertNotIn("co2footprint {", nf_cfg)

    def test_bin_scripts_use_python3_shebang_and_executable_mode(self) -> None:
        for rel in (
            "bin/fasta2peptides.py",
            "bin/pvacseq_variants_tsv.py",
            "bin/split_peptides.py",
            "bin/summarize_results.py",
            "wrapper/bin/fasta2peptides.py",
            "wrapper/bin/pvacseq_variants_tsv.py",
            "wrapper/bin/split_peptides.py",
            "wrapper/bin/summarize_results.py",
        ):
            p = EPI_DIR / rel
            first_line = p.read_text(encoding="utf-8").splitlines()[0]
            self.assertEqual(first_line, "#!/usr/bin/env python3", f"Expected python3 shebang in {rel}")
            self.assertTrue(os.access(p, os.X_OK), f"Expected executable bit (+x) on {rel}")

    def test_wrapper_yaml_contract_and_outputs(self) -> None:
        wy = (WRAPPER_DIR / "wrapper.yaml").read_text(encoding="utf-8")
        self.assertIn("id: nf-core/workflows/epitopeprediction", wy)
        self.assertIn("name: nf-core/epitopeprediction", wy)

        for token in (
            'glob: "predictions/*.tsv"',
            'glob: "variant_fasta/*.annotated.fasta"',
            'glob: "variant_peptides/*_length_*.tsv"',
            'glob: "mhcflurry/*.csv"',
            'glob: "mhcnuggets/*predicted_mhcnuggets.csv"',
            'glob: "multiqc/multiqc_report.html"',
        ):
            self.assertIn(token, wy)

        params = json.loads((WRAPPER_DIR / "params.json").read_text(encoding="utf-8"))
        self.assertEqual(params["tools"], "mhcnuggets")
        self.assertEqual(params["peptide_col_name"], "sequence")

    def test_imm_neoantigen_prioritize_native_epitopeprediction_handoff(self) -> None:
        """Verify BA (0..1) -> nM IC50 conversion and WT partner DAI matching."""
        # BA = 0.8 -> IC50 = 50000**(0.2) ~= 8.7055 nM (strong binder)
        # BA = 0.2 -> IC50 = 50000**(0.8) ~= 5743.49 nM (WT non-binder)
        with tempfile.TemporaryDirectory() as tmp:
            tsv = Path(tmp) / "SAMPLE1.tsv"
            tsv.write_text(
                "sequence\tallele\tBA\trank\tbinder\tpredictor\tpeptide_origin\twildtype\tgene\ttpm\tvaf\n"
                "KLVVVGADGV\tHLA-A*02:01\t0.8\t0.25\tTrue\tmhcflurry\tMT\tKLVVVGAGGV\tKRAS\t45.0\t0.35\n"
                "KLVVVGAGGV\tHLA-A*02:01\t0.2\t15.0\tFalse\tmhcflurry\tWT\t\tKRAS\t45.0\t0.35\n",
                encoding="utf-8",
            )
            out_dir = Path(tmp) / "out"
            proc = subprocess.run(
                [sys.executable, str(PRIORITIZE_SCRIPT), "--candidates", str(tsv), "--output_dir", str(out_dir)],
                capture_output=True,
                text=True,
                check=True,
            )
            payload = json.loads(proc.stdout)
            self.assertEqual(payload["status"], "ok")
            self.assertEqual(payload["n_candidates"], 1)  # WT row matched & not double-counted
            self.assertEqual(payload["ic50_source"], "provided")
            top = payload["top_candidates"][0]
            self.assertEqual(top["gene"], "KRAS")
            self.assertAlmostEqual(top["ic50_mt_nm"], 50000.0 ** 0.2, delta=0.1)
            self.assertAlmostEqual(top["ic50_wt_nm"], 50000.0 ** 0.8, delta=1.0)
            self.assertGreater(top["agretopicity_dai"], 500.0)
            self.assertTrue(top["passes_all_gates"])


if __name__ == "__main__":
    unittest.main()
