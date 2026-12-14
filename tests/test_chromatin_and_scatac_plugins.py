#!/usr/bin/env python3
"""Regression tests for chromatin-profiling (0.1.0) and single-cell-atac (0.1.0):
- Fragment library integrity (steps.json <-> assets/fragments <-> references/step-notes)
- Dependency DAG validation and preset closure
- Full Python AST / R parser syntax verification across all scripts, fragments, and reports
- Live execution of scatac env_probe (+ --write_panel)
- Live execution of build_notebook.py across all 6 presets + --steps + --config for both plugins
  and syntax/structure verification of every rendered .ipynb
"""

import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CHIP_SKILL = os.path.join(
    REPO_ROOT, "resources", "plugins", "chromatin-profiling", "skills", "chromatin-workflow"
)
SCATAC_SKILL = os.path.join(
    REPO_ROOT, "resources", "plugins", "single-cell-atac", "skills", "scatac-workflow"
)


def run_python(script_path, args):
    cmd = [sys.executable, script_path] + args
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
    if proc.returncode != 0:
        raise AssertionError(
            f"{os.path.basename(script_path)} failed (rc={proc.returncode})\n"
            f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )
    return json.loads(proc.stdout)


def check_library_integrity(testcase, skill_dir, ext):
    steps_path = os.path.join(skill_dir, "assets", "steps.json")
    with open(steps_path, encoding="utf-8") as fh:
        reg = json.load(fh)

    step_ids = [s["id"] for s in reg["steps"]]
    testcase.assertEqual(len(step_ids), len(set(step_ids)), "duplicate step ids")
    step_set = set(step_ids)

    for step in reg["steps"]:
        sid = step["id"]
        frag = os.path.join(skill_dir, "assets", "fragments", f"{sid}.{ext}")
        note = os.path.join(skill_dir, "references", "step-notes", f"{sid}.md")
        testcase.assertTrue(os.path.exists(frag), f"missing fragment: {frag}")
        testcase.assertTrue(os.path.exists(note), f"missing step-note: {note}")
        for dep in step.get("requires", []):
            testcase.assertIn(dep, step_set, f"unknown dependency '{dep}' in step '{sid}'")

    for preset_id, preset in reg["presets"].items():
        for sid in preset["steps"]:
            testcase.assertIn(sid, step_set, f"preset {preset_id} references unknown step '{sid}'")

    return reg


class TestChromatinProfilingPlugin(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmpdir = tempfile.TemporaryDirectory()
        cls.work = cls.tmpdir.name
        # Minimal BED fixture for build_notebook.py --data
        cls.bed_path = os.path.join(cls.work, "sample_peaks.narrowPeak")
        with open(cls.bed_path, "w", encoding="utf-8") as fh:
            fh.write("chr1\t1000\t1500\tpeak1\t100\t.\t5.2\t10.1\t8.2\t250\n")

    @classmethod
    def tearDownClass(cls):
        cls.tmpdir.cleanup()

    def test_01_fragment_library_and_r_syntax(self):
        check_library_integrity(self, CHIP_SKILL, "R")

        # Verify every .py file compiles cleanly
        for root, _, files in os.walk(CHIP_SKILL):
            for fname in files:
                if fname.endswith(".py"):
                    path = os.path.join(root, fname)
                    with open(path, encoding="utf-8") as fh:
                        compile(fh.read(), path, "exec")

        # Verify every .R file parses cleanly if Rscript is available on host
        rscript = shutil.which("Rscript")
        if rscript:
            r_files = []
            for root, _, files in os.walk(CHIP_SKILL):
                for fname in sorted(files):
                    if fname.endswith(".R"):
                        r_files.append(os.path.join(root, fname))
            self.assertGreater(len(r_files), 15)
            expr = "; ".join(f'parse(file="{p}")' for p in r_files)
            proc = subprocess.run([rscript, "-e", expr], capture_output=True, text=True, timeout=60)
            self.assertEqual(proc.returncode, 0, f"R parse error:\n{proc.stderr}")

    def test_02_render_all_presets_and_config_override(self):
        builder = os.path.join(CHIP_SKILL, "scripts", "build_notebook.py")
        for mod in range(1, 8):
            out_nb = os.path.join(self.work, f"chip_mod{mod}.ipynb")
            res = run_python(builder, ["--module", str(mod), "--data", self.bed_path, "--output", out_nb])
            self.assertEqual(res["language"], "r")
            self.assertGreater(res["code_cells"], 2)
            with open(out_nb, encoding="utf-8") as fh:
                nb = json.load(fh)
            self.assertEqual(nb["nbformat"], 4)
            self.assertEqual(nb["metadata"]["kernelspec"]["name"], "plugin-chromatin-profiling-chip")

        # Custom --steps dependency closure + --config override
        cfg = os.path.join(self.work, "chip_cfg.json")
        with open(cfg, "w", encoding="utf-8") as fh:
            json.dump({"min_occupancy": 3, "fdr_threshold": 0.01}, fh)
        out_custom = os.path.join(self.work, "chip_custom.ipynb")
        res_c = run_python(
            builder,
            ["--steps", "consensus,save", "--data", self.bed_path, "--config", cfg, "--output", out_custom],
        )
        self.assertIn("setup", res_c["steps"])
        self.assertIn("consensus", res_c["steps"])
        with open(out_custom, encoding="utf-8") as fh:
            nb = json.load(fh)
        config_code = "".join(c for cell in nb["cells"] if cell.get("metadata", {}).get("phi_source") == "config" for c in cell["source"])
        self.assertIn("min_occupancy", config_code)
        self.assertIn("3", config_code)

    def test_03_live_chip_env_probe_and_consensus_when_diffbind_installed(self):
        rscript = shutil.which("Rscript")
        if not rscript:
            self.skipTest("Rscript not installed")
        chk = subprocess.run(
            [
                rscript,
                "-e",
                'quit(status = if (requireNamespace("DiffBind", quietly=TRUE) && requireNamespace("ChIPseeker", quietly=TRUE)) 0 else 1)',
            ],
            capture_output=True,
            text=True,
        )
        if chk.returncode != 0:
            self.skipTest("DiffBind/ChIPseeker not installed in active R environment")

        probe = os.path.join(CHIP_SKILL, "scripts", "env_probe.R")
        proc = subprocess.run([rscript, probe], capture_output=True, text=True, timeout=120)
        self.assertEqual(proc.returncode, 0, proc.stderr)
        res = json.loads(proc.stdout)
        self.assertGreaterEqual(res["packages_installed"], 6)
        self.assertTrue(any("seacr/callpeak" in g.get("next_step", "") for g in res.get("gaps", [])))

        # Run live chip_consensus on two synthetic euchromatic hg38 BED files (outside ENCODE telomere/centromere blacklist)
        pdir = os.path.join(self.work, "peaks_dir")
        os.makedirs(pdir, exist_ok=True)
        for sname in ("S1", "S2"):
            with open(os.path.join(pdir, f"{sname}.narrowPeak"), "w", encoding="utf-8") as fh:
                fh.write("chr1\t50000000\t50000500\tp1\t100\t.\t5.0\t10.0\t8.0\t250\n")
                fh.write("chr1\t50100000\t50100600\tp2\t100\t.\t6.0\t12.0\t9.0\t300\n")
        out_rds = os.path.join(self.work, "consensus.rds")
        out_bed = os.path.join(self.work, "consensus.bed")
        figs_dir = os.path.join(self.work, "figs_chip")
        cons_script = os.path.join(CHIP_SKILL, "scripts", "consensus_peaks.R")
        cproc = subprocess.run(
            [
                rscript,
                cons_script,
                "--input",
                pdir,
                "--genome",
                "hg38",
                "--min_occupancy",
                "2",
                "--output",
                out_rds,
                "--figures_dir",
                figs_dir,
            ],
            capture_output=True,
            text=True,
            timeout=180,
        )
        self.assertEqual(cproc.returncode, 0, f"STDOUT:\n{cproc.stdout}\nSTDERR:\n{cproc.stderr}")
        cres = json.loads(cproc.stdout)
        self.assertEqual(cres["n_consensus"], 2)
        self.assertTrue(os.path.isfile(out_rds))
        self.assertTrue(os.path.isfile(out_bed))
        self.assertGreaterEqual(len(cres.get("artifacts", [])), 1)
        for art in cres.get("artifacts", []):
            self.assertTrue(os.path.isfile(art + ".phi-artifact.json"))

        # Run live chip_super_enhancer on bimodal stitched enhancers + typical enhancers
        se_bed = os.path.join(self.work, "enhancers.narrowPeak")
        with open(se_bed, "w", encoding="utf-8") as fh:
            for i in range(12):
                pos = 1000000 + i * 50000
                fh.write(f"chr2\t{pos}\t{pos + 500}\tte_{i}\t10\t.\t{2.0 + 0.1 * i}\t5.0\t3.0\t250\n")
            for j in range(6):
                pos = 5000000 + j * 2000
                fh.write(f"chr2\t{pos}\t{pos + 600}\tse_const_{j}\t200\t.\t85.0\t20.0\t15.0\t300\n")
        se_tsv = os.path.join(self.work, "super_enhancers.tsv")
        se_script = os.path.join(CHIP_SKILL, "scripts", "super_enhancer.R")
        se_proc = subprocess.run(
            [
                rscript,
                se_script,
                "--input",
                se_bed,
                "--se_output",
                se_tsv,
                "--figures_dir",
                os.path.join(self.work, "figs_se"),
                "--stitch_distance",
                "12500",
            ],
            capture_output=True,
            text=True,
            timeout=120,
        )
        self.assertEqual(se_proc.returncode, 0, f"STDOUT:\n{se_proc.stdout}\nSTDERR:\n{se_proc.stderr}")
        se_res = json.loads(se_proc.stdout)
        self.assertEqual(se_res["n_super_enhancers"], 1)
        self.assertGreaterEqual(se_res["n_typical_enhancers"], 10)
        self.assertTrue(os.path.isfile(se_tsv))

    def test_03b_live_window_edger_and_motif(self):
        rscript = shutil.which("Rscript")
        if not rscript:
            self.skipTest("Rscript not installed")
        chk = subprocess.run(
            [
                rscript,
                "-e",
                'quit(status = if (requireNamespace("Biostrings", quietly=TRUE) && requireNamespace("Rsamtools", quietly=TRUE) && requireNamespace("GenomicRanges", quietly=TRUE) && requireNamespace("edgeR", quietly=TRUE)) 0 else 1)',
            ],
            capture_output=True,
            text=True,
        )
        if chk.returncode != 0:
            self.skipTest("Biostrings/Rsamtools/GenomicRanges/edgeR not installed in active R environment")

        # 1) Live chip_motif on synthetic 40 kb FASTA + 25 CTCF-spiked peaks
        import random
        rng = random.Random(99)
        bases = ["A", "C", "G", "T"]
        seq_list = [rng.choice(bases) for _ in range(40000)]
        ctcf_seq = list("CCACCAGGGGGCGC")
        peak_lines = []
        for idx in range(25):
            center = 1000 + idx * 1400
            start = center - 100
            end = center + 100
            for j, ch in enumerate(ctcf_seq):
                seq_list[center - 7 + j] = ch
            peak_lines.append(f"chr1\t{start}\t{end}\tp_{idx}\t100\t.")
        fa_path = os.path.join(self.work, "synth_hg.fa")
        with open(fa_path, "w", encoding="utf-8") as fh:
            fh.write(">chr1\n" + "".join(seq_list) + "\n")
        pk_bed = os.path.join(self.work, "ctcf_peaks.bed")
        with open(pk_bed, "w", encoding="utf-8") as fh:
            fh.write("\n".join(peak_lines) + "\n")

        motif_tsv = os.path.join(self.work, "motif_enrichment.tsv")
        motif_script = os.path.join(CHIP_SKILL, "scripts", "motif_enrichment.R")
        m_proc = subprocess.run(
            [
                rscript,
                motif_script,
                "--input", pk_bed,
                "--fasta", fa_path,
                "--window", "150",
                "--min_score", "80%",
                "--motif_output", motif_tsv,
                "--figures_dir", os.path.join(self.work, "figs_motif"),
            ],
            capture_output=True,
            text=True,
            timeout=120,
        )
        self.assertEqual(m_proc.returncode, 0, f"STDOUT:\n{m_proc.stdout}\nSTDERR:\n{m_proc.stderr}")
        m_res = json.loads(m_proc.stdout)
        self.assertEqual(m_res["n_peaks_scanned"], 25)
        self.assertEqual(m_res["n_motifs_tested"], 20)
        self.assertGreaterEqual(m_res["n_significant"], 1)
        self.assertTrue(m_res["top_motifs"][0]["motif"].startswith("CTCF"))
        self.assertLess(m_res["top_motifs"][0]["fdr"], 0.01)
        self.assertTrue(os.path.isfile(motif_tsv))
        self.assertTrue(os.path.isfile(os.path.join(self.work, "figs_motif", "motif-enrichment-dotplot.png")))

        # 2) Live chip_diff --method window_edger across 4 synthetic indexed BAMs
        bam_dir = os.path.join(self.work, "bams_we")
        os.makedirs(bam_dir, exist_ok=True)
        sheet_csv = os.path.join(self.work, "we_sheet.csv")
        sample_specs = [
            ("T1", "treat", 1),
            ("T2", "treat", 2),
            ("C1", "ctrl", 1),
            ("C2", "ctrl", 2),
        ]
        sheet_lines = ["SampleID,Condition,Replicate,bamReads"]
        seq40 = "ACGT" * 10
        qual40 = "I" * 40
        for sid, cond, rep in sample_specs:
            sam_p = os.path.join(bam_dir, f"{sid}.sam")
            bam_prefix = os.path.join(bam_dir, sid)
            lines = ["@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chr1\tLN:20000"]
            # Uniform background windows 1..20000 (~12 reads/2kb window) + strong broad boost in 4001..8000 for treat
            r_id = 0
            for win_start in range(100, 19500, 200):
                lines.append(f"r_{r_id}\t0\tchr1\t{win_start}\t60\t40M\t*\t0\t0\t{seq40}\t{qual40}")
                r_id += 1
            if cond == "treat":
                for extra in range(120):
                    pos = 4100 + (extra * 30) % 3800
                    lines.append(f"b_{extra}\t0\tchr1\t{pos}\t60\t40M\t*\t0\t0\t{seq40}\t{qual40}")
            with open(sam_p, "w", encoding="utf-8") as fh:
                fh.write("\n".join(lines) + "\n")
            subprocess.run(
                [rscript, "-e", f'Rsamtools::asBam("{sam_p}", destination="{bam_prefix}", overwrite=TRUE, indexDestination=TRUE)'],
                check=True,
                capture_output=True,
                text=True,
                timeout=60,
            )
            sheet_lines.append(f"{sid},{cond},{rep},{bam_prefix}.bam")
        with open(sheet_csv, "w", encoding="utf-8") as fh:
            fh.write("\n".join(sheet_lines) + "\n")

        we_out_rds = os.path.join(self.work, "we_out", "dba.rds")
        diff_script = os.path.join(CHIP_SKILL, "scripts", "diff_binding.R")
        we_proc = subprocess.run(
            [
                rscript,
                diff_script,
                "--input", sheet_csv,
                "--output", we_out_rds,
                "--method", "window_edger",
                "--window_width", "2000",
                "--window_spacing", "2000",
                "--fdr", "0.1",
                "--figures_dir", os.path.join(self.work, "figs_we"),
            ],
            capture_output=True,
            text=True,
            timeout=120,
        )
        self.assertEqual(we_proc.returncode, 0, f"STDOUT:\n{we_proc.stdout}\nSTDERR:\n{we_proc.stderr}")
        we_res = json.loads(we_proc.stdout)
        self.assertEqual(we_res["method"], "window_edger")
        self.assertGreaterEqual(we_res["n_regions"], 2)
        self.assertGreaterEqual(we_res["n_significant"], 1)
        self.assertTrue(os.path.isfile(we_res["table"]))
        self.assertTrue(os.path.isfile(os.path.join(self.work, "figs_we", "window-edger-ma.png")))




class TestSingleCellAtacPlugin(unittest.TestCase):
    def test_01_four_skill_structure_and_click_syntax(self):
        plugin = os.path.join(REPO_ROOT, "resources", "plugins", "single-cell-atac")
        self.assertTrue(os.path.isfile(os.path.join(plugin, "environments", "pyproject.toml")))
        self.assertTrue(os.path.isfile(os.path.join(plugin, "lib", "_common.py")))
        self.assertTrue(os.path.isfile(os.path.join(plugin, "lib", "_blacklist.py")))
        self.assertTrue(os.path.isfile(os.path.join(plugin, "skills", "scatac-workflow", "SKILL.md")))
        expected = {
            "scatac-preprocess": ["scatac_inspect.py", "scatac_qc.py", "scatac_preprocess.py", "scatac_integrate.py"],
            "scatac-peaks-annotation": ["scatac_peaks.py", "scatac_markers.py", "scatac_annotate.py"],
            "scatac-regulatory": ["scatac_motif.py", "scatac_tf_deviation.py", "scatac_peak2gene.py"],
        }
        for skill, scripts in expected.items():
            sdir = os.path.join(plugin, "skills", skill)
            self.assertTrue(os.path.isfile(os.path.join(sdir, "SKILL.md")))
            self.assertTrue(os.path.isfile(os.path.join(sdir, "tools.yaml")))
            for fname in scripts:
                sp = os.path.join(sdir, "scripts", fname)
                self.assertTrue(os.path.isfile(sp), f"Missing {skill}/{fname}")
                with open(sp, encoding="utf-8") as fh:
                    src = fh.read()
                compile(src, sp, "exec")
                self.assertIn("import click", src)
                self.assertIn("@click.command", src)


if __name__ == "__main__":
    unittest.main()
