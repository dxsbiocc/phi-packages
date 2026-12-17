#!/usr/bin/env python3
"""Regression tests for chromatin-profiling (1.0.0) and single-cell-atac:
- 4-skill architecture, flat environments, lib/_common.R, and tools.yaml integrity
- Full R parser syntax verification across all chromatin-profiling .R files
- Live execution of chip_consensus, chip_super_enhancer, chip_motif, and chip_diff --method window_edger
  when the required Bioconductor packages are installed in the active R environment
- single-cell-atac 4-skill click architecture verification
"""

import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CHIP_PLUGIN = os.path.join(REPO_ROOT, "resources", "plugins", "chromatin-profiling")
SCATAC_SKILL = os.path.join(
    REPO_ROOT, "resources", "plugins", "single-cell-atac", "skills", "scatac-workflow"
)


class TestChromatinProfilingPlugin(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmpdir = tempfile.TemporaryDirectory()
        cls.work = cls.tmpdir.name

    @classmethod
    def tearDownClass(cls):
        cls.tmpdir.cleanup()

    def test_01_four_skill_structure_and_r_syntax(self):
        self.assertTrue(os.path.isfile(os.path.join(CHIP_PLUGIN, "environments", "environment.yml")))
        self.assertTrue(os.path.isfile(os.path.join(CHIP_PLUGIN, "environments", "r.yaml")))
        self.assertFalse(os.path.exists(os.path.join(CHIP_PLUGIN, "environments", "chromatin-profiling")))
        self.assertTrue(os.path.isfile(os.path.join(CHIP_PLUGIN, "lib", "_common.R")))

        wf_dir = os.path.join(CHIP_PLUGIN, "skills", "chromatin-workflow")
        self.assertTrue(os.path.isfile(os.path.join(wf_dir, "SKILL.md")))
        self.assertFalse(os.path.exists(os.path.join(wf_dir, "scripts")))
        self.assertFalse(os.path.exists(os.path.join(wf_dir, "tools.yaml")))
        self.assertFalse(os.path.exists(os.path.join(wf_dir, "assets")))

        expected = {
            "chromatin-preprocess": ["chip_inspect.R", "chip_qc.R", "chip_consensus.R", "chip_count.R"],
            "chromatin-diff-annotation": ["chip_diff.R", "chip_annotate.R", "chip_visualize.R"],
            "chromatin-regulatory": ["chip_motif.R", "chip_super_enhancer.R"],
        }
        for skill, scripts in expected.items():
            sdir = os.path.join(CHIP_PLUGIN, "skills", skill)
            self.assertTrue(os.path.isfile(os.path.join(sdir, "SKILL.md")), f"Missing {skill}/SKILL.md")
            self.assertTrue(os.path.isfile(os.path.join(sdir, "tools.yaml")), f"Missing {skill}/tools.yaml")
            for fname in scripts:
                sp = os.path.join(sdir, "scripts", fname)
                self.assertTrue(os.path.isfile(sp), f"Missing {skill}/scripts/{fname}")

        # Verify every .R file parses cleanly if Rscript is available on host
        rscript = shutil.which("Rscript")
        if rscript:
            r_files = []
            for root, _, files in os.walk(CHIP_PLUGIN):
                for fname in sorted(files):
                    if fname.endswith(".R"):
                        r_files.append(os.path.join(root, fname))
            self.assertGreaterEqual(len(r_files), 10)
            expr = "; ".join(f'parse(file="{p}")' for p in r_files)
            proc = subprocess.run([rscript, "-e", expr], capture_output=True, text=True, timeout=60)
            self.assertEqual(proc.returncode, 0, f"R parse error:\n{proc.stderr}")

    def test_02_live_chip_consensus_and_super_enhancer_when_diffbind_installed(self):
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
        cons_script = os.path.join(CHIP_PLUGIN, "skills", "chromatin-preprocess", "scripts", "chip_consensus.R")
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
        se_script = os.path.join(CHIP_PLUGIN, "skills", "chromatin-regulatory", "scripts", "chip_super_enhancer.R")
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

    def test_03_live_window_edger_and_motif(self):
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
        motif_script = os.path.join(CHIP_PLUGIN, "skills", "chromatin-regulatory", "scripts", "chip_motif.R")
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
        diff_script = os.path.join(CHIP_PLUGIN, "skills", "chromatin-diff-annotation", "scripts", "chip_diff.R")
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

    def test_04_adversarial_cli_json_and_sink_failure(self):
        rscript = shutil.which("Rscript")
        if not rscript:
            self.skipTest("Rscript not installed")
        chk = subprocess.run(
            [rscript, "-e", 'quit(status = if (requireNamespace("GenomicRanges", quietly=TRUE) && requireNamespace("rtracklayer", quietly=TRUE)) 0 else 1)'],
            capture_output=True, text=True,
        )
        if chk.returncode != 0:
            self.skipTest("GenomicRanges/rtracklayer not installed")

        # 1) fail() inside sink(stderr()) must still emit valid JSON error on stdout
        bl_only_dir = os.path.join(self.work, "bl_only")
        os.makedirs(bl_only_dir, exist_ok=True)
        for s in ("A1", "A2"):
            with open(os.path.join(bl_only_dir, f"{s}.bed"), "w", encoding="utf-8") as fh:
                # Inside ENCODE hg38 chr1 telomere blacklist
                fh.write("chr1\t10000\t15000\tp1\t100\t.\n")
        cons_script = os.path.join(CHIP_PLUGIN, "skills", "chromatin-preprocess", "scripts", "chip_consensus.R")
        proc = subprocess.run(
            [rscript, cons_script, "--input", bl_only_dir, "--genome", "hg38"],
            capture_output=True, text=True, timeout=60,
        )
        self.assertNotEqual(proc.returncode, 0)
        err_json = json.loads(proc.stdout)
        self.assertIn("error", err_json)

        # 2) chip_inspect on nonexistent file and on count table with '#' and digit-leading sample names
        insp_script = os.path.join(CHIP_PLUGIN, "skills", "chromatin-preprocess", "scripts", "chip_inspect.R")
        missing_proc = subprocess.run(
            [rscript, insp_script, "--input", os.path.join(self.work, "does_not_exist.csv")],
            capture_output=True, text=True, timeout=60,
        )
        self.assertNotEqual(missing_proc.returncode, 0)
        self.assertIn("error", json.loads(missing_proc.stdout))

        cnt_tsv = os.path.join(self.work, "tricky_counts.tsv")
        with open(cnt_tsv, "w", encoding="utf-8") as fh:
            fh.write("peak_id\t1_sample#A\t2-sample#B\n")
            fh.write("chr1:100-200#1\t10\t20\n")
            fh.write("chr1:300-400#2\t30\t40\n")
        cnt_proc = subprocess.run(
            [rscript, insp_script, "--input", cnt_tsv],
            capture_output=True, text=True, timeout=60,
        )
        self.assertEqual(cnt_proc.returncode, 0, f"STDOUT:\n{cnt_proc.stdout}\nSTDERR:\n{cnt_proc.stderr}")
        cnt_res = json.loads(cnt_proc.stdout)
        self.assertEqual(cnt_res["kind"], "count-table")
        self.assertEqual(cnt_res["samples"], ["1_sample#A", "2-sample#B"])
        self.assertEqual(cnt_res["shape"]["n_peaks"], 2)

        # 3) Invalid boolean flag value must fail cleanly with JSON on stdout
        qc_script = os.path.join(CHIP_PLUGIN, "skills", "chromatin-preprocess", "scripts", "chip_qc.R")
        bad_bool = subprocess.run(
            [rscript, qc_script, "--input", bl_only_dir, "--paired_end", "maybe"],
            capture_output=True, text=True, timeout=60,
        )
        self.assertNotEqual(bad_bool.returncode, 0)
        self.assertIn("error", json.loads(bad_bool.stdout))

    def test_05_adversarial_seqlevels_blacklist_and_strand_consensus(self):
        rscript = shutil.which("Rscript")
        if not rscript:
            self.skipTest("Rscript not installed")
        chk = subprocess.run(
            [rscript, "-e", 'quit(status = if (requireNamespace("GenomicRanges", quietly=TRUE) && requireNamespace("rtracklayer", quietly=TRUE)) 0 else 1)'],
            capture_output=True, text=True,
        )
        if chk.returncode != 0:
            self.skipTest("GenomicRanges/rtracklayer not installed")

        # Ensembl chromosome naming ("1" instead of "chr1") + opposite strands ('+' vs '-')
        pdir = os.path.join(self.work, "ens_peaks")
        os.makedirs(pdir, exist_ok=True)
        with open(os.path.join(pdir, "S1.bed"), "w", encoding="utf-8") as fh:
            fh.write("1\t10000\t15000\tbl_peak\t100\t+\n")
            fh.write("1\t50000000\t50000500\teuchr_peak\t100\t+\n")
        with open(os.path.join(pdir, "S2.bed"), "w", encoding="utf-8") as fh:
            fh.write("1\t10000\t15000\tbl_peak\t100\t-\n")
            fh.write("1\t50000000\t50000500\teuchr_peak\t100\t-\n")

        out_dir = os.path.join(self.work, "ens_cons_out")
        out_rds = os.path.join(out_dir, "consensus.rds")
        cons_script = os.path.join(CHIP_PLUGIN, "skills", "chromatin-preprocess", "scripts", "chip_consensus.R")
        proc = subprocess.run(
            [rscript, cons_script, "--input", pdir, "--genome", "hg38", "--min_occupancy", "2", "--output", out_rds],
            capture_output=True, text=True, timeout=60,
        )
        self.assertEqual(proc.returncode, 0, f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}")
        res = json.loads(proc.stdout)
        self.assertEqual(res["blacklist_removed"]["S1"], 1)
        self.assertEqual(res["blacklist_removed"]["S2"], 1)
        self.assertEqual(res["n_consensus"], 1)
        with open(os.path.join(out_dir, "consensus.bed"), encoding="utf-8") as fh:
            bed_line = fh.readline().strip().split("\t")
        self.assertEqual(bed_line[:3], ["1", "50000000", "50000500"])

    def test_06_adversarial_visualize_zero_libsize_and_edge_cases(self):
        rscript = shutil.which("Rscript")
        if not rscript:
            self.skipTest("Rscript not installed")
        chk = subprocess.run(
            [rscript, "-e", 'quit(status = if (requireNamespace("ggplot2", quietly=TRUE)) 0 else 1)'],
            capture_output=True, text=True,
        )
        if chk.returncode != 0:
            self.skipTest("ggplot2 not installed")

        vis_script = os.path.join(CHIP_PLUGIN, "skills", "chromatin-diff-annotation", "scripts", "chip_visualize.R")

        # 1) Zero-library-size sample + 1 variable peak (PC2 absent from prcomp)
        z_tsv = os.path.join(self.work, "zero_lib_counts.tsv")
        with open(z_tsv, "w", encoding="utf-8") as fh:
            fh.write("peak\tZeroS\tS1\tS2\n")
            fh.write("chr1:1-500\t0\t10\t50\n")
            fh.write("chr1:600-1100\t0\t0\t0\n")
        figs = os.path.join(self.work, "figs_vis_edge")
        proc = subprocess.run(
            [rscript, vis_script, "--input", z_tsv, "--figures_dir", figs],
            capture_output=True, text=True, timeout=60,
        )
        self.assertEqual(proc.returncode, 0, f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}")
        res = json.loads(proc.stdout)
        self.assertIsInstance(res["pca"]["variance_explained"], list)
        self.assertEqual(res["pca"]["n_peaks"], 1)
        self.assertTrue(os.path.isfile(os.path.join(figs, "sample-pca.png")))

        # 2) All-zero-variance count table must fail cleanly with JSON on stdout
        const_tsv = os.path.join(self.work, "const_counts.tsv")
        with open(const_tsv, "w", encoding="utf-8") as fh:
            fh.write("peak\tS1\tS2\tS3\n")
            fh.write("chr1:1-500\t10\t10\t10\n")
            fh.write("chr1:600-1100\t20\t20\t20\n")
        proc2 = subprocess.run(
            [rscript, vis_script, "--input", const_tsv],
            capture_output=True, text=True, timeout=60,
        )
        self.assertNotEqual(proc2.returncode, 0)
        self.assertIn("error", json.loads(proc2.stdout))

    def test_07_adversarial_window_edger_sliding_contrast_and_replicates(self):
        rscript = shutil.which("Rscript")
        if not rscript:
            self.skipTest("Rscript not installed")
        chk = subprocess.run(
            [rscript, "-e", 'quit(status = if (requireNamespace("Rsamtools", quietly=TRUE) && requireNamespace("GenomicRanges", quietly=TRUE) && requireNamespace("edgeR", quietly=TRUE)) 0 else 1)'],
            capture_output=True, text=True,
        )
        if chk.returncode != 0:
            self.skipTest("Rsamtools/GenomicRanges/edgeR not installed")

        bam_dir = os.path.join(self.work, "bams_adv")
        os.makedirs(bam_dir, exist_ok=True)
        seq40 = "ACGT" * 10
        qual40 = "I" * 40
        sample_specs = [("T1", "treat", 1), ("T2", "treat", 2), ("C1", "ctrl", 1), ("C2", "ctrl", 2)]
        sheet_lines = ["SampleID,Condition,Replicate,bamReads"]
        for sid, cond, rep in sample_specs:
            sam_p = os.path.join(bam_dir, f"{sid}.sam")
            bam_prefix = os.path.join(bam_dir, sid)
            lines = ["@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chr1\tLN:20000"]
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
                check=True, capture_output=True, text=True, timeout=60,
            )
            sheet_lines.append(f"{sid},{cond},{rep},{bam_prefix}.bam")
        sheet_csv = os.path.join(self.work, "adv_sheet.csv")
        with open(sheet_csv, "w", encoding="utf-8") as fh:
            fh.write("\n".join(sheet_lines) + "\n")

        diff_script = os.path.join(CHIP_PLUGIN, "skills", "chromatin-diff-annotation", "scripts", "chip_diff.R")

        # 1) Overlapping sliding windows (spacing < width) + multi-token --contrast Condition treat ctrl
        out_fwd = os.path.join(self.work, "adv_fwd", "res.rds")
        p_fwd = subprocess.run(
            [
                rscript, diff_script, "--input", sheet_csv, "--output", out_fwd,
                "--method", "window_edger", "--window_width", "2000", "--window_spacing", "500",
                "--contrast", "Condition", "treat", "ctrl", "--fdr", "0.1",
            ],
            capture_output=True, text=True, timeout=120,
        )
        self.assertEqual(p_fwd.returncode, 0, f"STDOUT:\n{p_fwd.stdout}\nSTDERR:\n{p_fwd.stderr}")
        res_fwd = json.loads(p_fwd.stdout)
        self.assertGreaterEqual(res_fwd["n_significant"], 1)
        with open(res_fwd["table"], encoding="utf-8") as fh:
            header = fh.readline().strip().split("\t")
            top_row = dict(zip(header, fh.readline().strip().split("\t")))
        self.assertGreater(float(top_row["best_logFC"]), 0.0)

        # 2) Reversed contrast --contrast Condition ctrl treat must flip logFC sign
        out_rev = os.path.join(self.work, "adv_rev", "res.rds")
        p_rev = subprocess.run(
            [
                rscript, diff_script, "--input", sheet_csv, "--output", out_rev,
                "--method", "window_edger", "--window_width", "2000", "--window_spacing", "2000",
                "--contrast", "Condition", "ctrl", "treat", "--fdr", "0.1",
            ],
            capture_output=True, text=True, timeout=120,
        )
        self.assertEqual(p_rev.returncode, 0, f"STDOUT:\n{p_rev.stdout}\nSTDERR:\n{p_rev.stderr}")
        res_rev = json.loads(p_rev.stdout)
        with open(res_rev["table"], encoding="utf-8") as fh:
            header = fh.readline().strip().split("\t")
            top_rev = dict(zip(header, fh.readline().strip().split("\t")))
        self.assertLess(float(top_rev["best_logFC"]), 0.0)

        # 3) Single replicate per group (1 vs 1) must fail cleanly with JSON error
        one_rep_csv = os.path.join(self.work, "one_rep_sheet.csv")
        with open(one_rep_csv, "w", encoding="utf-8") as fh:
            fh.write("\n".join([sheet_lines[0], sheet_lines[1], sheet_lines[3]]) + "\n")
        p_one = subprocess.run(
            [rscript, diff_script, "--input", one_rep_csv, "--method", "window_edger"],
            capture_output=True, text=True, timeout=60,
        )
        self.assertNotEqual(p_one.returncode, 0)
        self.assertIn("error", json.loads(p_one.stdout))

    def test_08_adversarial_super_enhancer_shift_invariance_and_tss(self):
        rscript = shutil.which("Rscript")
        if not rscript:
            self.skipTest("Rscript not installed")
        chk = subprocess.run(
            [rscript, "-e", 'quit(status = if (requireNamespace("GenomicRanges", quietly=TRUE) && requireNamespace("rtracklayer", quietly=TRUE) && requireNamespace("ggplot2", quietly=TRUE)) 0 else 1)'],
            capture_output=True, text=True,
        )
        if chk.returncode != 0:
            self.skipTest("GenomicRanges/rtracklayer/ggplot2 not installed")

        # High baseline (+1000 offset) + 1 promoter peak at chr2:500000
        se_bed = os.path.join(self.work, "shifted_enh.narrowPeak")
        with open(se_bed, "w", encoding="utf-8") as fh:
            fh.write("chr2\t500000\t500500\tprom_peak\t100\t.\t1500.0\t20.0\t15.0\t250\n")
            for i in range(12):
                pos = 1000000 + i * 50000
                fh.write(f"chr2\t{pos}\t{pos + 500}\tte_{i}\t10\t.\t{1002.0 + 0.1 * i}\t5.0\t3.0\t250\n")
            for j in range(6):
                pos = 5000000 + j * 2000
                fh.write(f"chr2\t{pos}\t{pos + 600}\tse_{j}\t200\t.\t1085.0\t20.0\t15.0\t300\n")

        # TSS BED using Ensembl naming ("2" instead of "chr2") to verify seqlevel harmonization
        tss_bed = os.path.join(self.work, "tss_ens.bed")
        with open(tss_bed, "w", encoding="utf-8") as fh:
            fh.write("2\t500100\t500101\tGENE1\t0\t+\n")

        se_tsv = os.path.join(self.work, "shifted_se.tsv")
        se_script = os.path.join(CHIP_PLUGIN, "skills", "chromatin-regulatory", "scripts", "chip_super_enhancer.R")
        proc = subprocess.run(
            [
                rscript, se_script, "--input", se_bed, "--tss_bed", tss_bed,
                "--tss_exclude_bp", "2500", "--stitch_distance", "12500",
                "--se_output", se_tsv,
            ],
            capture_output=True, text=True, timeout=60,
        )
        self.assertEqual(proc.returncode, 0, f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}")
        res = json.loads(proc.stdout)
        self.assertEqual(res["n_excluded_tss"], 1)
        self.assertEqual(res["n_super_enhancers"], 1)
        self.assertEqual(res["n_typical_enhancers"], 12)
        self.assertTrue(res["top_super_enhancers"][0]["domain_id"].endswith("_SE_0001"))

        # Nonexistent --tss_bed must fail cleanly
        bad_tss = subprocess.run(
            [rscript, se_script, "--input", se_bed, "--tss_bed", os.path.join(self.work, "no_such_tss.bed")],
            capture_output=True, text=True, timeout=60,
        )
        self.assertNotEqual(bad_tss.returncode, 0)
        self.assertIn("error", json.loads(bad_tss.stdout))

    def test_09_adversarial_motif_seqlevels_and_annotate_gtf(self):
        rscript = shutil.which("Rscript")
        if not rscript:
            self.skipTest("Rscript not installed")
        chk = subprocess.run(
            [rscript, "-e", 'quit(status = if (requireNamespace("Biostrings", quietly=TRUE) && requireNamespace("ChIPseeker", quietly=TRUE) && requireNamespace("txdbmaker", quietly=TRUE)) 0 else 1)'],
            capture_output=True, text=True,
        )
        if chk.returncode != 0:
            self.skipTest("Biostrings/ChIPseeker/txdbmaker not installed")

        # 1) Motif enrichment with Ensembl peak chrom ("1") vs UCSC FASTA ("chr1")
        import random
        rng = random.Random(123)
        seq_list = [rng.choice(["A", "C", "G", "T"]) for _ in range(30000)]
        ctcf_seq = list("CCACCAGGGGGCGC")
        ens_peaks = []
        for idx in range(20):
            center = 1000 + idx * 1300
            for j, ch in enumerate(ctcf_seq):
                seq_list[center - 7 + j] = ch
            ens_peaks.append(f"1\t{center - 100}\t{center + 100}\tp_{idx}\t100\t.")
        fa_p = os.path.join(self.work, "ucsc_chr1.fa")
        with open(fa_p, "w", encoding="utf-8") as fh:
            fh.write(">chr1\n" + "".join(seq_list) + "\n")
        bed_p = os.path.join(self.work, "ens_ctcf.bed")
        with open(bed_p, "w", encoding="utf-8") as fh:
            fh.write("\n".join(ens_peaks) + "\n")

        motif_script = os.path.join(CHIP_PLUGIN, "skills", "chromatin-regulatory", "scripts", "chip_motif.R")
        m_proc = subprocess.run(
            [
                rscript, motif_script, "--input", bed_p, "--fasta", fa_p,
                "--window", "150", "--motif_output", os.path.join(self.work, "ens_motif.tsv"),
            ],
            capture_output=True, text=True, timeout=120,
        )
        self.assertEqual(m_proc.returncode, 0, f"STDOUT:\n{m_proc.stdout}\nSTDERR:\n{m_proc.stderr}")
        m_res = json.loads(m_proc.stdout)
        self.assertEqual(m_res["n_peaks_scanned"], 20)
        self.assertTrue(m_res["top_motifs"][0]["motif"].startswith("CTCF"))

        # 2) chip_annotate with synthetic GTF ("chr1") and Ensembl peaks ("1")
        gtf_p = os.path.join(self.work, "synth.gtf")
        with open(gtf_p, "w", encoding="utf-8") as fh:
            fh.write('chr1\tsynth\tgene\t1000\t5000\t.\t+\t.\tgene_id "G1";\n')
            fh.write('chr1\tsynth\ttranscript\t1000\t5000\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n')
            fh.write('chr1\tsynth\texon\t1000\t2000\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n')
            fh.write('chr1\tsynth\texon\t4000\t5000\t.\t+\t.\tgene_id "G1"; transcript_id "T1";\n')
        ann_out = os.path.join(self.work, "ann_out", "annotated.rds")
        ann_figs = os.path.join(self.work, "ann_figs")
        ann_script = os.path.join(CHIP_PLUGIN, "skills", "chromatin-diff-annotation", "scripts", "chip_annotate.R")
        a_proc = subprocess.run(
            [
                rscript, ann_script, "--input", bed_p, "--gtf", gtf_p,
                "--output", ann_out, "--figures_dir", ann_figs,
            ],
            capture_output=True, text=True, timeout=120,
        )
        self.assertEqual(a_proc.returncode, 0, f"STDOUT:\n{a_proc.stdout}\nSTDERR:\n{a_proc.stderr}")
        a_res = json.loads(a_proc.stdout)
        self.assertEqual(a_res["n_peaks"], 20)
        self.assertTrue(os.path.isfile(ann_out))
        self.assertTrue(os.path.isfile(os.path.join(self.work, "ann_out", "annotation.csv")))
        self.assertTrue(os.path.isfile(os.path.join(ann_figs, "feature-distribution.png")))
        self.assertTrue(os.path.isfile(os.path.join(self.work, "ann_out", "annotation.csv.phi-artifact.json")))

    def test_10_cross_script_handoffs_and_qc_figure(self):
        rscript = shutil.which("Rscript")
        if not rscript:
            self.skipTest("Rscript not installed")
        chk = subprocess.run(
            [
                rscript,
                "-e",
                'quit(status = if (requireNamespace("Rsamtools", quietly=TRUE) && requireNamespace("GenomicAlignments", quietly=TRUE) && requireNamespace("GenomicRanges", quietly=TRUE) && requireNamespace("edgeR", quietly=TRUE) && requireNamespace("ChIPseeker", quietly=TRUE) && requireNamespace("txdbmaker", quietly=TRUE) && requireNamespace("ggplot2", quietly=TRUE)) 0 else 1)',
            ],
            capture_output=True, text=True,
        )
        if chk.returncode != 0:
            self.skipTest("Required Bioconductor packages not installed")

        # 1) Build synthetic peaks + BAMs for consensus -> count -> visualize & qc handoff
        pdir = os.path.join(self.work, "handoff_peaks")
        bdir = os.path.join(self.work, "handoff_bams")
        os.makedirs(pdir, exist_ok=True)
        os.makedirs(bdir, exist_ok=True)
        seq40 = "ACGT" * 10
        qual40 = "I" * 40
        for sid, offset in (("S1", 0), ("S2", 20)):
            with open(os.path.join(pdir, f"{sid}.bed"), "w", encoding="utf-8") as fh:
                fh.write("chr1\t5000\t5500\tp1\t100\t.\n")
                fh.write("chr1\t8000\t8600\tp2\t100\t.\n")
            sam_p = os.path.join(bdir, f"{sid}.sam")
            bam_prefix = os.path.join(bdir, sid)
            lines = ["@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chr1\tLN:20000"]
            for i in range(15):
                lines.append(f"p1_{i}\t0\tchr1\t{5050 + i * 20}\t60\t40M\t*\t0\t0\t{seq40}\t{qual40}")
            for i in range(10 + offset):
                lines.append(f"p2_{i}\t0\tchr1\t{8050 + i * 15}\t60\t40M\t*\t0\t0\t{seq40}\t{qual40}")
            with open(sam_p, "w", encoding="utf-8") as fh:
                fh.write("\n".join(lines) + "\n")
            subprocess.run(
                [rscript, "-e", f'Rsamtools::asBam("{sam_p}", destination="{bam_prefix}", overwrite=TRUE, indexDestination=TRUE)'],
                check=True, capture_output=True, text=True, timeout=60,
            )

        # chip_qc with --figures_dir should draw frip-barplot.png
        qc_script = os.path.join(CHIP_PLUGIN, "skills", "chromatin-preprocess", "scripts", "chip_qc.R")
        qc_figs = os.path.join(self.work, "handoff_qc_figs")
        qc_proc = subprocess.run(
            [rscript, qc_script, "--input", pdir, "--bam_dir", bdir, "--figures_dir", qc_figs],
            capture_output=True, text=True, timeout=60,
        )
        self.assertEqual(qc_proc.returncode, 0, f"STDOUT:\n{qc_proc.stdout}\nSTDERR:\n{qc_proc.stderr}")
        self.assertTrue(os.path.isfile(os.path.join(qc_figs, "frip-barplot.png")))

        # chip_consensus -> consensus.rds -> chip_count --input consensus.rds --bam_dir -> counts.csv + sidecar
        cons_script = os.path.join(CHIP_PLUGIN, "skills", "chromatin-preprocess", "scripts", "chip_consensus.R")
        cons_rds = os.path.join(self.work, "handoff_cons", "consensus.rds")
        c_proc = subprocess.run(
            [rscript, cons_script, "--input", pdir, "--min_occupancy", "2", "--output", cons_rds],
            capture_output=True, text=True, timeout=60,
        )
        self.assertEqual(c_proc.returncode, 0, f"STDOUT:\n{c_proc.stdout}\nSTDERR:\n{c_proc.stderr}")
        self.assertTrue(os.path.isfile(os.path.join(self.work, "handoff_cons", "occupancy.csv.phi-artifact.json")))

        cnt_script = os.path.join(CHIP_PLUGIN, "skills", "chromatin-preprocess", "scripts", "chip_count.R")
        cnt_rds = os.path.join(self.work, "handoff_cnt", "counted.rds")
        cnt_proc = subprocess.run(
            [rscript, cnt_script, "--input", cons_rds, "--bam_dir", bdir, "--output", cnt_rds],
            capture_output=True, text=True, timeout=60,
        )
        self.assertEqual(cnt_proc.returncode, 0, f"STDOUT:\n{cnt_proc.stdout}\nSTDERR:\n{cnt_proc.stderr}")
        cnt_res = json.loads(cnt_proc.stdout)
        self.assertEqual(cnt_res["n_peaks"], 2)
        self.assertEqual(cnt_res["n_samples"], 2)
        self.assertTrue(os.path.isfile(os.path.join(self.work, "handoff_cnt", "counts.csv.phi-artifact.json")))

        # 2) chip_diff --contrast with 2 args (invalid) must fail cleanly with JSON error
        diff_script = os.path.join(CHIP_PLUGIN, "skills", "chromatin-diff-annotation", "scripts", "chip_diff.R")
        bad_c = subprocess.run(
            [rscript, diff_script, "--input", cons_rds, "--method", "window_edger", "--contrast", "Condition", "treat"],
            capture_output=True, text=True, timeout=60,
        )
        self.assertNotEqual(bad_c.returncode, 0)
        self.assertIn("error", json.loads(bad_c.stdout))

        # 3) window_edger .rds (now GRanges) and .tsv handoff into chip_annotate.R
        we_rds = os.path.join(self.work, "we_out", "dba.rds")
        we_tsv = os.path.join(self.work, "we_out", "diff_window_edger_regions.tsv")
        gtf_p = os.path.join(self.work, "synth.gtf")
        if os.path.isfile(we_rds) and os.path.isfile(we_tsv) and os.path.isfile(gtf_p):
            ann_script = os.path.join(CHIP_PLUGIN, "skills", "chromatin-diff-annotation", "scripts", "chip_annotate.R")
            for target_in in (we_rds, we_tsv):
                ap = subprocess.run(
                    [rscript, ann_script, "--input", target_in, "--gtf", gtf_p],
                    capture_output=True, text=True, timeout=90,
                )
                self.assertEqual(ap.returncode, 0, f"input={target_in}\nSTDOUT:\n{ap.stdout}\nSTDERR:\n{ap.stderr}")
                ares = json.loads(ap.stdout)
                self.assertGreaterEqual(ares["n_peaks"], 2)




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
