"""End-to-end unit and contract tests for the bulk-rna-seq plugin (toolPrefix: rna):
  - rna_inspect (matrix observations, sample alignment, additive design rank)
  - rna_qc (library sizes, PCA, correlation heatmap, outlier flagging)
  - rna_compare (multi-contrast DEG integration, shared_up/down/discordant)
  - rna_ora (hypergeometric ORA with explicit background universe)
  - rna_gsea (pre-ranked GSEA ES/NES/FDR + leading-edge + curves)
  - rna_pathway_score (single-sample z-score pathway activity + group tests)
"""

from __future__ import annotations

import json
import random
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
RNA_PLUGIN = REPO_ROOT / "resources" / "plugins" / "bulk-rna-seq"
RNA_SCRIPTS = RNA_PLUGIN / "skills" / "rnaseq-workflow" / "scripts"


def _run_json(cmd: list[str]) -> dict:
    proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
    return json.loads(proc.stdout)


class TestBulkRnaSeqPlugin(unittest.TestCase):
    def test_plugin_layout_and_icon(self) -> None:
        self.assertTrue((RNA_PLUGIN / "phi-package.yaml").is_file())
        self.assertTrue((RNA_PLUGIN / "icon.svg").is_file())
        self.assertTrue((RNA_PLUGIN / "agents" / "BulkRnaSeq.md").is_file())
        self.assertTrue((RNA_PLUGIN / "skills" / "rnaseq-workflow" / "SKILL.md").is_file())
        for reserved in ("wrappers", "mcp", "orchestrator"):
            self.assertFalse((RNA_PLUGIN / reserved).exists())

    def test_rna_inspect_reports_integer_tpm_without_inferring_its_origin(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            matrix = Path(tmp) / "rounded-tpm.tsv"
            matrix.write_text("gene\tS1\tS2\nA\t250000\t650000\nB\t750000\t350000\n", encoding="utf-8")
            result = _run_json([sys.executable, str(RNA_SCRIPTS / "rna_inspect.py"), "--matrix", str(matrix)])

        self.assertNotIn("inferred_kind", result["matrix"])
        self.assertNotIn("ready_steps", result)
        self.assertTrue(result["matrix"]["all_nonnegative_integers"])
        self.assertEqual(result["matrix"]["median_col_sum"], 1_000_000)

    def test_rna_inspect_checks_additive_design_on_matrix_samples(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            matrix = tmp_dir / "matrix.tsv"
            matrix.write_text("gene\tS1\tS2\tS3\tS4\nA\t1\t2\t3\t4\n", encoding="utf-8")
            metadata = tmp_dir / "metadata.tsv"
            command = [
                sys.executable,
                str(RNA_SCRIPTS / "rna_inspect.py"),
                "--matrix",
                str(matrix),
                "--metadata",
                str(metadata),
                "--batch_col",
                "batch",
            ]
            metadata.write_text(
                "sample\tcondition\tbatch\nS1\tA\tX\nS2\tB\tX\nS3\tC\tY\nS4\tC\tZ\nextra\tB\tY\n",
                encoding="utf-8",
            )
            result = _run_json(command)
            self.assertEqual(result["metadata"]["extra_metadata_samples"], ["extra"])
            design = result["metadata"]["batch_collinearity"]
            self.assertTrue(design["confounded"])
            self.assertEqual((design["rank"], design["n_columns"]), (4, 5))

            metadata.write_text(
                "sample\tcondition\tbatch\nS1\tA\tX\nS2\tB\tX\nS3\tA\tY\nS4\tB\tY\n",
                encoding="utf-8",
            )
            design = _run_json(command)["metadata"]["batch_collinearity"]
            self.assertFalse(design["confounded"])
            self.assertEqual((design["rank"], design["n_columns"]), (3, 3))

            for invalid_rows in (
                "S1\tA\tX\nS2\tB\tX\nS3\tA\tY\n",  # Missing matrix sample
                "S1\tA\tX\nS2\tB\tX\nS3\tA\tY\nS4\tB\tY\nS4\tB\tY\n",  # Duplicate sample ID
                "S1\tA\tX\nS2\tB\tX\nS3\tA\tY\nS4\tB\t \n",  # Blank batch label
                "S1\tA\tX\nS2\tA\tX\nS3\tA\tY\nS4\tA\tY\n",  # Single condition
            ):
                with self.subTest(metadata=invalid_rows):
                    metadata.write_text("sample\tcondition\tbatch\n" + invalid_rows, encoding="utf-8")
                    result = _run_json(command)
                    self.assertNotIn("batch_collinearity", result["metadata"])
                    self.assertTrue(any("Additive design unchecked" in warning for warning in result["warnings"]))

    def test_rna_inspect_and_qc(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            rng = random.Random(101)
            samples = [f"T{i}" for i in range(4)] + [f"C{i}" for i in range(4)]
            lines = ["gene\t" + "\t".join(samples)]
            for g in range(60):
                if g < 15:
                    vals = [rng.randint(400, 600) for _ in range(4)] + [rng.randint(20, 60) for _ in range(4)]
                else:
                    vals = [rng.randint(80, 140) for _ in range(8)]
                lines.append(f"G{g:03d}\t" + "\t".join(str(v) for v in vals))
            mat_path = tmp_dir / "counts.tsv"
            mat_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

            # Confounded batch == condition on purpose to test warning
            meta_lines = ["sample\tcondition\tbatch"] + [
                f"{s}\t{'treated' if i < 4 else 'control'}\t{'B1' if i < 4 else 'B2'}"
                for i, s in enumerate(samples)
            ]
            meta_path = tmp_dir / "meta.tsv"
            meta_path.write_text("\n".join(meta_lines) + "\n", encoding="utf-8")

            insp = _run_json(
                [
                    sys.executable,
                    str(RNA_SCRIPTS / "rna_inspect.py"),
                    "--matrix",
                    str(mat_path),
                    "--metadata",
                    str(meta_path),
                    "--group_col",
                    "condition",
                    "--batch_col",
                    "batch",
                ]
            )
            self.assertTrue(insp["matrix"]["all_nonnegative_integers"])
            self.assertTrue(insp["metadata"]["batch_collinearity"]["confounded"])
            self.assertTrue(any("CONFOUNDED" in w for w in insp["warnings"]))

            qc_dir = tmp_dir / "qc_out"
            qc = _run_json(
                [
                    sys.executable,
                    str(RNA_SCRIPTS / "rna_qc.py"),
                    "--input",
                    str(mat_path),
                    "--metadata",
                    str(meta_path),
                    "--group_col",
                    "condition",
                    "--top_var",
                    "50",
                    "--output_dir",
                    str(qc_dir),
                ]
            )
            self.assertEqual(qc["n_samples"], 8)
            self.assertTrue((qc_dir / "sample-qc.tsv").is_file())
            self.assertTrue((qc_dir / "qc-pca.png").is_file())
            self.assertTrue((qc_dir / "qc-correlation-heatmap.png").is_file())

    def test_rna_compare_ora_gsea_and_pathway_score(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_dir = Path(tmp)
            rng = random.Random(7)

            # Build 80-gene DE tables for two contrasts
            de1_lines = ["gene\tlog2FoldChange\tstat\tpvalue\tpadj"]
            de2_lines = ["gene\tlog2FoldChange\tstat\tpvalue\tpadj"]
            for i in range(80):
                g = f"GENE{i:02d}"
                if i < 12:
                    # Strongly upregulated in both contrasts (Pathway_Up)
                    de1_lines.append(f"{g}\t{2.5 + rng.uniform(0, 1):.3f}\t{6.0 + rng.uniform(0, 2):.3f}\t1e-8\t1e-6")
                    de2_lines.append(f"{g}\t{2.1 + rng.uniform(0, 1):.3f}\t{5.2 + rng.uniform(0, 2):.3f}\t1e-7\t1e-5")
                elif i < 20:
                    # Strongly downregulated in both (Pathway_Down)
                    de1_lines.append(f"{g}\t{-2.4 - rng.uniform(0, 1):.3f}\t{-5.5 - rng.uniform(0, 2):.3f}\t1e-7\t1e-5")
                    de2_lines.append(f"{g}\t{-2.0 - rng.uniform(0, 1):.3f}\t{-4.8 - rng.uniform(0, 2):.3f}\t1e-6\t1e-4")
                elif i == 20:
                    # Discordant gene
                    de1_lines.append(f"{g}\t2.2\t5.0\t1e-6\t1e-4")
                    de2_lines.append(f"{g}\t-2.1\t-4.9\t1e-6\t1e-4")
                else:
                    fc = rng.uniform(-0.4, 0.4)
                    de1_lines.append(f"{g}\t{fc:.3f}\t{fc * 2:.3f}\t0.45\t0.85")
                    de2_lines.append(f"{g}\t{-fc:.3f}\t{-fc * 2:.3f}\t0.50\t0.88")
            de1 = tmp_dir / "drugA.tsv"
            de2 = tmp_dir / "drugB.tsv"
            de1.write_text("\n".join(de1_lines) + "\n", encoding="utf-8")
            de2.write_text("\n".join(de2_lines) + "\n", encoding="utf-8")

            # 1. rna_compare
            cmp_dir = tmp_dir / "cmp_out"
            cmp_res = _run_json(
                [
                    sys.executable,
                    str(RNA_SCRIPTS / "rna_compare.py"),
                    "--inputs",
                    f"DrugA={de1}",
                    f"DrugB={de2}",
                    "--output_dir",
                    str(cmp_dir),
                ]
            )
            self.assertEqual(cmp_res["n_shared_up_all"], 12)
            self.assertEqual(cmp_res["n_shared_down_all"], 8)
            self.assertEqual(cmp_res["n_discordant"], 1)
            self.assertTrue((cmp_dir / "multi-contrast-comparison.png").is_file())

            # GMT with enriched up, enriched down, and background random pathway
            gmt_path = tmp_dir / "hallmark.gmt"
            gmt_path.write_text(
                "HALLMARK_UP\tdesc\t" + "\t".join(f"GENE{i:02d}" for i in range(12)) + "\n"
                "HALLMARK_DOWN\tdesc\t" + "\t".join(f"GENE{i:02d}" for i in range(12, 20)) + "\n"
                "HALLMARK_NOISE\tdesc\t" + "\t".join(f"GENE{i:02d}" for i in range(30, 42)) + "\n",
                encoding="utf-8",
            )

            # 2. rna_ora (upregulated)
            ora_dir = tmp_dir / "ora_out"
            ora_res = _run_json(
                [
                    sys.executable,
                    str(RNA_SCRIPTS / "rna_ora.py"),
                    "--de_table",
                    str(de1),
                    "--gmt",
                    str(gmt_path),
                    "--direction",
                    "up",
                    "--output_dir",
                    str(ora_dir),
                ]
            )
            self.assertEqual(ora_res["n_universe"], 80)
            self.assertGreaterEqual(ora_res["n_significant"], 1)
            self.assertEqual(ora_res["top_pathways"][0]["gene_set"], "HALLMARK_UP")
            self.assertTrue((ora_dir / "ora-dotplot.png").is_file())

            # 3. rna_gsea (pre-ranked)
            gsea_dir = tmp_dir / "gsea_out"
            gsea_res = _run_json(
                [
                    sys.executable,
                    str(RNA_SCRIPTS / "rna_gsea.py"),
                    "--de_table",
                    str(de1),
                    "--gmt",
                    str(gmt_path),
                    "--permutations",
                    "200",
                    "--output_dir",
                    str(gsea_dir),
                ]
            )
            self.assertGreaterEqual(gsea_res["n_significant"], 2)
            by_set = {p["gene_set"]: p for p in gsea_res["top_pathways"]}
            self.assertGreater(by_set["HALLMARK_UP"]["nes"], 1.0)
            self.assertLess(by_set["HALLMARK_DOWN"]["nes"], -1.0)
            self.assertTrue((gsea_dir / "gsea-curves.png").is_file())

            # 4. rna_pathway_score
            samples = [f"T{i}" for i in range(4)] + [f"C{i}" for i in range(4)]
            expr_lines = ["gene\t" + "\t".join(samples)]
            for i in range(50):
                if i < 12:
                    vals = [rng.uniform(10, 12) for _ in range(4)] + [rng.uniform(2, 4) for _ in range(4)]
                elif i < 20:
                    vals = [rng.uniform(2, 4) for _ in range(4)] + [rng.uniform(10, 12) for _ in range(4)]
                else:
                    vals = [rng.uniform(5, 7) for _ in range(8)]
                expr_lines.append(f"GENE{i:02d}\t" + "\t".join(f"{v:.3f}" for v in vals))
            expr_path = tmp_dir / "logexpr.tsv"
            expr_path.write_text("\n".join(expr_lines) + "\n", encoding="utf-8")
            meta_path = tmp_dir / "meta.tsv"
            meta_path.write_text(
                "sample\tcondition\n" + "\n".join(f"{s}\t{'T' if i < 4 else 'C'}" for i, s in enumerate(samples)) + "\n",
                encoding="utf-8",
            )
            ps_dir = tmp_dir / "ps_out"
            ps_res = _run_json(
                [
                    sys.executable,
                    str(RNA_SCRIPTS / "rna_pathway_score.py"),
                    "--input",
                    str(expr_path),
                    "--gmt",
                    str(gmt_path),
                    "--metadata",
                    str(meta_path),
                    "--output_dir",
                    str(ps_dir),
                ]
            )
            self.assertEqual(ps_res["n_pathways_scored"], 3)
            self.assertTrue((ps_dir / "pathway-activity-scores.tsv").is_file())
            self.assertTrue((ps_dir / "pathway-group-tests.tsv").is_file())
            self.assertTrue((ps_dir / "pathway-activity-heatmap.png").is_file())

    def test_04_nine_quadrant_cross_modal_integration(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            rna_tsv = tmp_path / "rna_de.tsv"
            atac_tsv = tmp_path / "atac_peaks.tsv"
            rna_rows = [
                "gene\tlog2FoldChange\tpadj",
                "TP53\t2.4\t1e-6",
                "CDKN1A\t1.9\t2e-5",
                "MYC\t-2.1\t5e-6",
                "CDK4\t-1.6\t1e-4",
                "FOXO3\t1.8\t3e-4",
                "GAPDH\t0.1\t0.85",
                "ACTB\t-0.2\t0.70",
                "BCL2\t0.2\t0.65",
            ]
            atac_rows = [
                "peak_id\tgene_name\tFold\tFDR\tdistanceToTSS",
                "p1\tTP53\t1.5\t0.001\t120",
                "p2\tTP53\t0.4\t0.40\t45000",
                "p3\tCDKN1A\t1.1\t0.004\t300",
                "p4\tMYC\t-1.4\t0.002\t80",
                "p5\tCDK4\t-0.9\t0.01\t1500",
                "p6\tFOXO3\t-1.2\t0.005\t210",
                "p7\tGAPDH\t0.1\t0.90\t50",
                "p8\tACTB\t-0.1\t0.80\t90",
                "p9\tBCL2\t1.3\t0.002\t600",
            ]
            rna_tsv.write_text("\n".join(rna_rows) + "\n", encoding="utf-8")
            atac_tsv.write_text("\n".join(atac_rows) + "\n", encoding="utf-8")

            nq_dir = tmp_path / "nine_quadrant"
            nq_res = _run_json(
                [
                    sys.executable,
                    "-B",
                    str(RNA_SCRIPTS / "rna_nine_quadrant.py"),
                    "--rna_de",
                    str(rna_tsv),
                    "--other_de",
                    str(atac_tsv),
                    "--other_label",
                    "ATAC",
                    "--peak_agg",
                    "nearest_tss",
                    "--output_dir",
                    str(nq_dir),
                ]
            )
            self.assertEqual(nq_res["tool"], "rna_nine_quadrant")
            self.assertEqual(nq_res["peak_agg"], "nearest_tss")
            self.assertEqual(nq_res["n_shared_features"], 8)
            counts = nq_res["quadrant_counts"]
            self.assertEqual(counts["Q1_rna_up_other_up"], 2)
            self.assertEqual(counts["Q9_rna_down_other_down"], 2)
            self.assertEqual(counts["Q7_rna_up_other_down"], 1)
            self.assertEqual(counts["Q2_rna_ns_other_up"], 1)
            self.assertEqual(counts["Q5_rna_ns_other_ns"], 2)
            self.assertTrue((nq_dir / "nine-quadrant-genes.tsv").is_file())
            self.assertTrue((nq_dir / "nine-quadrant-summary.tsv").is_file())
            self.assertTrue((nq_dir / "nine-quadrant-plot.png").is_file())
            self.assertTrue((nq_dir / "nine-quadrant-plot.png.phi-artifact.json").is_file())

    def test_05_tximport_and_batch_correct(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            # 1) Build tx2gene + 6 Salmon quant.sf across 2 batches x 2 conditions
            tx2gene = tmp_path / "tx2gene.tsv"
            tx2gene.write_text(
                "transcript_id\tgene_id\n"
                "ENST000001.2\tENSG000001\n"
                "ENST000002.1\tENSG000001\n"
                "ENST000003.4\tENSG000002\n"
                "ENST000004.1\tENSG000003\n"
                "ENST000005.1\tENSG000004\n"
                "ENST000006.1\tENSG000005\n"
                "ENST000007.1\tENSG000006\n",
                encoding="utf-8",
            )
            qroot = tmp_path / "quants"
            samples = ["B1_Ctrl1", "B1_Treat1", "B1_Ctrl2", "B2_Ctrl3", "B2_Treat2", "B2_Treat3"]
            meta_rows = ["sample\tcondition\tbatch"]
            for sname in samples:
                sdir = qroot / sname
                sdir.mkdir(parents=True, exist_ok=True)
                is_treat = "Treat" in sname
                is_b2 = sname.startswith("B2_")
                meta_rows.append(f"{sname}\t{'treat' if is_treat else 'ctrl'}\t{'B2' if is_b2 else 'B1'}")
                b_mult = 2.4 if is_b2 else 1.0
                # Isoform switch in ENSG000001 + biological elevation in ENSG000002
                rows = [
                    "Name\tLength\tEffectiveLength\tTPM\tNumReads",
                    f"ENST000001.2|ENSG000001.1\t2000\t1800\t{400.0 if is_treat else 100.0}\t{b_mult * (420 if is_treat else 105):.1f}",
                    f"ENST000002.1|ENSG000001.1\t800\t600\t{50.0 if is_treat else 350.0}\t{b_mult * (20 if is_treat else 130):.1f}",
                    f"ENST000003.4\t1500\t1300\t{900.0 if is_treat else 150.0}\t{b_mult * (800 if is_treat else 120):.1f}",
                    f"ENST000004.1\t1200\t1000\t200.0\t{b_mult * (450 if is_b2 else 160):.1f}",
                    f"ENST000005.1\t1000\t850\t220.0\t{b_mult * (120 if is_b2 else 360):.1f}",
                    f"ENST000006.1\t1100\t900\t180.0\t{b_mult * (300 if is_b2 else 140):.1f}",
                    f"ENST000007.1\t1400\t1200\t210.0\t{b_mult * (110 if is_b2 else 320):.1f}",
                ]
                (sdir / "quant.sf").write_text("\n".join(rows) + "\n", encoding="utf-8")

            tx_out = tmp_path / "tximport_out"
            tx_res = _run_json([
                sys.executable, "-B", str(RNA_SCRIPTS / "rna_tximport.py"),
                "--quant_dir", str(qroot),
                "--tx2gene", str(tx2gene),
                "--counts_from_abundance", "lengthScaledTPM",
                "--output_dir", str(tx_out),
            ])
            self.assertEqual(tx_res["tool"], "rna_tximport")
            self.assertEqual(tx_res["quant_format"], "salmon")
            self.assertEqual(tx_res["n_samples"], 6)
            self.assertEqual(tx_res["n_genes"], 6)
            self.assertEqual(tx_res["n_transcripts_mapped"], 7)
            self.assertTrue((tx_out / "gene_counts.tsv").is_file())
            self.assertTrue((tx_out / "gene_tpm.tsv").is_file())
            self.assertTrue((tx_out / "gene_counts.tsv.phi-artifact.json").is_file())

            # 2) Run ComBat batch correction on synthetic batch-shifted log matrix
            rng = random.Random(2026)
            bc_lines = ["gene\t" + "\t".join(samples)]
            for gi in range(30):
                vals = []
                for sname in samples:
                    is_treat = "Treat" in sname
                    is_b2 = sname.startswith("B2_")
                    bio = 3.0 if (gi < 8 and is_treat) else 0.0
                    batch_shift = 4.5 if (is_b2 and gi % 2 == 0) else (-4.0 if is_b2 else 0.0)
                    vals.append(f"{8.0 + bio + batch_shift + rng.uniform(-0.25, 0.25):.4f}")
                bc_lines.append(f"G{gi:02d}\t" + "\t".join(vals))
            log_mat = tmp_path / "log_batch_expr.tsv"
            log_mat.write_text("\n".join(bc_lines) + "\n", encoding="utf-8")
            meta_tsv = tmp_path / "batch_meta.tsv"
            meta_tsv.write_text("\n".join(meta_rows) + "\n", encoding="utf-8")

            bc_out = tmp_path / "combat_out"
            bc_res = _run_json([
                sys.executable, "-B", str(RNA_SCRIPTS / "rna_batch_correct.py"),
                "--input", str(log_mat),
                "--metadata", str(meta_tsv),
                "--batch_col", "batch",
                "--group_col", "condition",
                "--input_scale", "log",
                "--output_dir", str(bc_out),
            ])
            self.assertEqual(bc_res["tool"], "rna_batch_correct")
            self.assertLess(bc_res["metrics_after"]["pc1_batch_r2"], 0.15)
            self.assertLess(bc_res["metrics_after"]["pc1_batch_r2"], bc_res["metrics_before"]["pc1_batch_r2"])
            self.assertGreater(bc_res["metrics_after"]["pc1_group_r2"], 0.7)
            self.assertTrue((bc_out / "batch_corrected_log_expr.tsv").is_file())
            self.assertTrue((bc_out / "batch_pca_before_after.png").is_file())

    def test_06_fetch_genesets_gmt_and_collectri_offline(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            fetch_dir = tmp_path / "genesets_cache"

            # 1) Offline MSigDB-like GMT + SHA-256 repeat cache
            raw_gmt = tmp_path / "h.all.v2024.1.Hs.symbols.gmt"
            raw_gmt.write_text(
                "HALLMARK_P53_PATHWAY\thttp://example.org\tTP53\tCDKN1A\tMDM2\tBAX\tBBC3\n"
                "HALLMARK_MYC_TARGETS\thttp://example.org\tMYC\tODC1\tCDK4\tLDHA\tNPM1\n",
                encoding="utf-8",
            )
            res_gmt1 = _run_json([
                sys.executable, "-B", str(RNA_SCRIPTS / "rna_fetch_genesets.py"),
                "--collection", "hallmark",
                "--species", "human",
                "--source_url", raw_gmt.as_uri(),
                "--output_dir", str(fetch_dir),
            ])
            self.assertEqual(res_gmt1["tool"], "rna_fetch_genesets")
            self.assertEqual(res_gmt1["format"], "gmt")
            self.assertEqual(res_gmt1["n_sets"], 2)
            self.assertFalse(res_gmt1["cached"])
            self.assertTrue(Path(res_gmt1["output_path"]).is_file())

            res_gmt2 = _run_json([
                sys.executable, "-B", str(RNA_SCRIPTS / "rna_fetch_genesets.py"),
                "--collection", "hallmark",
                "--species", "human",
                "--output_dir", str(fetch_dir),
            ])
            self.assertTrue(res_gmt2["cached"])

            # 2) Offline OmniPath CollecTRI TSV -> weight conversion -> rna_regulon
            raw_col = tmp_path / "omnipath_collectri.tsv"
            raw_col.write_text(
                "source_genesymbol\ttarget_genesymbol\tis_inhibition\tis_stimulation\n"
                "TP53\tCDKN1A\t0\t1\n"
                "TP53\tMDM2\t0\t1\n"
                "TP53\tBAX\t0\t1\n"
                "TP53\tBIRC5\t1\t0\n"
                "MYC\tODC1\t0\t1\n"
                "MYC\tCDK4\t0\t1\n"
                "MYC\tLDHA\t0\t1\n"
                "MYC\tCDKN1B\t1\t0\n",
                encoding="utf-8",
            )
            res_col = _run_json([
                sys.executable, "-B", str(RNA_SCRIPTS / "rna_fetch_genesets.py"),
                "--collection", "collectri",
                "--species", "human",
                "--source_url", raw_col.as_uri(),
                "--output_dir", str(fetch_dir),
            ])
            self.assertEqual(res_col["format"], "tsv")
            self.assertEqual(res_col["n_sets"], 2)
            self.assertEqual(res_col["n_entries"], 8)
            self.assertTrue(Path(res_col["output_path"] + ".phi-artifact.json").is_file())

            # Chain into rna_regulon on DE table
            de_tsv = tmp_path / "de_for_reg.tsv"
            de_tsv.write_text(
                "gene\tlog2FoldChange\tstat\tpadj\n"
                "CDKN1A\t2.5\t6.0\t1e-6\n"
                "MDM2\t2.1\t5.0\t1e-5\n"
                "BAX\t1.8\t4.2\t5e-5\n"
                "BIRC5\t-1.9\t-4.5\t3e-5\n"
                "ODC1\t-1.6\t-3.8\t2e-4\n"
                "CDK4\t-1.4\t-3.2\t5e-4\n"
                "LDHA\t-1.2\t-2.9\t1e-3\n"
                "CDKN1B\t1.5\t3.4\t3e-4\n",
                encoding="utf-8",
            )
            reg_out = tmp_path / "reg_out"
            reg_res = _run_json([
                sys.executable, "-B", str(RNA_SCRIPTS / "rna_regulon.py"),
                "--input", str(de_tsv),
                "--network", res_col["output_path"],
                "--method", "ulm",
                "--min_targets", "3",
                "--output_dir", str(reg_out),
            ])
            self.assertGreaterEqual(len(reg_res["top_regulons"]), 2)


if __name__ == "__main__":
    unittest.main()
