#!/usr/bin/env python3
"""Unit & integration tests for Stage 3:
- 3.1/3.3: scripts/lib/scientific_context_gate.py (valueSemantics, pseudoreplication, genomeBuild, ancestry equity)
- 3.2: resources/plugins/clinical/skills/clinical-cohort-survival/scripts/clin_deidentify.py (offline PHI scan & de-ID)
- 3.5: scripts/build-catalog-graph.mjs + docs/catalog-graph.json (EDAM workflow transition graph)
"""
from __future__ import annotations

import csv
import datetime
import json
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts/lib"))

import scientific_context_gate as scg  # noqa: E402

CLIN_DEID = ROOT / "resources/plugins/clinical/skills/clinical-cohort-survival/scripts/clin_deidentify.R"
CATALOG_GRAPH = ROOT / "docs/catalog-graph.json"


def _has_r_deps(pkgs: tuple[str, ...]) -> bool:
    if shutil.which("Rscript") is None:
        return False
    expr = "all(vapply(c(" + ",".join(f"'{p}'" for p in pkgs) + "), requireNamespace, logical(1), quietly=TRUE))"
    proc = subprocess.run(["Rscript", "-e", f"quit(status = if ({expr}) 0 else 1)"], capture_output=True, text=True)
    return proc.returncode == 0


HAS_R_DEID = _has_r_deps(("jsonlite", "openssl", "data.table"))


class TestScientificContextGates(unittest.TestCase):
    def _make_sidecar(self, path: Path, ctx: dict) -> None:
        path.write_text("gene\tS1\tS2\nTP53\t10\t20\n", encoding="utf-8")
        sidecar = Path(str(path) + ".phi-artifact.json")
        sidecar.write_text(
            json.dumps(
                {
                    "contractVersion": "1.0.0",
                    "kind": "table",
                    "file": path.name,
                    "mediaType": "text/tab-separated-values",
                    "title": "Test table",
                    "provenance": {"createdAt": "2026-12-05T00:00:00Z", "tool": "test"},
                    "x-scientificContext": ctx,
                }
            ),
            encoding="utf-8",
        )

    def test_blocks_log_transformed_matrix_in_count_de(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            mat = Path(tmp) / "expr.tsv"
            self._make_sidecar(mat, {"valueSemantics": "log_transformed"})
            with self.assertRaises(scg.PreconditionError) as cm:
                scg.assert_value_semantics(mat, ["raw_counts"], tool_name="bulk_deseq2")
            self.assertEqual(cm.exception.code, "VALUE_SEMANTICS_MISMATCH")

            # Raw counts passes cleanly
            self._make_sidecar(mat, {"valueSemantics": "raw_counts"})
            self.assertEqual(scg.assert_value_semantics(mat, ["raw_counts"]), "raw_counts")

    def test_blocks_unmodeled_donor_pseudoreplication(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            mat = Path(tmp) / "samples.tsv"
            self._make_sidecar(mat, {"donorBySample": {"S1": "P01", "S2": "P01", "S3": "P02"}})
            with self.assertRaises(scg.PreconditionError) as cm:
                scg.assert_no_unmodeled_pseudoreplication(mat, donor_col_specified=False)
            self.assertEqual(cm.exception.code, "UNMODELED_PSEUDOREPLICATION")

            # Passes when donor clustering/random-effect is explicitly specified
            res = scg.assert_no_unmodeled_pseudoreplication(mat, donor_col_specified=True)
            self.assertTrue(res["checked"])
            self.assertEqual(res["repeated_donors"], {"P01": 2})

    def test_blocks_mixed_genome_builds_and_audits_ancestry(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            a = Path(tmp) / "a.tsv"
            b = Path(tmp) / "b.tsv"
            self._make_sidecar(a, {"genomeBuild": "hg19"})
            self._make_sidecar(b, {"genomeBuild": "GRCh38"})
            with self.assertRaises(scg.PreconditionError) as cm:
                scg.assert_genome_build_match([a, b])
            self.assertEqual(cm.exception.code, "GENOME_BUILD_MISMATCH")

            # Harmonized GRCh38 passes
            self._make_sidecar(a, {"genomeBuild": "hg38"})
            self.assertEqual(scg.assert_genome_build_match([a, b]), "GRCh38")

            # Ancestry equity audit
            matched = scg.audit_ancestry_equity("East Asian", "EAS")
            self.assertEqual(matched["status"], "MATCHED")
            mismatch = scg.audit_ancestry_equity("EAS", "EUR")
            self.assertEqual(mismatch["status"], "MISMATCH_RISK")
            self.assertIn("PRS-CSx", mismatch["warning"])


class TestClinicalDeidentify(unittest.TestCase):
    @unittest.skipUnless(HAS_R_DEID, "Rscript with jsonlite and openssl required for clin_deidentify.R")
    def test_offline_phi_scan_and_interval_preserving_deidentification(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            raw = tdir / "raw_cohort.csv"
            raw.write_text(
                "住院号,姓名,身份证号,手机号,入院日期,随访日期,OS_event,age\n"
                "H001234,张三,110101198001011234,13800138000,2020-01-10,2021-01-10,1,62\n"
                "H005678,李四,31010119750505432X,13912345678,2020-03-01,2022-03-01,0,58\n",
                encoding="utf-8",
            )

            # 1. check_only gate catches PHI
            chk = subprocess.run(
                ["Rscript", str(CLIN_DEID), "--clinical", str(raw), "--check_only"],
                cwd=str(tdir),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(chk.returncode, 0, chk.stderr)
            chk_res = json.loads(chk.stdout)
            self.assertTrue(chk_res["phi_detected"])
            self.assertFalse(chk_res["safe_to_model"])
            self.assertIn("身份证号", chk_res["direct_identifier_columns"])
            self.assertIn("手机号", chk_res["direct_identifier_columns"])

            # 2. De-identify while preserving exact survival follow-up interval
            clean = tdir / "clean_cohort.csv"
            deid = subprocess.run(
                [
                    "Rscript",
                    str(CLIN_DEID),
                    "--clinical",
                    str(raw),
                    "--output",
                    str(clean),
                ],
                cwd=str(tdir),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(deid.returncode, 0, deid.stderr)
            res = json.loads(deid.stdout)
            self.assertTrue(res["phi_detected"])
            self.assertTrue(clean.is_file())
            self.assertTrue(Path(str(clean) + ".phi-artifact.json").is_file())

            with clean.open("r", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh))
            self.assertEqual(len(rows), 2)
            # Direct name / ID card / phone columns removed
            for forbidden in ("姓名", "身份证号", "手机号"):
                self.assertNotIn(forbidden, rows[0])
            # MRN pseudonymized
            self.assertTrue(rows[0]["住院号"].startswith("SUBJ_"))
            # Dates shifted consistently per patient so exact follow-up interval is preserved
            d1_in = datetime.date.fromisoformat(rows[0]["入院日期"])
            d1_fu = datetime.date.fromisoformat(rows[0]["随访日期"])
            self.assertEqual((d1_fu - d1_in).days, 366)  # 2020 is leap year
            self.assertNotEqual(rows[0]["入院日期"], "2020-01-10")


class TestEdamCatalogGraph(unittest.TestCase):
    def test_catalog_graph_covers_all_25_plugins_stage0_fetch_and_multihop_paths(self) -> None:
        self.assertTrue(CATALOG_GRAPH.is_file(), "docs/catalog-graph.json must be generated")
        graph = json.loads(CATALOG_GRAPH.read_text(encoding="utf-8"))
        self.assertEqual(graph["stats"]["pluginNodes"], 25)
        self.assertEqual(graph["stats"]["wrapperNodes"], 29)
        self.assertGreater(graph["stats"]["totalEdges"], 100)

        vocab = set(graph["edamVocabulary"].keys())
        for node in graph["nodes"]:
            for tok in node["inputs"] + node["outputs"]:
                self.assertIn(tok, vocab, f"Undefined EDAM token {tok!r} on node {node['id']}")

        # Verify Stage 0 -> Stage 1 -> Stage 2 multi-hop transitions
        adj: dict[str, set[str]] = {}
        for e in graph["edges"]:
            adj.setdefault(e["from"], set()).add(e["to"])

        # Stage 0 public accession downloaders -> upstream workflows -> downstream plugins
        self.assertIn("wrapper:nf-core/rnaseq", adj["wrapper:nf-core/fetchngs"])
        self.assertIn("wrapper:nf-core/taxprofiler", adj["wrapper:nf-core/fetchngs"])
        self.assertIn("wrapper:nf-core/taxprofiler", adj["wrapper:local/sra-fastq-fetch"])
        self.assertIn("plugin:metagenomics", adj["wrapper:nf-core/taxprofiler"])
        self.assertIn("plugin:metagenomics", adj["wrapper:nf-core/funcscan"])
        self.assertIn("wrapper:nf-core/viralrecon", adj["wrapper:nf-core/fetchngs"])
        self.assertIn("wrapper:nf-core/viralrecon", adj["wrapper:local/sra-fastq-fetch"])
        self.assertIn("plugin:metagenomics", adj["wrapper:nf-core/viralrecon"])
        self.assertIn("wrapper:nf-core/quantms", adj["wrapper:nf-core/fetchngs"])
        self.assertIn("plugin:proteomics", adj["wrapper:nf-core/quantms"])
        self.assertIn("wrapper:nf-core/metaboigniter", adj["wrapper:nf-core/fetchngs"])
        self.assertIn("plugin:metabolomics", adj["wrapper:nf-core/metaboigniter"])
        self.assertIn("plugin:multi-omics", adj["wrapper:nf-core/metaboigniter"])
        self.assertIn("plugin:spatial-transcriptomics", adj["wrapper:nf-core/sopa"])
        self.assertIn("wrapper:nf-core/scrnaseq", adj["wrapper:local/sra-fastq-fetch"])
        self.assertIn("wrapper:nf-core/sarek", adj["wrapper:local/sra-fastq-fetch"])
        self.assertIn("wrapper:nf-core/cutandrun", adj["wrapper:nf-core/fetchngs"])
        self.assertIn("wrapper:nf-core/cutandrun", adj["wrapper:local/sra-fastq-fetch"])
        self.assertIn("plugin:chromatin-profiling", adj["wrapper:nf-core/cutandrun"])
        self.assertIn("wrapper:nf-core/hic", adj["wrapper:nf-core/fetchngs"])
        self.assertIn("wrapper:nf-core/hic", adj["wrapper:local/sra-fastq-fetch"])
        self.assertIn("plugin:chromatin-profiling", adj["wrapper:nf-core/hic"])
        self.assertIn("wrapper:nf-core/smrnaseq", adj["wrapper:nf-core/fetchngs"])
        self.assertIn("wrapper:nf-core/smrnaseq", adj["wrapper:local/sra-fastq-fetch"])
        self.assertIn("plugin:bulk-rna-seq", adj["wrapper:nf-core/smrnaseq"])
        self.assertIn("plugin:multi-omics", adj["wrapper:nf-core/smrnaseq"])
        self.assertIn("wrapper:nf-core/hlatyping", adj["wrapper:nf-core/fetchngs"])
        self.assertIn("plugin:immunoinformatics", adj["wrapper:nf-core/hlatyping"])
        self.assertIn("wrapper:nf-core/epitopeprediction", adj["wrapper:nf-core/sarek"])
        self.assertIn("wrapper:nf-core/epitopeprediction", adj["wrapper:nf-core/hlatyping"])
        self.assertIn("plugin:immunoinformatics", adj["wrapper:nf-core/epitopeprediction"])
        self.assertIn("wrapper:nf-core/nanoseq", adj["wrapper:nf-core/fetchngs"])
        self.assertIn("wrapper:nf-core/nanoseq", adj["wrapper:local/sra-fastq-fetch"])
        self.assertIn("plugin:bulk-rna-seq", adj["wrapper:nf-core/nanoseq"])
        self.assertIn("plugin:genomics", adj["wrapper:nf-core/nanoseq"])
        self.assertIn("plugin:clinical-germline", adj["wrapper:nf-core/nanoseq"])
        self.assertIn("plugin:methylation", adj["wrapper:nf-core/nanoseq"])
        self.assertIn("plugin:computational-pathology", adj["wrapper:local/wsi-tiling"])

        # Existing cross-plugin chains
        self.assertIn("plugin:genomics", adj["wrapper:nf-core/sarek"])
        self.assertIn("plugin:genomics", adj["wrapper:nf-core/oncoanalyser"])
        self.assertIn("plugin:immunoinformatics", adj["plugin:genomics"])
        self.assertIn("plugin:mendelian-randomization", adj["plugin:statistical-genetics"])
        self.assertIn("plugin:molecular-cloning", adj["plugin:protein-design"])
        self.assertIn("plugin:wetlab-assay", adj["plugin:molecular-cloning"])
        self.assertIn("plugin:spatial-transcriptomics", adj["plugin:computational-pathology"])


if __name__ == "__main__":
    unittest.main()
