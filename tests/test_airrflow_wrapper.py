#!/usr/bin/env python3
"""Contract, schema-alignment, and Stage 0 -> Stage 1 integration tests
for the vendored nf-core/airrflow v5.1.2 wrapper (id: nf-core/workflows/airrflow).
"""
from __future__ import annotations

import csv
import gzip
import importlib.util
import json
import re
import sys
import tempfile
import unittest
from pathlib import Path
from typing import Any


REPO_ROOT = Path(__file__).resolve().parents[1]
AIRRFLOW_DIR = REPO_ROOT / "resources/wrappers/workflows/nf-core/airrflow"
SRA_SCRIPT = REPO_ROOT / "resources/wrappers/modules/local/sra_fastq_fetch/bin/fetch_sra_fastq.py"
SRA_WRAPPER_YAML = REPO_ROOT / "resources/wrappers/modules/local/sra_fastq_fetch/wrapper/wrapper.yaml"
GRAPH_JSON = REPO_ROOT / "docs/catalog-graph.json"
IMMUNO_SKILL = REPO_ROOT / "resources/plugins/immunoinformatics/skills/immuno-repertoire-qc/SKILL.md"


def _load_sra_module():
    spec = importlib.util.spec_from_file_location("fetch_sra_fastq", SRA_SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def _top_yaml_keys(yaml_text: str) -> list[str]:
    return re.findall(r"^([A-Za-z_][A-Za-z0-9_-]*):", yaml_text, flags=re.M)


def _yaml_scalar(yaml_text: str, key: str) -> str:
    m = re.search(rf"^{re.escape(key)}:\s*(.*)$", yaml_text, flags=re.M)
    assert m is not None, f"Missing YAML key {key!r}"
    return m.group(1).strip().strip("'\"")


class TestAirrflowWrapper(unittest.TestCase):
    def test_01_wrapper_contract_imports_and_schema_parity(self) -> None:
        wy_path = AIRRFLOW_DIR / "wrapper/wrapper.yaml"
        pj_path = AIRRFLOW_DIR / "wrapper/params.json"
        nf_path = AIRRFLOW_DIR / "wrapper/main.nf"
        self.assertTrue(wy_path.is_file())
        self.assertTrue(pj_path.is_file())
        self.assertTrue(nf_path.is_file())
        self.assertTrue((AIRRFLOW_DIR / "wrapper/nextflow.config").is_file())
        self.assertTrue((AIRRFLOW_DIR / "wrapper/dag.mmd").is_file())

        wy_text = wy_path.read_text(encoding="utf-8")
        self.assertEqual(
            set(_top_yaml_keys(wy_text)),
            {"id", "name", "summary", "params", "outputs"},
        )
        self.assertEqual(_yaml_scalar(wy_text, "id"), "nf-core/workflows/airrflow")
        name = _yaml_scalar(wy_text, "name")
        summary = _yaml_scalar(wy_text, "summary")
        self.assertTrue(1 <= len(name) <= 80)
        self.assertTrue(1 <= len(summary) <= 300)

        params_json = json.loads(pj_path.read_text(encoding="utf-8"))
        self.assertIsNone(params_json["input"])
        self.assertEqual(params_json["outdir"], "results/airrflow")
        self.assertEqual(params_json["mode"], "fastq")

        out_split = wy_text.split("\noutputs:\n", 1)[0]
        declared_params = set(re.findall(r"^  ([a-z][a-z0-9_]*):$", out_split, flags=re.M))
        self.assertTrue(
            set(params_json.keys()).issubset(declared_params),
            f"Undeclared params in params.json: {set(params_json.keys()) - declared_params}",
        )

        # Verify wrapper/main.nf rewrote relative imports to ../
        nf_text = nf_path.read_text(encoding="utf-8")
        self.assertNotRegex(nf_text, r"from\s+['\"]\./(modules|subworkflows|workflows)/")
        self.assertRegex(nf_text, r"from\s+['\"]\.\./(modules|subworkflows|workflows)/")

        # Verify declared output subdirectories exist in conf/modules.config
        modules_cfg = (AIRRFLOW_DIR / "conf/modules.config").read_text(encoding="utf-8")
        for out_dir in ("vdj_annotation", "qc-filtering", "clonal_analysis", "presto", "multiqc"):
            self.assertIn(f"${{params.outdir}}/{out_dir}", modules_cfg, f"Missing {out_dir} in modules.config")

        # Verify zero legacy multiline samtools --version capture
        for nf_file in (AIRRFLOW_DIR / "modules").rglob("main.nf"):
            nf_txt = nf_file.read_text(encoding="utf-8")
            self.assertNotIn("echo $(samtools --version", nf_txt, f"Unsafe samtools capture in {nf_file}")

        # Byte parity of mirrored schemas
        for rel in ("nextflow_schema.json", "assets/schema_input.json"):
            src = AIRRFLOW_DIR / rel
            dst = AIRRFLOW_DIR / "wrapper" / rel
            self.assertTrue(src.is_file())
            self.assertTrue(dst.is_file())
            self.assertEqual(src.read_bytes(), dst.read_bytes(), f"Drift in {rel}")

        self.assertEqual(list(AIRRFLOW_DIR.rglob("*.nf.test*")), [])
        self.assertEqual(list(AIRRFLOW_DIR.rglob("*.pyc")), [])

    def test_02_sra_fastq_fetch_emits_airrflow_compliant_samplesheet(self) -> None:
        self.assertIn("- airrflow", SRA_WRAPPER_YAML.read_text(encoding="utf-8"))
        mod = _load_sra_module()
        self.assertIn("airrflow", mod.TARGET_PIPELINES)

        schema = json.loads((AIRRFLOW_DIR / "assets/schema_input.json").read_text(encoding="utf-8"))
        req_cols = schema["items"]["required"]
        species_enum = set(schema["items"]["properties"]["species"]["enum"])
        locus_enum = set(schema["items"]["properties"]["pcr_target_locus"]["enum"])
        nospace_pat = re.compile(schema["items"]["properties"]["sample_id"]["pattern"])

        with tempfile.TemporaryDirectory() as tmp:
            outdir = Path(tmp) / "fastq"
            outdir.mkdir()
            fq_bytes = gzip.compress(b"@r1\nACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIII\n")
            for fn in (
                "SRR701_1.fastq.gz",
                "SRR701_2.fastq.gz",
                "SRR702_1.fastq.gz",
                "SRR702_2.fastq.gz",
                "SRR703.fastq.gz",
            ):
                (outdir / fn).write_bytes(fq_bytes)

            results: list[dict[str, Any]] = [
                {
                    "run_accession": "SRR701",
                    "sample_accession": "SAMN701",
                    "instrument_platform": "ILLUMINA",
                    "status": "succeeded",
                    "fastq_files": ["SRR701_1.fastq.gz", "SRR701_2.fastq.gz"],
                },
                {
                    "run_accession": "SRR702",
                    "sample_accession": "SAMN_MIX",
                    "instrument_platform": "ILLUMINA",
                    "status": "succeeded",
                    "fastq_files": ["SRR702_1.fastq.gz", "SRR702_2.fastq.gz"],
                },
                {
                    "run_accession": "SRR703",
                    "sample_accession": "SAMN_MIX",
                    "instrument_platform": "ILLUMINA",
                    "status": "succeeded",
                    "fastq_files": ["SRR703.fastq.gz"],
                },
            ]

            mod.write_outputs(
                outdir,
                results,
                source_priority="ena_first",
                max_concurrent=2,
                threads=2,
                include_technical=True,
                verify_gzip=True,
                target_pipeline="airrflow",
                sample_id_by="sample",
                path_mode="absolute",
            )

            with (outdir / "samplesheet.csv").open("r", encoding="utf-8") as fh:
                reader = csv.DictReader(fh)
                for col in req_cols:
                    self.assertIn(col, reader.fieldnames or [])
                self.assertIn("filename_R1", reader.fieldnames or [])
                self.assertIn("filename_R2", reader.fieldnames or [])
                rows = list(reader)

            self.assertEqual(len(rows), 3)
            by_fq1 = {Path(r["filename_R1"]).name: r for r in rows}
            self.assertEqual(by_fq1["SRR702_1.fastq.gz"]["sample_id"], "SAMN_MIX_PE")
            self.assertEqual(by_fq1["SRR703.fastq.gz"]["sample_id"], "SAMN_MIX_SE")

            for r in rows:
                self.assertRegex(r["sample_id"], nospace_pat)
                self.assertRegex(r["subject_id"], nospace_pat)
                self.assertIn(r["species"], species_enum)
                self.assertIn(r["pcr_target_locus"], locus_enum)
                self.assertIn(r["single_cell"], ("TRUE", "FALSE"))
                self.assertTrue(Path(r["filename_R1"]).is_file())
                if r["filename_R2"]:
                    self.assertTrue(Path(r["filename_R2"]).is_file())

    def test_03_catalog_graph_and_immunoinformatics_skill_wiring(self) -> None:
        graph = json.loads(GRAPH_JSON.read_text(encoding="utf-8"))
        nodes = {n["id"]: n for n in graph["nodes"]}
        self.assertIn("wrapper:nf-core/airrflow", nodes)
        self.assertIn("plugin:immunoinformatics", nodes)
        has_edge = any(
            e.get("from") == "wrapper:nf-core/airrflow"
            and e.get("to") == "plugin:immunoinformatics"
            for e in graph["edges"]
        )
        self.assertTrue(has_edge, "Expected edge wrapper:nf-core/airrflow -> plugin:immunoinformatics")

        skill_txt = IMMUNO_SKILL.read_text(encoding="utf-8")
        self.assertIn("nf-core/workflows/airrflow", skill_txt)
        self.assertIn("--target_pipeline airrflow", skill_txt)


if __name__ == "__main__":
    unittest.main()
