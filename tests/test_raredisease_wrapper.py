#!/usr/bin/env python3
"""Contract, schema-alignment, and Stage 0 -> Stage 1 integration tests
for the vendored nf-core/raredisease v4.0.0 wrapper (id: nf-core/workflows/raredisease).
"""
from __future__ import annotations

import contextlib
import csv
import gzip
import importlib.util
import io
import json
import os
import re
import sys
import tempfile
import unittest
from pathlib import Path
from typing import Any


REPO_ROOT = Path(__file__).resolve().parents[1]
RAREDISEASE_DIR = REPO_ROOT / "resources/wrappers/workflows/nf-core/raredisease"
SRA_SCRIPT = REPO_ROOT / "resources/wrappers/modules/local/sra_fastq_fetch/bin/fetch_sra_fastq.py"
SRA_WRAPPER_YAML = REPO_ROOT / "resources/wrappers/modules/local/sra_fastq_fetch/wrapper/wrapper.yaml"
GRAPH_JSON = REPO_ROOT / "docs/catalog-graph.json"
GERMLINE_SKILL = REPO_ROOT / "resources/plugins/clinical-germline/skills/germline-workflow/SKILL.md"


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


class TestRarediseaseWrapper(unittest.TestCase):
    def test_01_wrapper_contract_imports_and_schema_parity(self) -> None:
        wy_path = RAREDISEASE_DIR / "wrapper/wrapper.yaml"
        pj_path = RAREDISEASE_DIR / "wrapper/params.json"
        nf_path = RAREDISEASE_DIR / "wrapper/main.nf"
        self.assertTrue(wy_path.is_file())
        self.assertTrue(pj_path.is_file())
        self.assertTrue(nf_path.is_file())
        self.assertTrue((RAREDISEASE_DIR / "wrapper/nextflow.config").is_file())
        self.assertTrue((RAREDISEASE_DIR / "wrapper/dag.mmd").is_file())

        wy_text = wy_path.read_text(encoding="utf-8")
        self.assertEqual(
            set(_top_yaml_keys(wy_text)),
            {"id", "name", "summary", "params", "outputs"},
        )
        self.assertEqual(_yaml_scalar(wy_text, "id"), "nf-core/workflows/raredisease")
        name = _yaml_scalar(wy_text, "name")
        summary = _yaml_scalar(wy_text, "summary")
        self.assertTrue(1 <= len(name) <= 80)
        self.assertTrue(1 <= len(summary) <= 300)

        params_json = json.loads(pj_path.read_text(encoding="utf-8"))
        self.assertIsNone(params_json["input"])
        self.assertEqual(params_json["outdir"], "results/raredisease")
        self.assertEqual(params_json["genome"], "GRCh38")
        self.assertEqual(params_json["analysis_type"], "wgs")
        self.assertEqual(params_json["aligner"], "bwamem2")
        self.assertEqual(params_json["variant_caller"], "deepvariant")
        self.assertEqual(params_json["platform"], "illumina")

        # Every key in params.json must be declared in wrapper.yaml params:
        out_split = wy_text.split("\noutputs:\n", 1)[0]
        declared_params = set(re.findall(r"^  ([a-z][a-z0-9_]*):$", out_split, flags=re.M))
        self.assertTrue(
            set(params_json.keys()).issubset(declared_params),
            f"Undeclared params in params.json: {set(params_json.keys()) - declared_params}",
        )

        # Cross-check key enums against nextflow_schema.json
        nf_schema = json.loads(
            (RAREDISEASE_DIR / "nextflow_schema.json").read_text(encoding="utf-8")
        )
        schema_props: dict[str, Any] = {}
        for defn in nf_schema.get("$defs", {}).values():
            if isinstance(defn, dict) and isinstance(defn.get("properties"), dict):
                schema_props.update(defn["properties"])

        for pname in declared_params:
            if pname in schema_props and "enum" in schema_props[pname]:
                # Ensure wrapper default (if present) is valid per upstream schema
                if pname in params_json and params_json[pname] is not None:
                    self.assertIn(
                        params_json[pname],
                        schema_props[pname]["enum"],
                        f"Default for {pname} not in nextflow_schema.json enum",
                    )

        # Verify wrapper/main.nf rewrote relative imports to ../
        nf_text = nf_path.read_text(encoding="utf-8")
        self.assertNotRegex(nf_text, r"from\s+['\"]\./(modules|subworkflows|workflows)/")
        self.assertRegex(nf_text, r"from\s+['\"]\.\./(modules|subworkflows|workflows)/")

        # Verify no legacy multiline samtools --version capture in modules
        for nf_file in (RAREDISEASE_DIR / "modules").rglob("main.nf"):
            nf_txt = nf_file.read_text(encoding="utf-8")
            self.assertNotIn(
                "echo $(samtools --version",
                nf_txt,
                f"Unsafe multiline samtools --version capture in {nf_file}",
            )

        # Byte parity of mirrored nextflow_schema.json and assets/schema_input.json
        for rel in ("nextflow_schema.json", "assets/schema_input.json"):
            src = RAREDISEASE_DIR / rel
            dst = RAREDISEASE_DIR / "wrapper" / rel
            self.assertTrue(src.is_file(), f"Missing {src}")
            self.assertTrue(dst.is_file(), f"Missing {dst}")
            self.assertEqual(src.read_bytes(), dst.read_bytes(), f"Drift in {rel}")

        # Every mirrored wrapper/bin/ script must retain executable permission
        for script in (RAREDISEASE_DIR / "bin").iterdir():
            if script.is_file():
                w_script = RAREDISEASE_DIR / "wrapper/bin" / script.name
                self.assertTrue(w_script.is_file(), f"Missing wrapper/bin/{script.name}")
                self.assertTrue(os.access(w_script, os.X_OK), f"wrapper/bin/{script.name} not executable")

        # Verify all checkRequiredParameters() inputs are declared in wrapper.yaml
        for req_param in (
            "analysis_type",
            "fasta",
            "input",
            "intervals_wgs",
            "intervals_y",
            "variant_caller",
            "target_bed",
            "ml_model",
            "variant_catalog",
            "genome",
            "vcfanno_resources",
            "vcfanno_toml",
            "gnomad_af",
            "score_config_snv",
            "score_config_sv",
            "score_config_mt",
            "mito_name",
            "mobile_element_references",
            "mobile_element_svdb_annotations",
            "gens_gnomad_pos",
            "gens_interval_list",
            "gens_pon_female",
            "gens_pon_male",
            "ploidy_model",
            "gcnvcaller_model",
            "readcount_intervals",
            "svdb_query_dbs",
            "svdb_query_bedpedbs",
            "vep_cache",
            "vep_cache_version",
            "vep_gtf",
            "vep_gtf_tbi",
            "vep_filters",
            "vep_filters_scout_fmt",
            "sex_source",
        ):
            self.assertIn(
                req_param,
                declared_params,
                f"Required param {req_param} from checkRequiredParameters() missing in wrapper.yaml",
            )

        # Verify every wrapper.yaml output subdirectory matches main.nf output { ... } block
        main_nf_txt = (RAREDISEASE_DIR / "main.nf").read_text(encoding="utf-8")
        output_block = main_nf_txt.split("\noutput {\n", 1)[1]
        for out_dir in ("rank_and_filter", "call_snv", "call_sv", "pedigree", "multiqc"):
            self.assertIn(f'"{out_dir}/', output_block, f"Output dir {out_dir}/ not in main.nf")

        # Verify no test/pyc bloat
        self.assertEqual(list(RAREDISEASE_DIR.rglob("*.nf.test*")), [])
        self.assertEqual(list(RAREDISEASE_DIR.rglob("*.pyc")), [])

    def test_02_sra_fastq_fetch_emits_raredisease_compliant_samplesheet(self) -> None:
        sra_wy = SRA_WRAPPER_YAML.read_text(encoding="utf-8")
        self.assertIn("- raredisease", sra_wy)

        mod = _load_sra_module()
        self.assertIn("raredisease", mod.TARGET_PIPELINES)

        schema = json.loads(
            (RAREDISEASE_DIR / "assets/schema_input.json").read_text(encoding="utf-8")
        )
        fq_pat = re.compile(schema["items"]["properties"]["fastq_1"]["pattern"])
        nospace_pat = re.compile(schema["items"]["properties"]["sample"]["pattern"])
        sex_enum = set(schema["items"]["properties"]["sex"]["anyOf"][0]["enum"])
        pheno_enum = set(schema["items"]["properties"]["phenotype"]["enum"])

        with tempfile.TemporaryDirectory() as tmp:
            outdir = Path(tmp) / "fastq"
            outdir.mkdir()
            fq_bytes = gzip.compress(b"@r1\nACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIII\n")
            for fn in (
                "SRR901_1.fastq.gz",
                "SRR901_2.fastq.gz",
                "SRR902_1.fastq.gz",
                "SRR902_2.fastq.gz",
                "SRR903.fastq.gz",
            ):
                (outdir / fn).write_bytes(fq_bytes)

            results: list[dict[str, Any]] = [
                {
                    "run_accession": "SRR901",
                    "study_accession": "PRJNA999001",
                    "sample_accession": "SAMN001",
                    "instrument_platform": "ILLUMINA",
                    "status": "succeeded",
                    "fastq_files": ["SRR901_1.fastq.gz", "SRR901_2.fastq.gz"],
                },
                {
                    "run_accession": "SRR902",
                    "study_accession": "PRJNA999002",
                    "sample_accession": "SAMN002",
                    "instrument_platform": "ILLUMINA",
                    "status": "succeeded",
                    "fastq_files": ["SRR902_1.fastq.gz", "SRR902_2.fastq.gz"],
                },
                {
                    "run_accession": "SRR903",
                    "study_accession": "PRJNA999001",
                    "sample_accession": "SAMN003",
                    "instrument_platform": "ILLUMINA",
                    "status": "succeeded",
                    "fastq_files": ["SRR903.fastq.gz"],
                },
            ]

            stderr_buf = io.StringIO()
            with contextlib.redirect_stderr(stderr_buf):
                mod.write_outputs(
                    outdir,
                    results,
                    source_priority="ena_first",
                    max_concurrent=2,
                    threads=2,
                    include_technical=True,
                    verify_gzip=True,
                    target_pipeline="raredisease",
                    sample_id_by="sample",
                    path_mode="absolute",
                )

            # Single-end run SRR903 must trigger a warning for paired-end-only raredisease
            self.assertIn("SRR903", stderr_buf.getvalue())
            self.assertIn("raredisease", stderr_buf.getvalue())

            with (outdir / "samplesheet.csv").open("r", encoding="utf-8") as fh:
                reader = csv.DictReader(fh)
                self.assertEqual(
                    reader.fieldnames,
                    [
                        "sample",
                        "lane",
                        "fastq_1",
                        "fastq_2",
                        "sex",
                        "phenotype",
                        "paternal_id",
                        "maternal_id",
                        "case_id",
                    ],
                )
                rows = list(reader)

            self.assertEqual(len(rows), 3)
            # All rows share one single case_id
            case_ids = {r["case_id"] for r in rows}
            self.assertEqual(case_ids, {"PRJNA999001"})

            for r in rows:
                self.assertRegex(r["sample"], nospace_pat)
                self.assertRegex(r["lane"], nospace_pat)
                self.assertRegex(r["case_id"], nospace_pat)
                self.assertRegex(r["fastq_1"], fq_pat)
                self.assertTrue(Path(r["fastq_1"]).is_file())
                if r["fastq_2"]:
                    self.assertRegex(r["fastq_2"], fq_pat)
                    self.assertTrue(Path(r["fastq_2"]).is_file())
                self.assertIn(int(r["sex"]), sex_enum)
                self.assertIn(int(r["phenotype"]), pheno_enum)
                self.assertEqual(r["paternal_id"], "")
                self.assertEqual(r["maternal_id"], "")

            # Verify mixed SE+PE runs under the same sample_accession are disambiguated
            for fn in ("SRR904_1.fastq.gz", "SRR904_2.fastq.gz", "SRR905.fastq.gz"):
                (outdir / fn).write_bytes(fq_bytes)
            mix_results = [
                {
                    "run_accession": "SRR904",
                    "study_accession": "PRJNA999001",
                    "sample_accession": "SAMN_MIX",
                    "instrument_platform": "ILLUMINA",
                    "status": "succeeded",
                    "fastq_files": ["SRR904_1.fastq.gz", "SRR904_2.fastq.gz"],
                },
                {
                    "run_accession": "SRR905",
                    "study_accession": "PRJNA999001",
                    "sample_accession": "SAMN_MIX",
                    "instrument_platform": "ILLUMINA",
                    "status": "succeeded",
                    "fastq_files": ["SRR905.fastq.gz"],
                },
            ]
            _, mix_rows, _ = mod.build_samplesheet_rows(
                mix_results,
                outdir=outdir,
                target_pipeline="raredisease",
                sample_id_by="sample",
                path_mode="absolute",
            )
            by_lane = {r["lane"]: r for r in mix_rows}
            self.assertEqual(by_lane["SRR904"]["sample"], "SAMN_MIX_PE")
            self.assertEqual(by_lane["SRR905"]["sample"], "SAMN_MIX_SE")

    def test_03_catalog_graph_and_germline_skill_wiring(self) -> None:
        graph = json.loads(GRAPH_JSON.read_text(encoding="utf-8"))
        nodes = {n["id"]: n for n in graph["nodes"]}
        self.assertIn("wrapper:nf-core/raredisease", nodes)
        self.assertIn("plugin:clinical-germline", nodes)

        edges = graph["edges"]
        has_edge = any(
            e.get("from") == "wrapper:nf-core/raredisease"
            and e.get("to") == "plugin:clinical-germline"
            for e in edges
        )
        self.assertTrue(
            has_edge,
            "Expected catalog-graph edge wrapper:nf-core/raredisease -> plugin:clinical-germline",
        )

        skill_txt = GERMLINE_SKILL.read_text(encoding="utf-8")
        self.assertIn("nf-core/workflows/raredisease", skill_txt)
        self.assertIn("--target_pipeline raredisease", skill_txt)


if __name__ == "__main__":
    unittest.main()
