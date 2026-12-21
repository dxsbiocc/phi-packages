#!/usr/bin/env python3
"""Contract, schema-alignment, runtime-isolation, and Stage 0 -> Stage 1 integration tests
for the vendored nf-core/crisprseq v2.3.0 wrapper (id: nf-core/workflows/crisprseq).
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
CRISPRSEQ_DIR = REPO_ROOT / "resources/wrappers/workflows/nf-core/crisprseq"
SRA_SCRIPT = REPO_ROOT / "resources/wrappers/modules/local/sra_fastq_fetch/bin/fetch_sra_fastq.py"
SRA_WRAPPER_YAML = REPO_ROOT / "resources/wrappers/modules/local/sra_fastq_fetch/wrapper/wrapper.yaml"
GRAPH_JSON = REPO_ROOT / "docs/catalog-graph.json"
SCREEN_SKILL = REPO_ROOT / "resources/plugins/crispr/skills/crispr-screen-analysis/SKILL.md"
EDITING_SKILL = REPO_ROOT / "resources/plugins/crispr/skills/crispr-editing-quant/SKILL.md"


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


def _parse_wrapper_params(yaml_text: str) -> dict[str, dict[str, Any]]:
    section = yaml_text.split("\nparams:\n", 1)[1].split("\noutputs:\n", 1)[0]
    params: dict[str, dict[str, Any]] = {}
    cur_name: str | None = None
    in_enum = False
    for line in section.splitlines():
        m_param = re.match(r"^  ([a-z][a-z0-9_]*):$", line)
        if m_param:
            cur_name = m_param.group(1)
            params[cur_name] = {}
            in_enum = False
            continue
        if cur_name is None:
            continue
        if re.match(r"^    enum:$", line):
            params[cur_name]["enum"] = []
            in_enum = True
            continue
        if in_enum:
            m_item = re.match(r"^      - (.+)$", line)
            if m_item:
                params[cur_name]["enum"].append(m_item.group(1).strip().strip("'\""))
                continue
            in_enum = False
        m_kv = re.match(r"^    ([a-z_]+):\s*(.+)$", line)
        if m_kv:
            params[cur_name][m_kv.group(1)] = m_kv.group(2).strip().strip("'\"")
    return params


def _collect_schema_props(schema: dict[str, Any]) -> dict[str, dict[str, Any]]:
    props: dict[str, dict[str, Any]] = {}
    for group in schema.get("$defs", {}).values():
        for name, spec in group.get("properties", {}).items():
            props[name] = spec
    return props


class TestCrisprseqWrapper(unittest.TestCase):
    def test_01_wrapper_contract_imports_and_schema_parity(self) -> None:
        wy_path = CRISPRSEQ_DIR / "wrapper/wrapper.yaml"
        pj_path = CRISPRSEQ_DIR / "wrapper/params.json"
        nf_path = CRISPRSEQ_DIR / "wrapper/main.nf"
        self.assertTrue(wy_path.is_file())
        self.assertTrue(pj_path.is_file())
        self.assertTrue(nf_path.is_file())
        self.assertTrue((CRISPRSEQ_DIR / "wrapper/nextflow.config").is_file())
        self.assertTrue((CRISPRSEQ_DIR / "wrapper/dag.mmd").is_file())

        wy_text = wy_path.read_text(encoding="utf-8")
        self.assertEqual(
            set(_top_yaml_keys(wy_text)),
            {"id", "name", "summary", "params", "outputs"},
        )
        self.assertEqual(_yaml_scalar(wy_text, "id"), "nf-core/workflows/crisprseq")
        name = _yaml_scalar(wy_text, "name")
        summary = _yaml_scalar(wy_text, "summary")
        self.assertTrue(1 <= len(name) <= 80)
        self.assertTrue(1 <= len(summary) <= 300)

        wrapper_params = _parse_wrapper_params(wy_text)
        self.assertEqual(wrapper_params["input"]["type"], "csv")
        self.assertEqual(wrapper_params["analysis"]["required"], "true")
        self.assertIn("Semicolon-separated", wrapper_params["contrasts"]["description"])

        # Exact enum parity against upstream nextflow_schema.json
        nf_schema = json.loads((CRISPRSEQ_DIR / "nextflow_schema.json").read_text(encoding="utf-8"))
        schema_props = _collect_schema_props(nf_schema)
        for pname, pspec in wrapper_params.items():
            self.assertIn(pname, schema_props, f"Param {pname} missing in nextflow_schema.json")
            if "enum" in pspec:
                self.assertIn("enum", schema_props[pname], f"Param {pname} has no enum in nextflow_schema.json")
                self.assertEqual(
                    set(pspec["enum"]),
                    set(schema_props[pname]["enum"]),
                    f"Enum mismatch for {pname}: wrapper={pspec['enum']} vs schema={schema_props[pname]['enum']}",
                )

        params_json = json.loads(pj_path.read_text(encoding="utf-8"))
        self.assertIsNone(params_json["input"])
        self.assertEqual(params_json["outdir"], "results/crisprseq")
        self.assertEqual(params_json["analysis"], "screening")
        self.assertIs(params_json["drugz"], False)
        self.assertIs(params_json["hitselection"], False)
        self.assertTrue(
            set(params_json.keys()).issubset(wrapper_params.keys()),
            f"Undeclared params in params.json: {set(params_json.keys()) - set(wrapper_params.keys())}",
        )

        # Verify wrapper/main.nf rewrote relative imports to ../
        nf_text = nf_path.read_text(encoding="utf-8")
        self.assertNotRegex(nf_text, r"from\s+['\"]\./(modules|subworkflows|workflows)/")
        self.assertRegex(nf_text, r"from\s+['\"]\.\./(modules|subworkflows|workflows)/")

        # Verify declared output directories exist in conf/modules.config
        modules_cfg = (CRISPRSEQ_DIR / "conf/modules.config").read_text(encoding="utf-8")
        for out_dir in ("mageck", "bagel2", "drugz", "plots", "summary", "multiqc"):
            self.assertIn(f"${{params.outdir}}/{out_dir}", modules_cfg, f"Missing {out_dir} in modules.config")

        # Verify zero legacy multiline samtools --version capture
        for nf_file in (CRISPRSEQ_DIR / "modules").rglob("main.nf"):
            nf_txt = nf_file.read_text(encoding="utf-8")
            self.assertNotIn("echo $(samtools --version", nf_txt, f"Unsafe samtools capture in {nf_file}")

        # Verify $projectDir runtime assets, bin/ scripts, and templates/ exist under wrapper/
        for rel in (
            "nextflow_schema.json",
            "assets/schema_input.json",
            "assets/multiqc_config.yml",
            "assets/methods_description_template.yml",
            "assets/biogrid_hgncid_noduplicate_dropna.csv",
            "assets/hgnc_complete_set.txt",
        ):
            src = CRISPRSEQ_DIR / rel
            dst = CRISPRSEQ_DIR / "wrapper" / rel
            self.assertTrue(src.is_file(), f"Missing upstream {rel}")
            self.assertTrue(dst.is_file(), f"Missing wrapper {rel}")
            self.assertEqual(src.stat().st_size, dst.stat().st_size, f"Size drift in {rel}")
        # Large reference tables should be relative symlinks rather than duplicated copies
        for large_name in ("biogrid_hgncid_noduplicate_dropna.csv", "hgnc_complete_set.txt"):
            link_path = CRISPRSEQ_DIR / "wrapper/assets" / large_name
            self.assertTrue(link_path.is_symlink(), f"Expected symlink for {large_name}")
            self.assertEqual(link_path.resolve(), (CRISPRSEQ_DIR / "assets" / large_name).resolve())

        for script in (CRISPRSEQ_DIR / "bin").iterdir():
            if script.is_file():
                w_script = CRISPRSEQ_DIR / "wrapper/bin" / script.name
                self.assertTrue(w_script.is_file(), f"Missing wrapper/bin/{script.name}")
                self.assertTrue(os.access(w_script, os.X_OK), f"wrapper/bin/{script.name} not executable")

        for tmpl in (CRISPRSEQ_DIR / "templates").iterdir():
            if tmpl.is_file():
                w_tmpl = CRISPRSEQ_DIR / "wrapper/templates" / tmpl.name
                self.assertTrue(w_tmpl.is_file(), f"Missing wrapper/templates/{tmpl.name}")

        self.assertEqual(list(CRISPRSEQ_DIR.rglob("*.nf.test*")), [])
        self.assertEqual(list(CRISPRSEQ_DIR.rglob("*.pyc")), [])

    def test_02_sra_fastq_fetch_emits_crisprseq_compliant_samplesheet(self) -> None:
        self.assertIn("- crisprseq", SRA_WRAPPER_YAML.read_text(encoding="utf-8"))
        mod = _load_sra_module()
        self.assertIn("crisprseq", mod.TARGET_PIPELINES)

        schema = json.loads((CRISPRSEQ_DIR / "assets/schema_input.json").read_text(encoding="utf-8"))
        req_cols = schema["items"]["required"]
        sample_pat = re.compile(schema["items"]["properties"]["sample"]["pattern"])
        fq_pat = re.compile(schema["items"]["properties"]["fastq_1"]["pattern"])

        with tempfile.TemporaryDirectory() as tmp:
            outdir = Path(tmp) / "fastq"
            outdir.mkdir()
            fq_bytes = gzip.compress(b"@r1\nACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIII\n")
            for fn in (
                "SRR801_1.fastq.gz",
                "SRR801_2.fastq.gz",
                "SRR802_1.fastq.gz",
                "SRR802_2.fastq.gz",
                "SRR803.fastq.gz",
            ):
                (outdir / fn).write_bytes(fq_bytes)

            results: list[dict[str, Any]] = [
                {
                    "run_accession": "SRR801",
                    "sample_accession": "SAMN801",
                    "instrument_platform": "ILLUMINA",
                    "status": "succeeded",
                    "fastq_files": ["SRR801_1.fastq.gz", "SRR801_2.fastq.gz"],
                },
                {
                    "run_accession": "SRR802",
                    "sample_accession": "SAMN_MIX",
                    "instrument_platform": "ILLUMINA",
                    "status": "succeeded",
                    "fastq_files": ["SRR802_1.fastq.gz", "SRR802_2.fastq.gz"],
                },
                {
                    "run_accession": "SRR803",
                    "sample_accession": "SAMN_MIX",
                    "instrument_platform": "ILLUMINA",
                    "status": "succeeded",
                    "fastq_files": ["SRR803.fastq.gz"],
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
                    target_pipeline="crisprseq",
                    sample_id_by="sample",
                    path_mode="absolute",
                )

            self.assertIn("Cohort mixes single-end and paired-end runs", stderr_buf.getvalue())

            with (outdir / "samplesheet.csv").open("r", encoding="utf-8") as fh:
                reader = csv.DictReader(fh)
                for col in req_cols:
                    self.assertIn(col, reader.fieldnames or [])
                self.assertIn("fastq_2", reader.fieldnames or [])
                self.assertIn("condition", reader.fieldnames or [])
                rows = list(reader)

            self.assertEqual(len(rows), 3)
            by_fq1 = {Path(r["fastq_1"]).name: r for r in rows}
            self.assertEqual(by_fq1["SRR802_1.fastq.gz"]["sample"], "SAMN_MIX_PE")
            self.assertEqual(by_fq1["SRR803.fastq.gz"]["sample"], "SAMN_MIX_SE")

            for r in rows:
                self.assertRegex(r["sample"], sample_pat)
                self.assertRegex(r["condition"], sample_pat)
                self.assertRegex(r["fastq_1"], fq_pat)
                self.assertTrue(Path(r["fastq_1"]).is_file())
                if r["fastq_2"]:
                    self.assertRegex(r["fastq_2"], fq_pat)
                    self.assertTrue(Path(r["fastq_2"]).is_file())

    def test_03_catalog_graph_and_crispr_skill_wiring(self) -> None:
        graph = json.loads(GRAPH_JSON.read_text(encoding="utf-8"))
        nodes = {n["id"]: n for n in graph["nodes"]}
        self.assertIn("wrapper:nf-core/crisprseq", nodes)
        self.assertIn("plugin:crispr", nodes)
        has_edge = any(
            e.get("from") == "wrapper:nf-core/crisprseq"
            and e.get("to") == "plugin:crispr"
            for e in graph["edges"]
        )
        self.assertTrue(has_edge, "Expected edge wrapper:nf-core/crisprseq -> plugin:crispr")

        for skill_path in (SCREEN_SKILL, EDITING_SKILL):
            txt = skill_path.read_text(encoding="utf-8")
            self.assertIn("nf-core/workflows/crisprseq", txt)
            self.assertIn("--target_pipeline crisprseq", txt)

    def test_04_nextflow_26_10_compatibility_and_channel_safety(self) -> None:
        nf_cfg = (CRISPRSEQ_DIR / "nextflow.config").read_text(encoding="utf-8")
        self.assertNotIn("def trace_timestamp", nf_cfg)
        self.assertIn("params.trace_report_suffix", nf_cfg)
        self.assertIn("process.shell = ['/bin/bash', '-euo', 'pipefail']", nf_cfg)
        self.assertIn("nf-schema@2.7.2", nf_cfg)

        nfschema_subwf = (
            CRISPRSEQ_DIR / "subworkflows" / "nf-core" / "utils_nfschema_plugin" / "main.nf"
        ).read_text(encoding="utf-8")
        self.assertIn("include { paramsHelp", nfschema_subwf)
        self.assertIn("params.help || params.help_full", nfschema_subwf)

        screen_wf = (CRISPRSEQ_DIR / "workflows" / "crisprseq_screening.nf").read_text(encoding="utf-8")
        target_wf = (CRISPRSEQ_DIR / "workflows" / "crisprseq_targeted.nf").read_text(encoding="utf-8")
        self.assertNotIn("BOWTIE2_ALIGN.out.aligned", screen_wf)
        self.assertNotIn("BOWTIE2_ALIGN.out.aligned", target_wf)
        self.assertIn("BOWTIE2_ALIGN.out.bam", screen_wf)
        self.assertIn("BOWTIE2_ALIGN.out.bam", target_wf)
        self.assertIn("BOWTIE2_BUILD.out.index.collect()", screen_wf)
        self.assertIn("ch_fasta.collect()", screen_wf)
        self.assertIn(".join(BWA_INDEX.out.index)", target_wf)
        self.assertIn(".join(BOWTIE2_BUILD.out.index)", target_wf)

        sra_cfg = (
            REPO_ROOT / "resources" / "wrappers" / "modules" / "local" / "sra_fastq_fetch" / "wrapper" / "nextflow.config"
        ).read_text(encoding="utf-8")
        self.assertIn("memory = '4.GB'", sra_cfg)


if __name__ == "__main__":
    unittest.main()
