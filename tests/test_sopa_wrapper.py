#!/usr/bin/env python3
"""Contract, schema-alignment, runtime-isolation, and catalog-graph tests
for the vendored nf-core/sopa v1.0.2 wrapper (id: nf-core/workflows/sopa).
"""
from __future__ import annotations

import json
import re
import unittest
from pathlib import Path
from typing import Any


REPO_ROOT = Path(__file__).resolve().parents[1]
SOPA_DIR = REPO_ROOT / "resources/wrappers/workflows/nf-core/sopa"
GRAPH_JSON = REPO_ROOT / "docs/catalog-graph.json"
SPATIAL_PREPROCESS_SKILL = REPO_ROOT / "resources/plugins/spatial-transcriptomics/skills/spatial-preprocess/SKILL.md"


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


class TestSopaWrapper(unittest.TestCase):
    def test_01_wrapper_contract_imports_and_schema_parity(self) -> None:
        wy_path = SOPA_DIR / "wrapper/wrapper.yaml"
        pj_path = SOPA_DIR / "wrapper/params.json"
        nf_path = SOPA_DIR / "wrapper/main.nf"
        self.assertTrue(wy_path.is_file())
        self.assertTrue(pj_path.is_file())
        self.assertTrue(nf_path.is_file())
        self.assertTrue((SOPA_DIR / "wrapper/nextflow.config").is_file())
        self.assertTrue((SOPA_DIR / "wrapper/dag.mmd").is_file())

        wy_text = wy_path.read_text(encoding="utf-8")
        self.assertEqual(
            set(_top_yaml_keys(wy_text)),
            {"id", "name", "summary", "params", "outputs"},
        )
        self.assertEqual(_yaml_scalar(wy_text, "id"), "nf-core/workflows/sopa")
        name = _yaml_scalar(wy_text, "name")
        summary = _yaml_scalar(wy_text, "summary")
        self.assertTrue(1 <= len(name) <= 80)
        self.assertTrue(1 <= len(summary) <= 300)

        wrapper_params = _parse_wrapper_params(wy_text)
        self.assertEqual(wrapper_params["input"]["type"], "csv")
        self.assertEqual(wrapper_params["input"]["required"], "true")
        self.assertEqual(wrapper_params["outdir"]["required"], "true")
        self.assertEqual(wrapper_params["technology"]["required"], "true")
        self.assertIn("required whenever use_cellpose is true", wrapper_params["cellpose_channels"]["description"])

        # Exact enum parity against upstream nextflow_schema.json
        nf_schema = json.loads((SOPA_DIR / "nextflow_schema.json").read_text(encoding="utf-8"))
        schema_props = _collect_schema_props(nf_schema)
        for pname, pspec in wrapper_params.items():
            self.assertIn(pname, schema_props, f"Param {pname} missing in nextflow_schema.json")
            if "enum" in pspec:
                self.assertIn("enum", schema_props[pname], f"Param {pname} has no enum in nextflow_schema.json")
                schema_enum_strs = {str(v) for v in schema_props[pname]["enum"]}
                self.assertEqual(
                    set(pspec["enum"]),
                    schema_enum_strs,
                    f"Enum mismatch for {pname}: wrapper={pspec['enum']} vs schema={schema_props[pname]['enum']}",
                )

        # Verify params.json keys are declared in wrapper.yaml and satisfy validateParams() + getChannels()
        params_json = json.loads(pj_path.read_text(encoding="utf-8"))
        self.assertIsNone(params_json["input"])
        self.assertEqual(params_json["outdir"], "results/sopa")
        self.assertEqual(params_json["technology"], "xenium")
        self.assertTrue(
            any(
                params_json.get(k) is True
                for k in ("use_cellpose", "use_stardist", "use_proseg", "use_baysor", "use_comseg")
            ),
            "At least one segmentation method must be enabled in params.json per validateParams()",
        )
        if params_json.get("use_cellpose") is True:
            self.assertIsInstance(params_json.get("cellpose_channels"), str)
            self.assertTrue(
                params_json["cellpose_channels"].strip(),
                "cellpose_channels must be non-empty when use_cellpose=true (utils.nf:getChannels exits 1 on null)",
            )
        self.assertTrue(
            set(params_json.keys()).issubset(wrapper_params.keys()),
            f"Undeclared params in params.json: {set(params_json.keys()) - set(wrapper_params.keys())}",
        )

        # Verify wrapper/main.nf rewrote relative imports to ../
        nf_text = nf_path.read_text(encoding="utf-8")
        self.assertNotRegex(nf_text, r"from\s+['\"]\./(modules|subworkflows|workflows)/")
        self.assertRegex(nf_text, r"from\s+['\"]\.\./(modules|subworkflows|workflows)/")

        # Verify $projectDir runtime assets and Cellpose conda env specs exist under wrapper/
        for rel in (
            "nextflow_schema.json",
            "assets/schema_input.json",
            "assets/email_template.txt",
            "assets/email_template.html",
            "assets/sendmail_template.txt",
            "assets/nf-core-sopa_logo_light.png",
            "modules/local/patch_segmentation_cellpose/environment.yml",
            "modules/local/patch_segmentation_cellpose/environment_v4.yml",
            "modules/local/patch_segmentation_cellpose/environment_gpu_v3.yml",
            "modules/local/patch_segmentation_cellpose/environment_gpu_v4.yml",
        ):
            src = SOPA_DIR / rel
            dst = SOPA_DIR / "wrapper" / rel
            self.assertTrue(src.is_file(), f"Missing upstream {rel}")
            self.assertTrue(dst.is_file(), f"Missing wrapper {rel}")
            self.assertEqual(src.stat().st_size, dst.stat().st_size, f"Size drift in {rel}")

        # Verify Explorer and Report modules publish to params.outdir
        explorer_nf = (SOPA_DIR / "modules/local/explorer/main.nf").read_text(encoding="utf-8")
        report_nf = (SOPA_DIR / "modules/local/report/main.nf").read_text(encoding="utf-8")
        self.assertIn('publishDir "${params.outdir}"', explorer_nf)
        self.assertIn("adata.h5ad", explorer_nf)
        self.assertIn('publishDir "${params.outdir}"', report_nf)
        self.assertIn("analysis_summary.html", report_nf)

        # Verify no test artifacts or bytecode leaked into vendored directory
        self.assertEqual(list(SOPA_DIR.rglob("*.nf.test*")), [])
        self.assertEqual(list(SOPA_DIR.rglob("*.pyc")), [])

    def test_02_catalog_graph_and_spatial_skill_wiring(self) -> None:
        graph = json.loads(GRAPH_JSON.read_text(encoding="utf-8"))
        nodes = {n["id"]: n for n in graph["nodes"]}
        self.assertIn("wrapper:nf-core/sopa", nodes)
        self.assertIn("plugin:spatial-transcriptomics", nodes)
        has_edge = any(
            e.get("from") == "wrapper:nf-core/sopa"
            and e.get("to") == "plugin:spatial-transcriptomics"
            for e in graph["edges"]
        )
        self.assertTrue(has_edge, "Expected edge wrapper:nf-core/sopa -> plugin:spatial-transcriptomics")

        skill_txt = SPATIAL_PREPROCESS_SKILL.read_text(encoding="utf-8")
        self.assertIn("nf-core/workflows/sopa", skill_txt)
        self.assertIn("adata.h5ad", skill_txt)
        self.assertIn("use_scanpy_preprocessing: false", skill_txt)
        self.assertIn("not consumed directly by `st_inspect.py`", skill_txt)


if __name__ == "__main__":
    unittest.main()
