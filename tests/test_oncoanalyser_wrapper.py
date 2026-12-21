#!/usr/bin/env python3
"""Contract, schema-alignment, Groovy lib mirroring, params.json null-trap,
and catalog-graph tests for vendored nf-core/oncoanalyser v3.0.1
(id: nf-core/workflows/oncoanalyser).
"""
from __future__ import annotations

import json
import re
import unittest
from pathlib import Path
from typing import Any


REPO_ROOT = Path(__file__).resolve().parents[1]
ONCO_DIR = REPO_ROOT / "resources/wrappers/workflows/nf-core/oncoanalyser"
GRAPH_JSON = REPO_ROOT / "docs/catalog-graph.json"
GENOMICS_SKILLS = [
    REPO_ROOT / "resources/plugins/genomics/skills/genomics-preprocess/SKILL.md",
    REPO_ROOT / "resources/plugins/genomics/skills/genomics-signatures-cnv/SKILL.md",
    REPO_ROOT / "resources/plugins/genomics/skills/genomics-workflow/SKILL.md",
]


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


class TestOncoanalyserWrapper(unittest.TestCase):
    def test_01_wrapper_contract_schema_and_null_trap_guard(self) -> None:
        wy_path = ONCO_DIR / "wrapper/wrapper.yaml"
        pj_path = ONCO_DIR / "wrapper/params.json"
        nf_path = ONCO_DIR / "wrapper/main.nf"
        self.assertTrue(wy_path.is_file())
        self.assertTrue(pj_path.is_file())
        self.assertTrue(nf_path.is_file())
        self.assertTrue((ONCO_DIR / "wrapper/nextflow.config").is_file())
        self.assertTrue((ONCO_DIR / "wrapper/dag.mmd").is_file())

        wy_text = wy_path.read_text(encoding="utf-8")
        self.assertEqual(
            set(_top_yaml_keys(wy_text)),
            {"id", "name", "summary", "params", "outputs"},
        )
        self.assertEqual(_yaml_scalar(wy_text, "id"), "nf-core/workflows/oncoanalyser")
        self.assertTrue(1 <= len(_yaml_scalar(wy_text, "name")) <= 80)
        self.assertTrue(1 <= len(_yaml_scalar(wy_text, "summary")) <= 300)

        wrapper_params = _parse_wrapper_params(wy_text)
        self.assertEqual(wrapper_params["input"]["type"], "csv")
        self.assertEqual(wrapper_params["input"]["required"], "false")
        self.assertEqual(wrapper_params["outdir"]["required"], "true")
        self.assertEqual(wrapper_params["mode"]["required"], "true")

        # Schema parity against nextflow_schema.json
        nf_schema = json.loads((ONCO_DIR / "nextflow_schema.json").read_text(encoding="utf-8"))
        schema_props = _collect_schema_props(nf_schema)
        for pname, pspec in wrapper_params.items():
            self.assertIn(pname, schema_props, f"Param {pname} missing in nextflow_schema.json")
            if "enum" in pspec and "enum" in schema_props[pname]:
                schema_enum_strs = {str(v) for v in schema_props[pname]["enum"]}
                self.assertEqual(
                    set(pspec["enum"]),
                    schema_enum_strs,
                    f"Enum mismatch for {pname}: wrapper={pspec['enum']} vs schema={schema_props[pname]['enum']}",
                )

        # params.json must NEVER set null for keys guarded by `! params.containsKey(...)`
        # in WorkflowMain.setParamsDefaults (would trigger NullPointerException).
        params_json = json.loads(pj_path.read_text(encoding="utf-8"))
        for k, v in params_json.items():
            self.assertIsNotNone(
                v,
                f"params.json key {k!r} is null; WorkflowMain.setParamsDefaults uses containsKey()",
            )
        self.assertEqual(params_json["mode"], "wgts")
        self.assertEqual(params_json["genome"], "GRCh38_hmf")
        self.assertTrue(
            set(params_json.keys()).issubset(wrapper_params.keys()),
            f"Undeclared params in params.json: {set(params_json.keys()) - set(wrapper_params.keys())}",
        )

        # Verify wrapper/main.nf rewrote relative imports to ../
        nf_text = nf_path.read_text(encoding="utf-8")
        self.assertNotRegex(nf_text, r"from\s+['\"]\./(modules|subworkflows|workflows)/")
        self.assertRegex(nf_text, r"from\s+['\"]\.\./(modules|subworkflows|workflows)/")

        # Verify $projectDir Groovy lib/, assets/, and nextflow_schema.json are mirrored
        for rel in (
            "nextflow_schema.json",
            "assets/schema_input.json",
            "assets/multiqc_config.yml",
            "lib/Constants.groovy",
            "lib/Processes.groovy",
            "lib/Utils.groovy",
            "lib/WorkflowMain.groovy",
            "lib/WorkflowOncoanalyser.groovy",
        ):
            src = ONCO_DIR / rel
            dst = ONCO_DIR / "wrapper" / rel
            self.assertTrue(src.is_file(), f"Missing upstream {rel}")
            self.assertTrue(dst.is_file(), f"Missing mirrored wrapper/{rel}")
            self.assertEqual(src.stat().st_size, dst.stat().st_size, f"Size drift in {rel}")

        # No upstream test artifacts or bytecode
        self.assertEqual(list(ONCO_DIR.rglob("*.nf.test*")), [])
        self.assertEqual(list(ONCO_DIR.rglob("*.pyc")), [])

    def test_02_catalog_graph_and_genomics_skill_wiring(self) -> None:
        graph = json.loads(GRAPH_JSON.read_text(encoding="utf-8"))
        nodes = {n["id"]: n for n in graph["nodes"]}
        self.assertIn("wrapper:nf-core/oncoanalyser", nodes)
        self.assertIn("plugin:genomics", nodes)
        has_edge = any(
            e.get("from") == "wrapper:nf-core/oncoanalyser"
            and e.get("to") == "plugin:genomics"
            for e in graph["edges"]
        )
        self.assertTrue(has_edge, "Expected edge wrapper:nf-core/oncoanalyser -> plugin:genomics")

        for skill_path in GENOMICS_SKILLS:
            txt = skill_path.read_text(encoding="utf-8")
            self.assertIn("nf-core/workflows/oncoanalyser", txt, f"Missing handoff in {skill_path}")


if __name__ == "__main__":
    unittest.main()
