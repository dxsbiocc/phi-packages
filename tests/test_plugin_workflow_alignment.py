#!/usr/bin/env python3
"""Automated alignment checks between resources/plugins/ and resources/wrappers/."""

from __future__ import annotations

import glob
import os
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
WRAPPERS_DIR = ROOT / "resources" / "wrappers"
PLUGINS_DIR = ROOT / "resources" / "plugins"

REQUIRED_WRAPPER_TOOLS = {
    "wrapper_search",
    "wrapper_inspect",
    "wrapper_plan_run",
    "wrapper_run",
    "wrapper_status",
    "wrapper_wait",
    "wrapper_cancel",
}

FULL_WRAPPER_ID_RE = re.compile(
    r"\b((?:nf-core|local)/(?:workflows|subworkflows|modules)/[a-zA-Z0-9_-]+)\b"
)

SCAN_EXTENSIONS = (".md", ".yaml", ".yml", ".json", ".R", ".py", ".sh")


def load_wrapper_registry() -> tuple[dict[str, Path], set[str]]:
    """Return (all_ids -> wrapper.yaml path, workflow_ids)."""
    registry: dict[str, Path] = {}
    workflow_ids: set[str] = set()
    for p in sorted(WRAPPERS_DIR.rglob("wrapper.yaml")):
        text = p.read_text(encoding="utf-8", errors="ignore")
        m = re.search(r"^id:\s*(.+)$", text, re.M)
        if not m:
            continue
        wid = m.group(1).strip().strip("\"'")
        registry[wid] = p
        rel = p.relative_to(WRAPPERS_DIR)
        if rel.parts and rel.parts[0] == "workflows":
            workflow_ids.add(wid)
    return registry, workflow_ids


def iter_plugin_files():
    """Yield (plugin_name, rel_path, Path) excluding tests/ and CHANGELOG.md."""
    for plugin_dir in sorted(PLUGINS_DIR.iterdir()):
        if not plugin_dir.is_dir():
            continue
        for dirpath, _, filenames in os.walk(plugin_dir):
            for fn in sorted(filenames):
                if not fn.endswith(SCAN_EXTENSIONS):
                    continue
                fp = Path(dirpath) / fn
                rel = fp.relative_to(plugin_dir)
                if rel.parts[0] == "tests" or fn == "CHANGELOG.md":
                    continue
                yield plugin_dir.name, rel.as_posix(), fp


class TestPluginWorkflowAlignment(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.registry, cls.workflow_ids = load_wrapper_registry()
        assert cls.registry, "Wrapper registry must not be empty"
        assert cls.workflow_ids, "Workflow registry must not be empty"

    def test_all_plugin_wrapper_ids_exist_in_registry(self):
        """Every full wrapper ID referenced by any plugin must exist in wrapper.yaml registry."""
        missing: list[str] = []
        for plugin, rel, fp in iter_plugin_files():
            text = fp.read_text(encoding="utf-8", errors="ignore")
            for m in FULL_WRAPPER_ID_RE.finditer(text):
                wid = m.group(1)
                if wid not in self.registry:
                    missing.append(f"{plugin}/{rel}: {wid}")
        self.assertEqual(
            missing,
            [],
            "Unregistered wrapper IDs referenced in plugins:\n  " + "\n  ".join(sorted(set(missing))),
        )

    def test_every_workflow_is_referenced_by_at_least_one_plugin(self):
        """Every registered workflow must be routed by at least one plugin."""
        referenced: set[str] = set()
        for _, _, fp in iter_plugin_files():
            text = fp.read_text(encoding="utf-8", errors="ignore")
            for m in FULL_WRAPPER_ID_RE.finditer(text):
                wid = m.group(1)
                if wid in self.workflow_ids:
                    referenced.add(wid)
        orphans = sorted(self.workflow_ids - referenced)
        self.assertEqual(
            orphans,
            [],
            "Orphaned workflows not referenced by any plugin:\n  " + "\n  ".join(orphans),
        )

    def test_agents_referencing_wrappers_have_wrapper_tools(self):
        """Every plugin agent that references any wrapper ID must declare all 7 wrapper_* tools."""
        failures: list[str] = []
        for agent_md in sorted(glob.glob(str(PLUGINS_DIR / "*" / "agents" / "*.md"))):
            path = Path(agent_md)
            text = path.read_text(encoding="utf-8")
            m = re.match(r"^---\n(.*?)\n---\n(.*)$", text, re.S)
            self.assertIsNotNone(m, f"Missing YAML frontmatter in {path}")
            frontmatter, body = m.group(1), m.group(2)
            refs = set(FULL_WRAPPER_ID_RE.findall(body)) | set(FULL_WRAPPER_ID_RE.findall(frontmatter))
            if not refs:
                continue
            missing_tools = sorted(t for t in REQUIRED_WRAPPER_TOOLS if t not in frontmatter)
            if missing_tools:
                rel = path.relative_to(ROOT).as_posix()
                failures.append(f"{rel} missing tools {missing_tools} (references {sorted(refs)[:3]})")
        self.assertEqual(
            failures,
            [],
            "Agents referencing wrappers without wrapper_* tools:\n  " + "\n  ".join(failures),
        )

    def test_plugins_with_workflows_have_workflow_skill(self):
        """Every domain plugin that owns an upstream workflow must provide a *-workflow/SKILL.md."""
        plugins_with_wf: set[str] = set()
        for plugin, _, fp in iter_plugin_files():
            text = fp.read_text(encoding="utf-8", errors="ignore")
            for m in FULL_WRAPPER_ID_RE.finditer(text):
                if m.group(1) in self.workflow_ids:
                    plugins_with_wf.add(plugin)
        # multi-omics integrates outputs from single-omics plugins rather than owning a single-omics workflow
        plugins_with_wf.discard("multi-omics")
        missing_skill: list[str] = []
        for plugin in sorted(plugins_with_wf):
            wf_skills = list((PLUGINS_DIR / plugin / "skills").glob("*-workflow/SKILL.md"))
            if not wf_skills:
                missing_skill.append(plugin)
        self.assertEqual(
            missing_skill,
            [],
            "Plugins referencing upstream workflows without a *-workflow/SKILL.md:\n  " + "\n  ".join(missing_skill),
        )

    def test_agent_skills_match_phi_package_manifest(self):
        """Every plugin agent's skills list must match phi-package.yaml components.skills."""
        mismatches: list[str] = []
        for plugin_dir in sorted(PLUGINS_DIR.iterdir()):
            if not plugin_dir.is_dir():
                continue
            manifest = plugin_dir / "phi-package.yaml"
            if not manifest.exists():
                continue
            mtxt = manifest.read_text(encoding="utf-8")
            pkg_skills = sorted(re.findall(r"^\s+-\s+skills/([a-zA-Z0-9_-]+)\s*$", mtxt, re.M))
            agent_mds = sorted((plugin_dir / "agents").glob("*.md"))
            if not agent_mds:
                continue
            agent_skills: set[str] = set()
            for am in agent_mds:
                atxt = am.read_text(encoding="utf-8")
                m = re.match(r"^---\n(.*?)\n---", atxt, re.S)
                if not m:
                    continue
                fm = m.group(1) + "\n"
                ms = re.search(r"^skills:\n((?:  - .+\n)+)", fm, re.M)
                if ms:
                    agent_skills |= set(re.findall(r"^\s+-\s+([a-zA-Z0-9_-]+)\s*$", ms.group(1), re.M))
            if sorted(agent_skills) != pkg_skills:
                mismatches.append(f"{plugin_dir.name}: agent={sorted(agent_skills)} != manifest={pkg_skills}")
        self.assertEqual(
            mismatches,
            [],
            "Agent skills list out of sync with phi-package.yaml:\n  " + "\n  ".join(mismatches),
        )


if __name__ == "__main__":
    unittest.main()
