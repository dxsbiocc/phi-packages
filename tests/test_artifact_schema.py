#!/usr/bin/env python3
"""Regression tests for Phase 0 (B-01 x-scientificContext & D-01 artifact schema gate)."""
from __future__ import annotations

import importlib.util
import io
import json
import re
import sys
import tempfile
import unittest
from contextlib import redirect_stderr
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tests"))
sys.path.insert(0, str(ROOT / "scripts" / "lib"))

import conftest as artifact_gate  # noqa: E402
import scientific_context_gate as scg  # noqa: E402


def _load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class TestPhase0ArtifactSchemaAndScientificContext(unittest.TestCase):
    def test_no_unprefixed_scientific_context_descriptor_writes_in_resources(self) -> None:
        """B-01: no script under resources/ may write unprefixed ['scientificContext'] to descriptors."""
        pattern = re.compile(r"""\[["']scientificContext["']\]""")
        offenders: list[str] = []
        for py in sorted((ROOT / "resources").rglob("*.py")):
            if "__pycache__" in py.parts:
                continue
            for lineno, line in enumerate(py.read_text(encoding="utf-8").splitlines(), start=1):
                if pattern.search(line):
                    offenders.append(f"{py.relative_to(ROOT)}:{lineno}: {line.strip()}")
        self.assertEqual(offenders, [], f"Found unprefixed scientificContext writes:\n" + "\n".join(offenders))

    def test_write_artifact_with_scientific_context_passes_schema_and_gate_reader(self) -> None:
        """B-01 regression: write_artifact emits x-scientificContext, passes schema, and gate reads genomeBuild."""
        crispr_common = _load_module(
            "crispr_guide_common",
            ROOT / "resources/plugins/crispr/skills/guide-design-workflow/scripts/_common.py",
        )
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            table_path = tdir / "variants.tsv"
            table_path.write_text("chrom\tpos\nchr1\t100\n", encoding="utf-8")

            crispr_common.write_artifact(
                table_path,
                tool="guide_design",
                title="Test variants with scientific context",
                shape=(1, 2),
                scientific_context={"genomeBuild": "GRCh38", "valueSemantics": "raw_counts"},
            )

            sidecar = Path(str(table_path) + ".phi-artifact.json")
            self.assertTrue(sidecar.is_file())
            artifact_gate.validate_artifact_sidecar(sidecar)

            data = json.loads(sidecar.read_text(encoding="utf-8"))
            self.assertIn("x-scientificContext", data)
            self.assertNotIn("scientificContext", data)

            err_buf = io.StringIO()
            with redirect_stderr(err_buf):
                ctx = scg.load_scientific_context(table_path)
            self.assertEqual(ctx.get("genomeBuild"), "GRCh38")
            self.assertEqual(err_buf.getvalue(), "")

            # Also verify clinical-germline write_artifact when pandas/numpy are installed
            if all(importlib.util.find_spec(m) is not None for m in ("numpy", "pandas")):
                germ_common = _load_module(
                    "clinical_germline_common",
                    ROOT / "resources/plugins/clinical-germline/skills/germline-workflow/scripts/_common.py",
                )
                germ_table = tdir / "germline.tsv"
                germ_table.write_text("gene\tclass\nSCN1A\tPathogenic\n", encoding="utf-8")
                germ_common.write_artifact(
                    germ_table,
                    tool="germ_vcf_filter",
                    title="Germline candidates",
                    shape=(1, 2),
                    scientific_context={"genomeBuild": "GRCh38"},
                )
                artifact_gate.validate_artifact_sidecar(Path(str(germ_table) + ".phi-artifact.json"))
                self.assertEqual(scg.load_scientific_context(germ_table).get("genomeBuild"), "GRCh38")

    def test_gate_reader_warns_on_deprecated_unprefixed_scientific_context(self) -> None:
        """B-01 compatibility: gate library still reads legacy scientificContext but warns on stderr."""
        with tempfile.TemporaryDirectory() as tmp:
            table_path = Path(tmp) / "legacy.tsv"
            table_path.write_text("gene\tval\nTP53\t1\n", encoding="utf-8")
            sidecar = Path(str(table_path) + ".phi-artifact.json")
            sidecar.write_text(
                json.dumps(
                    {
                        "contractVersion": "1.0.0",
                        "kind": "table",
                        "file": "legacy.tsv",
                        "mediaType": "text/tab-separated-values",
                        "title": "Legacy sidecar",
                        "provenance": {"createdAt": "2026-12-09T00:00:00Z", "tool": "legacy_tool"},
                        "scientificContext": {"genomeBuild": "GRCh37"},
                    }
                ),
                encoding="utf-8",
            )
            err_buf = io.StringIO()
            with redirect_stderr(err_buf):
                ctx = scg.load_scientific_context(table_path)
            self.assertEqual(ctx.get("genomeBuild"), "GRCh37")
            self.assertIn("deprecated", err_buf.getvalue().lower())
            self.assertIn("scientificContext", err_buf.getvalue())

    def test_d01_validator_rejects_illegal_key_and_reports_file_and_field(self) -> None:
        """D-01 negative test: illegal top-level key fails validation with file path and field name."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            art = tdir / "bad.tsv"
            art.write_text("a\tb\n1\t2\n", encoding="utf-8")
            sidecar = tdir / "bad.tsv.phi-artifact.json"
            sidecar.write_text(
                json.dumps(
                    {
                        "contractVersion": "1.0.0",
                        "kind": "table",
                        "file": "bad.tsv",
                        "mediaType": "text/tab-separated-values",
                        "title": "Invalid descriptor",
                        "provenance": {"createdAt": "2026-12-09T00:00:00Z", "tool": "test_tool"},
                        "scientificContext": {"genomeBuild": "GRCh38"},
                    }
                ),
                encoding="utf-8",
            )
            with self.assertRaises(AssertionError) as cm:
                artifact_gate.validate_artifacts_in_dir(tdir)
            msg = str(cm.exception)
            self.assertIn("bad.tsv.phi-artifact.json", msg)
            self.assertIn("scientificContext", msg)

    def test_d01_validator_rejects_filename_mismatch_and_missing_artifact(self) -> None:
        """D-01 negative test: mismatched file field or missing target artifact fails validation."""
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            # Case 1: missing described artifact
            sidecar_missing = tdir / "ghost.tsv.phi-artifact.json"
            sidecar_missing.write_text(
                json.dumps(
                    {
                        "contractVersion": "1.0.0",
                        "kind": "table",
                        "file": "ghost.tsv",
                        "mediaType": "text/tab-separated-values",
                        "title": "Missing target",
                        "provenance": {"createdAt": "2026-12-09T00:00:00Z", "tool": "test_tool"},
                    }
                ),
                encoding="utf-8",
            )
            with self.assertRaises(AssertionError) as cm1:
                artifact_gate.validate_artifact_sidecar(sidecar_missing)
            self.assertIn("ghost.tsv", str(cm1.exception))

            # Case 2: file field does not match sidecar filename
            real = tdir / "real.tsv"
            real.write_text("x\n1\n", encoding="utf-8")
            sidecar_mismatch = tdir / "real.tsv.phi-artifact.json"
            sidecar_mismatch.write_text(
                json.dumps(
                    {
                        "contractVersion": "1.0.0",
                        "kind": "table",
                        "file": "other.tsv",
                        "mediaType": "text/tab-separated-values",
                        "title": "Mismatched filename",
                        "provenance": {"createdAt": "2026-12-09T00:00:00Z", "tool": "test_tool"},
                    }
                ),
                encoding="utf-8",
            )
            with self.assertRaises(AssertionError) as cm2:
                artifact_gate.validate_artifact_sidecar(sidecar_mismatch)
            self.assertIn("file", str(cm2.exception))
            self.assertIn("real.tsv.phi-artifact.json", str(cm2.exception))


if __name__ == "__main__":
    unittest.main()
