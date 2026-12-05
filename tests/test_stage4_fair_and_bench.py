#!/usr/bin/env python3
"""Tests for Stage 4:
- 4.1: prov_export_bundle (FAIR reproducibility archive & Material Passport hash)
- 4.2: audit_figure_qa.py (deterministic PNG DPI / width / aspect-ratio / sidecar Critic Loop)
- 4.3: phi-bench five-condition constraint-gradient runner
"""
from __future__ import annotations

import hashlib
import json
import struct
import subprocess
import sys
import tempfile
import unittest
import zipfile
import zlib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
EXPORT_BUNDLE = ROOT / "resources/skills/research-provenance/scripts/export_bundle.py"
FIGURE_QA = ROOT / "resources/plugins/visualization/skills/omics-visualization/scripts/audit_figure_qa.py"
PHI_BENCH = ROOT / "tests/benchmarks/phi_bench/run_phi_bench.py"


def make_minimal_png(path: Path, width: int, height: int, dpi: float | None = 300.0) -> None:
    def chunk(ctype: bytes, data: bytes) -> bytes:
        c = ctype + data
        return struct.pack(">I", len(data)) + c + struct.pack(">I", zlib.crc32(c) & 0xFFFFFFFF)

    sig = b"\x89PNG\r\n\x1a\n"
    ihdr = chunk(b"IHDR", struct.pack(">IIBBBBB", width, height, 8, 2, 0, 0, 0))
    phys = b""
    if dpi is not None:
        ppm = int(round(dpi * 39.37007874))
        phys = chunk(b"pHYs", struct.pack(">IIB", ppm, ppm, 1))
    # Minimal 1-byte compressed IDAT placeholder (valid chunk structure for header/pHYs audit)
    idat = chunk(b"IDAT", zlib.compress(b"\x00" * 4))
    iend = chunk(b"IEND", b"")
    path.write_bytes(sig + ihdr + phys + idat + iend)


class TestStage4FairAndBench(unittest.TestCase):
    def test_prov_export_bundle_and_zip_archive(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            tbl = tdir / "cox.tsv"
            tbl.write_text("gene\tHR\nTP53\t1.85\n", encoding="utf-8")
            (tdir / "cox.tsv.phi-artifact.json").write_text(
                json.dumps(
                    {
                        "contractVersion": "1.0.0",
                        "kind": "table",
                        "file": "cox.tsv",
                        "mediaType": "text/tab-separated-values",
                        "title": "Cox Table",
                        "provenance": {
                            "createdAt": "2026-12-05T00:00:00Z",
                            "tool": "clin_cox",
                            "skill": "survival-workflow",
                            "parameters": {"mode": "multivariable"},
                        },
                    }
                ),
                encoding="utf-8",
            )
            (tdir / "research_ledger.json").write_text(
                json.dumps({"hypotheses": [{"id": "H1", "status": "supported"}]}),
                encoding="utf-8",
            )

            out_bundle = tdir / "reproducibility_bundle"
            proc = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(EXPORT_BUNDLE),
                    "--project_root",
                    str(tdir),
                    "--output_dir",
                    str(out_bundle),
                    "--title",
                    "Lung Immune Atlas",
                    "--guideline",
                    "TRIPOD+AI",
                    "--zip",
                ],
                cwd=str(tdir),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            res = json.loads(proc.stdout)
            self.assertEqual(res["status"], "EXPORTED")
            self.assertEqual(res["artifacts_bundled"], 1)
            self.assertTrue(res["ledger_included"])
            self.assertEqual(res["guideline"], "TRIPOD+AI")
            self.assertEqual(len(res["passport_hash"]), 64)

            for fname in (
                "manifest.json",
                "checksums.sha256",
                "environment_locks.json",
                "replay.sh",
                "EQUATOR_CHECKLIST.md",
                "CITATION.cff",
            ):
                self.assertTrue((out_bundle / fname).is_file(), f"missing {fname}")

            zip_path = Path(res["zip_archive"])
            self.assertTrue(zip_path.is_file())
            with zipfile.ZipFile(zip_path, "r") as zf:
                names = set(zf.namelist())
                self.assertIn("manifest.json", names)
                self.assertIn("checksums.sha256", names)

            # Verify recorded sha256 matches actual cox.tsv
            expected_sha = hashlib.sha256(tbl.read_bytes()).hexdigest()
            self.assertIn(expected_sha, (out_bundle / "checksums.sha256").read_text(encoding="utf-8"))

    def test_figure_qa_catches_low_dpi_and_passes_publication_png(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            low_png = tdir / "bad.png"
            make_minimal_png(low_png, width=600, height=500, dpi=72.0)

            p1 = subprocess.run(
                [sys.executable, "-B", str(FIGURE_QA), "--figure", str(low_png)],
                cwd=str(tdir),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(p1.returncode, 0, p1.stderr)
            r1 = json.loads(p1.stdout)
            self.assertEqual(r1["status"], "NEEDS_REVISION")
            codes = {i["code"] for i in r1["issues"]}
            self.assertIn("LOW_DPI", codes)
            self.assertIn("LOW_PIXEL_WIDTH", codes)
            self.assertIn("MISSING_SIDECAR", codes)

            good_png = tdir / "good.png"
            make_minimal_png(good_png, width=1800, height=1200, dpi=300.0)
            (tdir / "good.png.phi-artifact.json").write_text("{}", encoding="utf-8")
            p2 = subprocess.run(
                [sys.executable, "-B", str(FIGURE_QA), "--figure", str(good_png)],
                cwd=str(tdir),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(p2.returncode, 0, p2.stderr)
            r2 = json.loads(p2.stdout)
            self.assertEqual(r2["status"], "PASS")

    def test_phi_bench_skill_execution_passes_all_ground_truth_cases(self) -> None:
        proc = subprocess.run(
            [sys.executable, "-B", str(PHI_BENCH)],
            cwd=str(ROOT),
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        res = json.loads(proc.stdout)
        self.assertEqual(res["condition"], "skill_execution")
        self.assertEqual(res["pass_rate"], 1.0)
        self.assertEqual(res["passed_cases"], res["total_cases"])


if __name__ == "__main__":
    unittest.main()
