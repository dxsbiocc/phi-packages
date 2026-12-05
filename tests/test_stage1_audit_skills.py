#!/usr/bin/env python3
"""Unit tests for Stage 1 deterministic audit script tools:
- prov_verify_lineage (resources/skills/research-provenance/scripts/verify_lineage.py)
- stat_grim_pcheck (resources/skills/statistical-review/scripts/grim_pcheck.py)
"""
from __future__ import annotations

import hashlib
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
VERIFY_LINEAGE = ROOT / "resources/skills/research-provenance/scripts/verify_lineage.py"
GRIM_PCHECK = ROOT / "resources/skills/statistical-review/scripts/grim_pcheck.py"

sys.path.insert(0, str(GRIM_PCHECK.parent))
import grim_pcheck as gp  # noqa: E402


def run_json(script: Path, args: list[str], cwd: Path) -> dict:
    proc = subprocess.run(
        [sys.executable, "-B", str(script), *args],
        cwd=str(cwd),
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise AssertionError(
            f"{script.name} failed (rc={proc.returncode}):\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )
    return json.loads(proc.stdout)


class TestProvVerifyLineage(unittest.TestCase):
    def test_clean_pass_with_sidecar_and_tables(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            raw_input = tdir / "cohort.tsv"
            raw_input.write_text("id\tstatus\nS1\t1\nS2\t0\n", encoding="utf-8")
            raw_sha = hashlib.sha256(raw_input.read_bytes()).hexdigest()

            cox_table = tdir / "cox_results.tsv"
            cox_table.write_text(
                "gene\tHR\tCI_low\tCI_high\tpvalue\tFDR\n"
                "TP53\t1.8421\t1.2104\t2.8012\t0.0041\t0.0182\n",
                encoding="utf-8",
            )
            sidecar = tdir / "cox_results.tsv.phi-artifact.json"
            sidecar.write_text(
                json.dumps(
                    {
                        "contractVersion": "1.0.0",
                        "kind": "table",
                        "file": "cox_results.tsv",
                        "mediaType": "text/tab-separated-values",
                        "title": "Cox PH Results",
                        "provenance": {
                            "createdAt": "2026-12-05T00:00:00Z",
                            "tool": "clin_cox",
                            "inputs": [{"path": "cohort.tsv", "sha256": raw_sha}],
                        },
                    }
                ),
                encoding="utf-8",
            )

            manuscript = tdir / "draft.md"
            manuscript.write_text(
                "# Results\n"
                "TP53 mutation was associated with worse survival (HR = 1.84, P = 0.004, FDR = 0.018).\n"
                "```python\n"
                "# Code block numbers must be ignored: HR = 9.99, P = 0.777\n"
                "```\n",
                encoding="utf-8",
            )

            res = run_json(
                VERIFY_LINEAGE,
                ["--manuscript", str(manuscript), "--project_root", str(tdir)],
                cwd=tdir,
            )
            self.assertEqual(res["status"], "PASS")
            self.assertEqual(res["artifacts_checked"], 1)
            self.assertEqual(res["stale_lineage"], [])
            self.assertEqual(res["claims_checked"], 3)
            self.assertEqual(res["orphan_numbers"], [])

    def test_catches_orphan_number_and_stale_sha256(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            raw_input = tdir / "cohort.tsv"
            raw_input.write_text("id\tstatus\nS1\t1\n", encoding="utf-8")
            old_sha = hashlib.sha256(raw_input.read_bytes()).hexdigest()

            # Mutate upstream input AFTER sidecar creation
            raw_input.write_text("id\tstatus\nS1\t0\n", encoding="utf-8")

            de_table = tdir / "de.tsv"
            de_table.write_text("gene\tlog2FC\tFDR\nEGFR\t2.15\t0.002\n", encoding="utf-8")
            (tdir / "de.tsv.phi-artifact.json").write_text(
                json.dumps(
                    {
                        "contractVersion": "1.0.0",
                        "kind": "table",
                        "file": "de.tsv",
                        "mediaType": "text/tab-separated-values",
                        "title": "DE Table",
                        "provenance": {
                            "createdAt": "2026-12-05T00:00:00Z",
                            "tool": "rna_de",
                            "inputs": [{"path": "cohort.tsv", "sha256": old_sha}],
                        },
                    }
                ),
                encoding="utf-8",
            )

            manuscript = tdir / "draft.md"
            manuscript.write_text(
                "EGFR was upregulated (log2FC = 2.15, FDR = 0.002), while AUC = 0.93 was ungrounded.\n",
                encoding="utf-8",
            )

            res = run_json(
                VERIFY_LINEAGE,
                ["--manuscript", str(manuscript), "--project_root", str(tdir)],
                cwd=tdir,
            )
            self.assertEqual(res["status"], "FAIL")
            self.assertEqual(len(res["stale_lineage"]), 1)
            self.assertEqual(res["stale_lineage"][0]["tag"], "[STALE_LINEAGE]")
            self.assertEqual(res["stale_lineage"][0]["reason"], "sha256_mismatch")
            self.assertEqual(len(res["orphan_numbers"]), 1)
            self.assertEqual(res["orphan_numbers"][0]["tag"], "[ORPHAN_NUMBER]")
            self.assertEqual(res["orphan_numbers"][0]["label"], "AUC")
            self.assertAlmostEqual(res["orphan_numbers"][0]["value"], 0.93)


class TestStatGrimPcheck(unittest.TestCase):
    def test_exact_p_value_precision(self) -> None:
        # Reference values verified against standard statistical tables / scipy.stats
        self.assertAlmostEqual(gp.exact_p_value("z", 1.9599639845), 0.05, places=7)
        self.assertAlmostEqual(gp.exact_p_value("t", 2.085963447, df1=20), 0.05, places=7)
        self.assertAlmostEqual(gp.exact_p_value("chi2", 3.84145882, df1=1), 0.05, places=7)
        self.assertAlmostEqual(gp.exact_p_value("F", 3.4928284767, df1=2, df2=20), 0.05, places=7)
        self.assertAlmostEqual(gp.exact_p_value("r", 0.5, df1=18), 0.02476956, places=6)

    def test_grim_consistency_unit(self) -> None:
        # 41 / 12 = 3.41666... -> 3.42 (valid); 3.45 is impossible for N=12 integers
        app_ok, ok, _ = gp.grim_consistent("3.42", 12)
        self.assertTrue(app_ok)
        self.assertTrue(ok)
        app_bad, bad, reason = gp.grim_consistent("3.45", 12)
        self.assertTrue(app_bad)
        self.assertFalse(bad)
        self.assertEqual(reason, "impossible_integer_mean")
        # N >= 100 with 2 decimals: GRIM not applicable
        app_large, _, _ = gp.grim_consistent("3.45", 120)
        self.assertFalse(app_large)

    def test_end_to_end_text_catches_grim_and_decision_errors(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            ms = tdir / "paper.md"
            ms.write_text(
                "Group A had mean = 3.42, n = 12 (valid), whereas Group B had mean = 3.45, n = 12 (impossible).\n"
                "Consistent t-test: t(20) = 2.50, p = 0.021.\n"
                "Decision flip error: t(20) = 1.80, p = 0.041.\n"
                "Inequality contradiction: chi2(1) = 2.00, p < 0.01.\n"
                "Consistent F-test: F(2, 20) = 5.10, p = 0.016.\n",
                encoding="utf-8",
            )
            res = run_json(GRIM_PCHECK, ["--input", str(ms)], cwd=tdir)
            self.assertEqual(res["status"], "FAIL")
            self.assertEqual(res["grim_checked"], 2)
            self.assertEqual(len(res["grim_failures"]), 1)
            self.assertEqual(res["grim_failures"][0]["mean"], "3.45")
            self.assertEqual(res["pcheck_checked"], 4)
            self.assertEqual(len(res["pcheck_discrepancies"]), 2)
            self.assertEqual(len(res["decision_errors"]), 2)

    def test_end_to_end_clean_csv_passes(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            tbl = tdir / "stats.csv"
            tbl.write_text(
                "mean,n,stat_type,statistic,df1,df2,p\n"
                "3.42,12,t,2.086,20,,0.050\n"
                "4.00,15,z,1.96,,,0.050\n",
                encoding="utf-8",
            )
            res = run_json(GRIM_PCHECK, ["--input", str(tbl)], cwd=tdir)
            self.assertEqual(res["status"], "PASS")
            self.assertEqual(res["grim_checked"], 2)
            self.assertEqual(res["pcheck_checked"], 2)


if __name__ == "__main__":
    unittest.main()
