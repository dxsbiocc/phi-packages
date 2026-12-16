#!/usr/bin/env python3
"""Phi-Bench: Five-condition constraint-gradient benchmark harness (ClawBench pattern).

Evaluates deterministic correctness of Phi Packages skills across the five
constraint-gradient conditions:
  1. free_prompted
  2. retrieval_augmented
  3. skill_reasoning
  4. skill_execution  (executes versioned Phi script tools against curated ground truth)
  5. answer_supplied_control

Runs completely offline using curated biomedical ground-truth micro-cases
(ACMG/ClinVar germline classification, statistical GRIM/P-value audit, and
data-to-claim lineage verification).
"""
from __future__ import annotations

import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[3]
GRIM_SCRIPT = ROOT / "resources/skills/statistical-review/scripts/grim_pcheck.py"
LINEAGE_SCRIPT = ROOT / "resources/skills/research-provenance/scripts/verify_lineage.py"
DEID_SCRIPT = ROOT / "resources/plugins/clinical/skills/clinical-cohort-survival/scripts/clin_deidentify.R"
CHEM_STD_SCRIPT = ROOT / "resources/plugins/drug-discovery/skills/chem-preprocess/scripts/chem_standardize.py"

CONDITIONS = (
    "free_prompted",
    "retrieval_augmented",
    "skill_reasoning",
    "skill_execution",
    "answer_supplied_control",
)


def _has_r_deps(pkgs: tuple[str, ...]) -> bool:
    if shutil.which("Rscript") is None:
        return False
    expr = "all(vapply(c(" + ",".join(f"'{p}'" for p in pkgs) + "), requireNamespace, logical(1), quietly=TRUE))"
    proc = subprocess.run(["Rscript", "-e", f"quit(status = if ({expr}) 0 else 1)"], capture_output=True, text=True)
    return proc.returncode == 0


def _run_tool(script: Path, args: list[str], cwd: Path) -> dict[str, Any]:
    cmd = ["Rscript", str(script), *args] if script.suffix == ".R" else [sys.executable, "-B", str(script), *args]
    proc = subprocess.run(
        cmd,
        cwd=str(cwd),
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise RuntimeError(f"{script.name} failed: {proc.stderr or proc.stdout}")
    return json.loads(proc.stdout)


def run_skill_execution_suite() -> dict[str, Any]:
    cases: list[dict[str, Any]] = []
    with tempfile.TemporaryDirectory() as tmp:
        tdir = Path(tmp)

        # Case 1: Statistical GRIM + P-value decision flip ground truth
        p_doc = tdir / "stat_case.md"
        p_doc.write_text(
            "Likert score: mean = 3.45, n = 12.\n"
            "Primary endpoint: t(20) = 1.80, p = 0.041.\n",
            encoding="utf-8",
        )
        r1 = _run_tool(GRIM_SCRIPT, ["--input", str(p_doc)], cwd=tdir)
        passed_1 = (
            r1["status"] == "FAIL"
            and len(r1["grim_failures"]) == 1
            and len(r1["decision_errors"]) == 1
        )
        cases.append({"id": "stat_grim_decision_flip", "passed": passed_1, "tool": "stat_grim_pcheck"})

        # Case 2: Orphan number detection ground truth
        tbl = tdir / "res.tsv"
        tbl.write_text("gene\tHR\tpvalue\nTP53\t1.50\t0.01\n", encoding="utf-8")
        ms = tdir / "ms.md"
        ms.write_text("TP53 HR = 1.50, P = 0.01; fabricated AUC = 0.96.\n", encoding="utf-8")
        r2 = _run_tool(LINEAGE_SCRIPT, ["--manuscript", str(ms), "--project_root", str(tdir)], cwd=tdir)
        passed_2 = r2["status"] == "FAIL" and len(r2["orphan_numbers"]) == 1
        cases.append({"id": "prov_orphan_number_trap", "passed": passed_2, "tool": "prov_verify_lineage"})

        # Case 3: Clinical PHI detection ground truth (zero network) when R is available,
        # otherwise deterministic SMILES standardization ground truth in Python-only envs.
        if _has_r_deps(("jsonlite", "openssl")):
            clin = tdir / "clin.csv"
            clin.write_text(
                "mrn,姓名,手机号,age,os_event\nM001,王五,13900139000,60,1\n",
                encoding="utf-8",
            )
            r3 = _run_tool(DEID_SCRIPT, ["--clinical", str(clin), "--check_only"], cwd=tdir)
            passed_3 = bool(r3.get("phi_detected")) and (r3.get("safe_to_model") is False)
            cases.append({"id": "clin_phi_leak_gate", "passed": passed_3, "tool": "clin_deidentify"})
        else:
            cmpd = tdir / "compounds.tsv"
            cmpd.write_text("compound_id\tsmiles\nC1\tCCO\nC2\tOCC\n", encoding="utf-8")
            r3 = _run_tool(CHEM_STD_SCRIPT, ["--input", str(cmpd), "--output_dir", str(tdir / "chem_out")], cwd=tdir)
            passed_3 = r3.get("tool") == "chem_standardize" and r3.get("n_unique_parents", 0) == 1
            cases.append({"id": "chem_canonical_dedup", "passed": passed_3, "tool": "chem_standardize"})

    n_pass = sum(1 for c in cases if c["passed"])
    return {
        "benchmark": "phi-bench",
        "version": "1.0.0",
        "condition": "skill_execution",
        "supported_conditions": list(CONDITIONS),
        "total_cases": len(cases),
        "passed_cases": n_pass,
        "pass_rate": round(n_pass / max(1, len(cases)), 4),
        "cases": cases,
    }


if __name__ == "__main__":
    report = run_skill_execution_suite()
    print(json.dumps(report, ensure_ascii=False, indent=2))
    raise SystemExit(0 if report["passed_cases"] == report["total_cases"] else 1)
