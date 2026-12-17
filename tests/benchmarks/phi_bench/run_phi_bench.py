#!/usr/bin/env python3
"""Phi-Bench: Five-condition constraint-gradient benchmark harness (ClawBench pattern).

Evaluates deterministic correctness of Phi Packages skills across the five
constraint-gradient conditions:
  1. free_prompted
  2. retrieval_augmented
  3. skill_reasoning
  4. skill_execution  (executes versioned Phi script tools against curated ground truth)
  5. answer_supplied_control

Runs completely offline using curated biomedical & academic publishing
ground-truth micro-cases.
"""
from __future__ import annotations

import json
import shutil
import struct
import subprocess
import sys
import tempfile
import zipfile
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[3]
GRIM_SCRIPT = ROOT / "resources/skills/statistical-review/scripts/grim_pcheck.py"
LINEAGE_SCRIPT = ROOT / "resources/skills/research-provenance/scripts/verify_lineage.py"
DEID_SCRIPT = ROOT / "resources/plugins/clinical/skills/clinical-cohort-survival/scripts/clin_deidentify.R"
CHEM_STD_SCRIPT = ROOT / "resources/plugins/drug-discovery/skills/chem-preprocess/scripts/chem_standardize.py"
DOCX_INSPECT_SCRIPT = ROOT / "resources/skills/manuscript-writing/scripts/docx_inspect.py"
LATEX_REFS_SCRIPT = ROOT / "resources/skills/manuscript-review/scripts/check_compiled_refs.py"
PPTX_AUDIT_SCRIPT = ROOT / "resources/skills/paper-to-slides/scripts/audit_pptx_quality.py"
FIGURE_QA_SCRIPT = ROOT / "resources/plugins/visualization/skills/omics-visualization/scripts/audit_figure_qa.py"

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


def _write_minimal_tiff(path: Path, width: int, height: int, dpi: int = 300, samples: int = 3, compression: int = 5) -> None:
    """Write a minimal valid little-endian classic TIFF header + IFD for offline testing."""
    # Header (8 bytes) -> IFD at offset 8 -> 8 entries (2 + 8*12 + 4 = 102 bytes -> end 110)
    # XResolution rational at 110 (8 bytes), YResolution rational at 118 (8 bytes)
    ifd_offset = 8
    xres_offset = 110
    yres_offset = 118
    entries = [
        (256, 4, 1, struct.pack("<I", width)),           # ImageWidth
        (257, 4, 1, struct.pack("<I", height)),          # ImageLength
        (259, 3, 1, struct.pack("<HH", compression, 0)), # Compression (5=LZW)
        (262, 3, 1, struct.pack("<HH", 2, 0)),           # PhotometricInterpretation (2=RGB)
        (277, 3, 1, struct.pack("<HH", samples, 0)),     # SamplesPerPixel (3=RGB, 4=RGBA)
        (282, 5, 1, struct.pack("<I", xres_offset)),     # XResolution
        (283, 5, 1, struct.pack("<I", yres_offset)),     # YResolution
        (296, 3, 1, struct.pack("<HH", 2, 0)),           # ResolutionUnit (2=inch)
    ]
    buf = bytearray()
    buf += b"II" + struct.pack("<HI", 42, ifd_offset)
    buf += struct.pack("<H", len(entries))
    for tag, ftype, count, val in entries:
        buf += struct.pack("<HHI", tag, ftype, count) + val
    buf += struct.pack("<I", 0)  # next IFD offset = 0
    buf += struct.pack("<II", dpi, 1)
    buf += struct.pack("<II", dpi, 1)
    path.write_bytes(bytes(buf))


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
            r3 = _run_tool(CHEM_STD_SCRIPT, ["--compounds", str(cmpd), "--output_dir", str(tdir / "chem_out")], cwd=tdir)
            passed_3 = r3.get("tool") == "chem_standardize" and r3.get("n_output", 0) == 1
            cases.append({"id": "chem_canonical_dedup", "passed": passed_3, "tool": "chem_standardize"})

        # Case 4: Read-only .docx inspector (Zotero field code + OMML + placeholder)
        docx_path = tdir / "sample.docx"
        doc_xml = (
            '<?xml version="1.0" encoding="UTF-8"?>'
            '<w:document xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main" '
            'xmlns:m="http://schemas.openxmlformats.org/officeDocument/2006/math">'
            "<w:body>"
            '<w:p><w:pPr><w:pStyle w:val="Heading1"/></w:pPr><w:r><w:t>Results</w:t></w:r></w:p>'
            "<w:p><w:r><w:instrText>ADDIN ZOTERO_ITEM CSL_CITATION</w:instrText></w:r>"
            "<w:r><w:t>Pending check [TBD: p-value]</w:t></w:r><m:oMath/></w:p>"
            "</w:body></w:document>"
        )
        with zipfile.ZipFile(docx_path, "w") as zf:
            zf.writestr("word/document.xml", doc_xml)
        r4 = _run_tool(DOCX_INSPECT_SCRIPT, [str(docx_path)], cwd=tdir)
        passed_4 = (
            r4.get("ok") is True
            and r4["summary"]["headings"] == 1
            and r4["summary"]["citation_field_codes"] == 1
            and r4["summary"]["omml_equations"] == 1
            and r4["summary"]["unresolved_markers"] == 1
        )
        cases.append({"id": "docx_inspect_fields_and_markers", "passed": passed_4, "tool": "docx_inspect"})

        # Case 5: Offline LaTeX/BibTeX compiled reference auditor
        tex_dir = tdir / "latex_proj"
        tex_dir.mkdir()
        (tex_dir / "main.tex").write_text(
            "As shown in \\cite{smith2020,missing2025}, effect holds.\n",
            encoding="utf-8",
        )
        (tex_dir / "refs.bib").write_text(
            "@article{smith2020, title={A}}\n@article{smith2020, title={Dup}}\n@article{unused2019, title={U}}\n",
            encoding="utf-8",
        )
        (tex_dir / "main.log").write_text(
            "LaTeX Warning: Citation `missing2025' on page 2 undefined.\n",
            encoding="utf-8",
        )
        r5 = _run_tool(LATEX_REFS_SCRIPT, [str(tex_dir)], cwd=tdir)
        passed_5 = (
            r5.get("status") == "FAIL"
            and r5.get("undefined_in_bib") == ["missing2025"]
            and r5.get("duplicate_bib_keys") == ["smith2020"]
            and r5.get("unused_in_bib") == ["unused2019"]
            and r5.get("log_undefined_citations") == ["missing2025"]
        )
        cases.append({"id": "latex_compiled_refs_audit", "passed": passed_5, "tool": "check_compiled_refs"})

        # Case 6: Read-only .pptx quality linter (hard blockers + soft word warning)
        pptx_path = tdir / "deck.pptx"
        long_text = " ".join(f"word{i}" for i in range(95))
        slide_xml = (
            '<?xml version="1.0" encoding="UTF-8"?>'
            '<p:sld xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main" '
            'xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main">'
            "<p:cSld><p:spTree><p:sp><p:txBody><a:p>"
            f'<a:r><a:rPr sz="900"/><a:t>[TBD: metric] {long_text}</a:t></a:r>'
            "</a:p></p:txBody></p:sp></p:spTree></p:cSld></p:sld>"
        )
        rels_xml = (
            '<?xml version="1.0" encoding="UTF-8"?>'
            '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
            '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/image" '
            'Target="../media/missing.png"/>'
            "</Relationships>"
        )
        with zipfile.ZipFile(pptx_path, "w") as zf:
            zf.writestr("ppt/slides/slide1.xml", slide_xml)
            zf.writestr("ppt/slides/_rels/slide1.xml.rels", rels_xml)
        r6 = _run_tool(PPTX_AUDIT_SCRIPT, [str(pptx_path)], cwd=tdir)
        err_codes = {e["code"] for e in r6.get("errors", [])}
        warn_codes = {w["code"] for w in r6.get("warnings", [])}
        passed_6 = (
            r6.get("status") == "FAIL"
            and {"UNRESOLVED_PLACEHOLDER", "FONT_TOO_SMALL", "MISSING_MEDIA"}.issubset(err_codes)
            and "WORD_BUDGET_EXCEEDED" in warn_codes
        )
        cases.append({"id": "pptx_quality_hard_and_soft_gates", "passed": passed_6, "tool": "audit_pptx_quality"})

        # Case 7: Streaming TIFF IFD figure QA ground truth
        tiff_path = tdir / "fig1.tiff"
        _write_minimal_tiff(tiff_path, width=1800, height=1200, dpi=300, samples=3, compression=5)
        (tdir / "fig1.tiff.phi-artifact.json").write_text("{}", encoding="utf-8")
        r7 = _run_tool(FIGURE_QA_SCRIPT, ["--figure", str(tiff_path)], cwd=tdir)
        passed_7 = (
            r7.get("status") == "PASS"
            and r7["metadata"].get("format") == "tiff"
            and r7["metadata"].get("compression") == "LZW"
            and r7["metadata"].get("color_mode") == "RGB"
        )
        cases.append({"id": "figure_qa_streaming_tiff_ifd", "passed": passed_7, "tool": "audit_figure_qa"})

    n_pass = sum(1 for c in cases if c["passed"])
    return {
        "benchmark": "phi-bench",
        "version": "1.1.0",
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
