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
                            "skill": "clinical-workflow",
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

    @staticmethod
    def _write_minimal_tiff(
        p: Path,
        width: int,
        height: int,
        dpi_x: int,
        samples: int = 3,
        compression: int = 5,
        res_unit: int = 2,
        dpi_y: int | None = None,
    ) -> None:
        y_val = dpi_x if dpi_y is None else dpi_y
        entries = [
            (256, 4, 1, struct.pack("<I", width)),
            (257, 4, 1, struct.pack("<I", height)),
            (259, 3, 1, struct.pack("<HH", compression, 0)),
            (262, 3, 1, struct.pack("<HH", 2, 0)),
            (277, 3, 1, struct.pack("<HH", samples, 0)),
            (282, 5, 1, struct.pack("<I", 110)),
            (283, 5, 1, struct.pack("<I", 118)),
            (296, 3, 1, struct.pack("<HH", res_unit, 0)),
        ]
        buf = bytearray(b"II" + struct.pack("<HI", 42, 8) + struct.pack("<H", len(entries)))
        for tag, ftype, count, val in entries:
            buf += struct.pack("<HHI", tag, ftype, count) + val
        buf += struct.pack("<III", 0, dpi_x, 1) + struct.pack("<II", y_val, 1)
        p.write_bytes(bytes(buf))

    def test_figure_qa_streaming_tiff_ifd_and_rgba_check(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            good_tif = tdir / "pub.tiff"
            self._write_minimal_tiff(good_tif, 1800, 1200, 300, 3, 5)
            (tdir / "pub.tiff.phi-artifact.json").write_text("{}", encoding="utf-8")
            p1 = subprocess.run(
                [sys.executable, "-B", str(FIGURE_QA), "--figure", str(good_tif)],
                cwd=str(tdir),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(p1.returncode, 0, p1.stderr)
            r1 = json.loads(p1.stdout)
            self.assertEqual(r1["status"], "PASS")
            self.assertEqual(r1["metadata"]["compression"], "LZW")
            self.assertEqual(r1["metadata"]["color_mode"], "RGB")

            rgba_tif = tdir / "rgba_low.tiff"
            self._write_minimal_tiff(rgba_tif, 800, 600, 150, 4, 1)
            p2 = subprocess.run(
                [sys.executable, "-B", str(FIGURE_QA), "--figure", str(rgba_tif), "--no_require_sidecar"],
                cwd=str(tdir),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(p2.returncode, 0, p2.stderr)
            r2 = json.loads(p2.stdout)
            self.assertEqual(r2["status"], "NEEDS_REVISION")
            codes = {i["code"] for i in r2["issues"]}
            self.assertIn("TIFF_ALPHA_CHANNEL", codes)
            self.assertIn("LOW_DPI", codes)
            self.assertIn("LOW_PIXEL_WIDTH", codes)

    def test_docx_and_pptx_scripts_reject_xxe_entities(self) -> None:
        docx_script = ROOT / "resources/skills/manuscript-writing/scripts/docx_inspect.py"
        pptx_script = ROOT / "resources/skills/paper-to-slides/scripts/audit_pptx_quality.py"
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            xxe_xml = '<?xml version="1.0"?><!DOCTYPE foo [<!ENTITY xxe SYSTEM "file:///etc/passwd">]><root>&xxe;</root>'
            bad_docx = tdir / "xxe.docx"
            with zipfile.ZipFile(bad_docx, "w") as zf:
                zf.writestr("word/document.xml", xxe_xml)
            p_doc = subprocess.run(
                [sys.executable, "-B", str(docx_script), str(bad_docx)],
                cwd=str(tdir),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(p_doc.returncode, 1)
            self.assertIn("DOCTYPE", p_doc.stdout)

            bad_pptx = tdir / "xxe.pptx"
            with zipfile.ZipFile(bad_pptx, "w") as zf:
                zf.writestr("ppt/slides/slide1.xml", xxe_xml)
            p_ppt = subprocess.run(
                [sys.executable, "-B", str(pptx_script), str(bad_pptx)],
                cwd=str(tdir),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(p_ppt.returncode, 1)
            self.assertIn("DOCTYPE", p_ppt.stdout)

            # Zip Bomb entry-count cap (>2000 entries) rejection
            bomb_docx = tdir / "bomb.docx"
            with zipfile.ZipFile(bomb_docx, "w") as zf:
                zf.writestr("word/document.xml", "<w:document/>")
                for i in range(2005):
                    zf.writestr(f"e/{i}", "")
            p_bomb = subprocess.run(
                [sys.executable, "-B", str(docx_script), str(bomb_docx)],
                cwd=str(tdir),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(p_bomb.returncode, 1)
            self.assertIn("exceeds limit", p_bomb.stdout)

    def test_cjk_counts_biblatex_input_and_tiff_edge_cases(self) -> None:
        docx_script = ROOT / "resources/skills/manuscript-writing/scripts/docx_inspect.py"
        latex_script = ROOT / "resources/skills/manuscript-review/scripts/check_compiled_refs.py"
        pptx_script = ROOT / "resources/skills/paper-to-slides/scripts/audit_pptx_quality.py"
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)

            # 1. docx CJK word count + header placeholder detection
            zh_docx = tdir / "zh.docx"
            with zipfile.ZipFile(zh_docx, "w") as zf:
                zf.writestr(
                    "word/document.xml",
                    '<?xml version="1.0"?><w:document xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">'
                    "<w:body><w:p><w:r><w:t>单细胞测序揭示肿瘤耐药机制</w:t></w:r></w:p></w:body></w:document>",
                )
                zf.writestr(
                    "word/header1.xml",
                    '<?xml version="1.0"?><w:hdr xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">'
                    "<w:p><w:r><w:t>[TBD: running title]</w:t></w:r></w:p></w:hdr>",
                )
            p_zh = subprocess.run([sys.executable, "-B", str(docx_script), str(zh_docx)], capture_output=True, text=True)
            self.assertEqual(p_zh.returncode, 0, p_zh.stderr)
            r_zh = json.loads(p_zh.stdout)
            self.assertEqual(r_zh["summary"]["words"], 13)
            self.assertEqual(r_zh["summary"]["unresolved_markers"], 1)

            # 2. pptx CJK count + superscript non-false-positive + rels path traversal
            edge_pptx = tdir / "edge.pptx"
            slide_xml = (
                '<?xml version="1.0"?><p:sld xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main" '
                'xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main"><p:cSld><p:spTree><p:sp><p:txBody><a:p>'
                f'<a:r><a:rPr sz="1600"/><a:t>{"细胞亚群分析" * 16}</a:t></a:r>'
                '<a:r><a:rPr sz="800" baseline="30000"/><a:t>1</a:t></a:r>'
                '<a:r><a:rPr sz="800"/><a:t>   </a:t></a:r>'
                "</a:p></p:txBody></p:sp></p:spTree></p:cSld></p:sld>"
            )
            rels_xml = (
                '<?xml version="1.0"?><Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/image" '
                'Target="../../../etc/passwd"/></Relationships>'
            )
            with zipfile.ZipFile(edge_pptx, "w") as zf:
                zf.writestr("ppt/slides/slide1.xml", slide_xml)
                zf.writestr("ppt/slides/_rels/slide1.xml.rels", rels_xml)
            p_pp = subprocess.run([sys.executable, "-B", str(pptx_script), str(edge_pptx)], capture_output=True, text=True)
            self.assertEqual(p_pp.returncode, 0, p_pp.stderr)
            r_pp = json.loads(p_pp.stdout)
            err_codes = {e["code"] for e in r_pp["errors"]}
            warn_codes = {w["code"] for w in r_pp["warnings"]}
            self.assertNotIn("FONT_TOO_SMALL", err_codes)
            self.assertIn("UNSAFE_REL_TARGET", err_codes)
            self.assertIn("WORD_BUDGET_EXCEEDED", warn_codes)

            # 3. check_compiled_refs: BibLaTeX \textcite + recursive \input + backup/ ignored
            proj = tdir / "texproj"
            (proj / "sections").mkdir(parents=True)
            (proj / "backup").mkdir()
            (proj / "main.tex").write_text("\\input{sections/res}\n", encoding="utf-8")
            (proj / "sections/res.tex").write_text("See \\textcite{k1} and \\parencite{k2}.\n", encoding="utf-8")
            (proj / "refs.bib").write_text("@article{k1, title={A}}\n% @article{k1, title={Commented}}\n", encoding="utf-8")
            (proj / "backup/old.bib").write_text("@article{k1, title={OldDup}}\n", encoding="utf-8")
            p_tx = subprocess.run([sys.executable, "-B", str(latex_script), str(proj / "main.tex")], capture_output=True, text=True)
            self.assertEqual(p_tx.returncode, 0, p_tx.stderr)
            r_tx = json.loads(p_tx.stdout)
            self.assertEqual(r_tx["undefined_in_bib"], ["k2"])
            self.assertEqual(r_tx["duplicate_bib_keys"], [])

            # 4. audit_figure_qa: TIFF ResolutionUnit==1 (no fake LOW_DPI), BigTIFF, optional_checks contract
            big_tif = tdir / "big.tiff"
            big_tif.write_bytes(b"II" + struct.pack("<HI", 43, 8) + b"\x00" * 16)
            p_big = subprocess.run(
                [sys.executable, "-B", str(FIGURE_QA), "--figure", str(big_tif), "--no_require_sidecar"],
                capture_output=True,
                text=True,
            )
            r_big = json.loads(p_big.stdout)
            self.assertIn("UNSUPPORTED_BIGTIFF", {i["code"] for i in r_big["issues"]})

            unit1_tif = tdir / "unit1.tiff"
            self._write_minimal_tiff(unit1_tif, 1800, 1200, 1, 3, 5, res_unit=1)
            p_u1 = subprocess.run(
                [sys.executable, "-B", str(FIGURE_QA), "--figure", str(unit1_tif), "--no_require_sidecar"],
                capture_output=True,
                text=True,
            )
            r_u1 = json.loads(p_u1.stdout)
            self.assertEqual(r_u1["status"], "PASS")
            self.assertIsNone(r_u1["metadata"]["dpi_x"])
            self.assertIn(r_u1["optional_checks"]["grayscale_contrast"]["status"], ("checked", "skipped"))

            # 5. Regression checks: nocite{*}, \\% comments, display oMathPara dedup + footnote fields,
            #    split PPTX placeholder runs + OPC root-absolute media targets, anisotropic TIFF DPI & corrupt PNG IHDR
            nocite_dir = tdir / "nocite_proj"
            (nocite_dir / "refs").mkdir(parents=True)
            (nocite_dir / "main.tex").write_text(
                "Line break \\\\% \\cite{fake_commented}\n\\nocite{*}\n",
                encoding="utf-8",
            )
            (nocite_dir / "refs/lib.bib").write_text(
                "@article{real1, title={100% pure}, url={https://example.org/a%20b}, note={see @fake(x, y)}}\n",
                encoding="utf-8",
            )
            (nocite_dir / "main.aux").write_text("\\citation{*}\n\\bibcite{real1}{1}\n", encoding="utf-8")
            p_nc = subprocess.run([sys.executable, "-B", str(latex_script), str(nocite_dir / "main.tex")], capture_output=True, text=True)
            self.assertEqual(p_nc.returncode, 0, p_nc.stderr)
            r_nc = json.loads(p_nc.stdout)
            self.assertEqual(r_nc["status"], "PASS")
            self.assertEqual(r_nc["undefined_in_bib"], [])
            self.assertEqual(r_nc["aux_unresolved"], [])
            self.assertEqual(r_nc["unused_in_bib"], [])
            self.assertEqual(r_nc["summary"]["bib_entries_count"], 1)

            omml_docx = tdir / "omml_fn.docx"
            with zipfile.ZipFile(omml_docx, "w") as zf:
                zf.writestr(
                    "word/document.xml",
                    '<?xml version="1.0"?><w:document xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main" '
                    'xmlns:m="http://schemas.openxmlformats.org/officeDocument/2006/math">'
                    "<w:body><w:p><m:oMathPara><m:oMath/></m:oMathPara></w:p></w:body></w:document>",
                )
                zf.writestr(
                    "word/footnotes.xml",
                    '<?xml version="1.0"?><w:footnotes xmlns:w="http://schemas.openxmlformats.org/wordprocessingml/2006/main">'
                    "<w:footnote><w:p><w:r><w:instrText>ADDIN ZOTERO_ITEM CSL_CITATION</w:instrText></w:r></w:p></w:footnote></w:footnotes>",
                )
            p_om = subprocess.run([sys.executable, "-B", str(docx_script), str(omml_docx)], capture_output=True, text=True)
            self.assertEqual(p_om.returncode, 0, p_om.stderr)
            r_om = json.loads(p_om.stdout)
            self.assertEqual(r_om["summary"]["omml_equations"], 1)
            self.assertEqual(r_om["summary"]["citation_field_codes"], 1)

            split_pptx = tdir / "split.pptx"
            split_slide = (
                '<?xml version="1.0"?><p:sld xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main" '
                'xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main"><p:cSld><p:spTree><p:sp><p:txBody><a:p>'
                '<a:r><a:rPr sz="1600"/><a:t>[</a:t></a:r>'
                '<a:r><a:rPr sz="1600"/><a:t>TBD</a:t></a:r>'
                '<a:r><a:rPr sz="1600"/><a:t>: panel]</a:t></a:r>'
                "</a:p></p:txBody></p:sp></p:spTree></p:cSld></p:sld>"
            )
            abs_rels = (
                '<?xml version="1.0"?><Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'
                '<Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/image" '
                'Target="/ppt/media/fig%201.png"/></Relationships>'
            )
            with zipfile.ZipFile(split_pptx, "w") as zf:
                zf.writestr("ppt/slides/slide1.xml", split_slide)
                zf.writestr("ppt/slides/_rels/slide1.xml.rels", abs_rels)
                zf.writestr("ppt/media/fig 1.png", b"\x89PNG\r\n\x1a\n")
            p_sp = subprocess.run([sys.executable, "-B", str(pptx_script), str(split_pptx)], capture_output=True, text=True)
            self.assertEqual(p_sp.returncode, 0, p_sp.stderr)
            r_sp = json.loads(p_sp.stdout)
            sp_errs = {e["code"] for e in r_sp["errors"]}
            self.assertIn("UNRESOLVED_PLACEHOLDER", sp_errs)
            self.assertNotIn("UNSAFE_REL_TARGET", sp_errs)
            self.assertNotIn("MISSING_MEDIA", sp_errs)

            aniso_tif = tdir / "aniso.tiff"
            self._write_minimal_tiff(aniso_tif, 1800, 1200, dpi_x=300, dpi_y=72)
            p_an = subprocess.run(
                [sys.executable, "-B", str(FIGURE_QA), "--figure", str(aniso_tif), "--no_require_sidecar"],
                capture_output=True,
                text=True,
            )
            r_an = json.loads(p_an.stdout)
            self.assertIn("LOW_DPI", {i["code"] for i in r_an["issues"]})

            bad_png = tdir / "bad_ihdr.png"
            bad_png.write_bytes(b"\x89PNG\r\n\x1a\n" + struct.pack(">I4s", 999999999, b"IHDR") + b"\x00" * 16)
            p_bp = subprocess.run(
                [sys.executable, "-B", str(FIGURE_QA), "--figure", str(bad_png), "--no_require_sidecar"],
                capture_output=True,
                text=True,
            )
            r_bp = json.loads(p_bp.stdout)
            self.assertIn("CORRUPT_PNG", {i["code"] for i in r_bp["issues"]})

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
