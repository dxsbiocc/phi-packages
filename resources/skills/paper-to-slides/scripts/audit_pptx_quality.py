#!/usr/bin/env python3
"""Read-only OOXML (.pptx) quality & budget linter (pure Python 3 stdlib).

Hard blockers (errors):
  - Missing media files referenced by slide relationships or unsafe rel targets
  - Unresolved placeholders ([TBD], [INSERT FIGURE], [CITE], Lorem ipsum)
  - Visible non-script font size below minimum legible floor (default 12 pt;
    skips whitespace-only runs and superscript/subscript runs with baseline != 0)

Soft advisories (warnings):
  - Per-slide CJK-aware word count above recommended budget (default 90 words)

Enforces Zip Bomb and XXE guards; never modifies the input deck.
"""

from __future__ import annotations

import argparse
import json
import posixpath
import re
import sys
import urllib.parse
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

MAX_ENTRIES = 2000
MAX_ENTRY_BYTES = 32 * 1024 * 1024
MAX_TOTAL_BYTES = 128 * 1024 * 1024
READ_CHUNK = 65536

NS = {
    "a": "http://schemas.openxmlformats.org/drawingml/2006/main",
    "r": "http://schemas.openxmlformats.org/officeDocument/2006/relationships",
    "rel": "http://schemas.openxmlformats.org/package/2006/relationships",
}

XXE_RE = re.compile(rb"<!\s*(?:DOCTYPE|ENTITY)\b", re.IGNORECASE)
WORD_TOKEN_RE = re.compile(r"[\u4e00-\u9fff]|[A-Za-z0-9]+(?:[-'][A-Za-z0-9]+)*")
SLIDE_RE = re.compile(r"^ppt/slides/slide(\d+)\.xml$")
PLACEHOLDER_RE = re.compile(
    r"(?:\[(?:TBD|INSERT FIGURE|CITE|AUTHOR CHECK)[^\]]*\]|\bLorem ipsum\b)",
    re.IGNORECASE,
)


class UnsafeArchiveError(ValueError):
    """Raised when an archive violates Zip Bomb or XXE safety limits."""


def _count_words(text: str) -> int:
    return len(WORD_TOKEN_RE.findall(text))


def _safe_read_zip_member(zf: zipfile.ZipFile, info: zipfile.ZipInfo, budget: list[int]) -> bytes:
    if info.file_size > MAX_ENTRY_BYTES:
        raise UnsafeArchiveError(
            f"Entry '{info.filename}' exceeds max uncompressed size ({info.file_size} > {MAX_ENTRY_BYTES} bytes)"
        )
    chunks: list[bytes] = []
    entry_read = 0
    with zf.open(info, "r") as stream:
        while True:
            chunk = stream.read(READ_CHUNK)
            if not chunk:
                break
            entry_read += len(chunk)
            budget[0] += len(chunk)
            if entry_read > MAX_ENTRY_BYTES:
                raise UnsafeArchiveError(f"Entry '{info.filename}' exceeded streaming size cap ({MAX_ENTRY_BYTES} bytes)")
            if budget[0] > MAX_TOTAL_BYTES:
                raise UnsafeArchiveError(f"Archive exceeded total uncompressed budget ({MAX_TOTAL_BYTES} bytes)")
            chunks.append(chunk)
    return b"".join(chunks)


def _safe_parse_xml(raw: bytes, label: str) -> ET.Element:
    if XXE_RE.search(raw):
        raise UnsafeArchiveError(f"Rejected XML '{label}': forbidden <!DOCTYPE or <!ENTITY declaration")
    try:
        return ET.fromstring(raw)
    except ET.ParseError as exc:
        raise ValueError(f"Malformed XML in '{label}': {exc}") from exc


def audit_pptx(path: Path, min_font_pt: float = 12.0, max_words_per_slide: int = 90) -> dict:
    if not path.is_file():
        raise FileNotFoundError(f"File not found: {path}")

    min_sz_hundredths = int(round(min_font_pt * 100))

    with zipfile.ZipFile(path, "r") as zf:
        infos = zf.infolist()
        if len(infos) > MAX_ENTRIES:
            raise UnsafeArchiveError(f"Archive entry count {len(infos)} exceeds limit {MAX_ENTRIES}")
        total_declared = sum(i.file_size for i in infos)
        if total_declared > MAX_TOTAL_BYTES:
            raise UnsafeArchiveError(
                f"Archive declared uncompressed size {total_declared} exceeds limit {MAX_TOTAL_BYTES}"
            )
        info_map = {i.filename: i for i in infos}
        slide_entries = sorted(
            ((int(m.group(1)), name) for name in info_map if (m := SLIDE_RE.match(name))),
            key=lambda x: x[0],
        )
        if not slide_entries:
            raise ValueError("Invalid .pptx archive: no ppt/slides/slide*.xml entries found")

        budget = [0]
        a_ns = f"{{{NS['a']}}}"
        rel_ns = f"{{{NS['rel']}}}"

        errors: list[dict] = []
        warnings: list[dict] = []
        slide_reports: list[dict] = []

        for slide_num, slide_name in slide_entries:
            raw_slide = _safe_read_zip_member(zf, info_map[slide_name], budget)
            slide_root = _safe_parse_xml(raw_slide, slide_name)

            para_texts = [
                "".join(t.text or "" for t in p.iter(f"{a_ns}t")).strip()
                for p in slide_root.iter(f"{a_ns}p")
            ]
            full_text = "\n".join(pt for pt in para_texts if pt)
            word_count = _count_words(full_text) if full_text else 0

            for match in PLACEHOLDER_RE.finditer(full_text):
                errors.append(
                    {
                        "slide": slide_num,
                        "code": "UNRESOLVED_PLACEHOLDER",
                        "detail": match.group(0),
                    }
                )

            min_seen_pt: float | None = None
            for run in slide_root.iter(f"{a_ns}r"):
                t_el = run.find(f"{a_ns}t")
                run_text = (t_el.text or "").strip() if t_el is not None else ""
                if not run_text:
                    continue
                rpr = run.find(f"{a_ns}rPr")
                if rpr is None:
                    continue
                # Skip superscript/subscript runs (e.g., 10^-4 or footnote callouts)
                baseline = rpr.attrib.get("baseline", "").strip()
                if baseline and baseline != "0":
                    continue
                sz_raw = rpr.attrib.get("sz")
                if sz_raw and sz_raw.isdigit():
                    sz_val = int(sz_raw)
                    pt_val = sz_val / 100.0
                    if min_seen_pt is None or pt_val < min_seen_pt:
                        min_seen_pt = pt_val
                    if sz_val < min_sz_hundredths:
                        errors.append(
                            {
                                "slide": slide_num,
                                "code": "FONT_TOO_SMALL",
                                "detail": f"{pt_val:.1f}pt < {min_font_pt:.1f}pt floor",
                            }
                        )

            if word_count > max_words_per_slide:
                warnings.append(
                    {
                        "slide": slide_num,
                        "code": "WORD_BUDGET_EXCEEDED",
                        "detail": f"{word_count} words > {max_words_per_slide} recommended budget",
                    }
                )

            rels_name = f"ppt/slides/_rels/slide{slide_num}.xml.rels"
            if rels_name in info_map:
                raw_rels = _safe_read_zip_member(zf, info_map[rels_name], budget)
                rels_root = _safe_parse_xml(raw_rels, rels_name)
                for rel in rels_root.iter(f"{rel_ns}Relationship"):
                    rel_type = rel.attrib.get("Type", "")
                    target = rel.attrib.get("Target", "")
                    target_mode = rel.attrib.get("TargetMode", "")
                    if target_mode.lower() == "external" or not target:
                        continue
                    if target.startswith("/"):
                        resolved = posixpath.normpath(target.lstrip("/"))
                    else:
                        resolved = posixpath.normpath(posixpath.join("ppt/slides", target))
                    if not resolved.startswith("ppt/") or resolved.startswith(".."):
                        errors.append(
                            {
                                "slide": slide_num,
                                "code": "UNSAFE_REL_TARGET",
                                "detail": f"Relationship target '{target}' escapes ppt/ archive root",
                            }
                        )
                        continue
                    if rel_type.endswith("/image") or "/media/" in target:
                        decoded = urllib.parse.unquote(resolved)
                        if resolved not in info_map and decoded not in info_map:
                            errors.append(
                                {
                                    "slide": slide_num,
                                    "code": "MISSING_MEDIA",
                                    "detail": f"Referenced image '{resolved}' is absent from archive",
                                }
                            )

            slide_reports.append(
                {
                    "slide": slide_num,
                    "words": word_count,
                    "min_font_pt": min_seen_pt,
                }
            )

    return {
        "ok": True,
        "status": "FAIL" if errors else ("WARN" if warnings else "PASS"),
        "file": str(path),
        "thresholds": {
            "min_font_pt": min_font_pt,
            "max_words_per_slide": max_words_per_slide,
        },
        "summary": {
            "slides": len(slide_reports),
            "errors": len(errors),
            "warnings": len(warnings),
        },
        "errors": errors,
        "warnings": warnings,
        "slides": slide_reports,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Read-only .pptx quality & budget linter")
    parser.add_argument("pptx_path", help="Path to the .pptx file to audit")
    parser.add_argument("--min-font-pt", type=float, default=12.0, help="Minimum legible font size in pt (default: 12)")
    parser.add_argument(
        "--max-words-per-slide",
        type=int,
        default=90,
        help="Soft warning word budget per slide (default: 90)",
    )
    args = parser.parse_args(argv)
    try:
        result = audit_pptx(Path(args.pptx_path), args.min_font_pt, args.max_words_per_slide)
    except (FileNotFoundError, zipfile.BadZipFile, UnsafeArchiveError, ValueError) as exc:
        print(json.dumps({"ok": False, "error": str(exc)}, ensure_ascii=False, indent=2))
        return 1
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
