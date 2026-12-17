#!/usr/bin/env python3
"""Read-only OOXML (.docx) structural & integrity inspector (pure Python 3 stdlib).

Extracts headings, paragraph/word/table counts (CJK-aware), broken-reference or
placeholder markers (across body, headers, footers, footnotes, and endnotes),
Zotero/EndNote/Mendeley field codes, tracked changes, and OMML math blocks while
enforcing Zip Bomb and XXE guards. Never modifies the input file.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

MAX_ENTRIES = 2000
MAX_ENTRY_BYTES = 32 * 1024 * 1024
MAX_TOTAL_BYTES = 128 * 1024 * 1024
READ_CHUNK = 65536

NS = {
    "w": "http://schemas.openxmlformats.org/wordprocessingml/2006/main",
    "m": "http://schemas.openxmlformats.org/officeDocument/2006/math",
}

XXE_RE = re.compile(rb"<!\s*(?:DOCTYPE|ENTITY)\b", re.IGNORECASE)
WORD_TOKEN_RE = re.compile(r"[\u4e00-\u9fff]|[A-Za-z0-9]+(?:[-'][A-Za-z0-9]+)*")
EXTRA_PART_RE = re.compile(r"^word/(?:footnotes|endnotes|header\d+|footer\d+)\.xml$")
PLACEHOLDER_RE = re.compile(
    r"(?:\[(?:TBD|CITE|AUTHOR CHECK|INSERT FIGURE|LINE/PAGE TBD)[^\]]*\]|Error!\s*Reference source not found|\[\?\])",
    re.IGNORECASE,
)
CITATION_FIELD_RE = re.compile(
    r"\b(?:ADDIN\s+(?:ZOTERO|EN\.CITE|CSL_CITATION|Mendeley)|ZOTERO_ITEM|EN\.CITE|REF\s+_Ref)\b",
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


def inspect_docx(path: Path) -> dict:
    if not path.is_file():
        raise FileNotFoundError(f"File not found: {path}")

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
        if "word/document.xml" not in info_map:
            raise ValueError("Invalid .docx archive: missing word/document.xml")

        budget = [0]
        doc_bytes = _safe_read_zip_member(zf, info_map["word/document.xml"], budget)
        root = _safe_parse_xml(doc_bytes, "word/document.xml")

        # Scan headers, footers, footnotes, and endnotes under the same budget & XXE guard
        extra_roots: list[tuple[str, ET.Element]] = []
        for name in sorted(info_map):
            if EXTRA_PART_RE.match(name):
                raw = _safe_read_zip_member(zf, info_map[name], budget)
                extra_roots.append((name, _safe_parse_xml(raw, name)))

    headings: list[dict] = []
    placeholders: list[dict] = []
    paragraph_count = 0
    word_count = 0
    citation_field_codes = 0
    omml_equations = 0
    tracked_insertions = 0
    tracked_deletions = 0

    w_ns = f"{{{NS['w']}}}"
    m_ns = f"{{{NS['m']}}}"
    val_attr = f"{w_ns}val"

    for p_idx, p in enumerate(root.iter(f"{w_ns}p"), start=1):
        paragraph_count += 1
        texts = [t.text or "" for t in p.iter(f"{w_ns}t")]
        para_text = "".join(texts).strip()
        if para_text:
            word_count += _count_words(para_text)

        p_style = None
        ppr = p.find(f"{w_ns}pPr")
        if ppr is not None:
            style_el = ppr.find(f"{w_ns}pStyle")
            if style_el is not None:
                p_style = style_el.attrib.get(val_attr)
        if p_style and re.match(r"^(?:Heading|Title|Subtitle)\s*\d*$", p_style, re.IGNORECASE) and para_text:
            headings.append({"paragraph_index": p_idx, "style": p_style, "text": para_text[:200]})

        for match in PLACEHOLDER_RE.finditer(para_text):
            placeholders.append(
                {
                    "location": f"document:p{p_idx}",
                    "marker": match.group(0),
                    "context": para_text[:160],
                }
            )

    all_roots = [root, *(part_root for _, part_root in extra_roots)]
    for part_root in all_roots:
        for instr in part_root.iter(f"{w_ns}instrText"):
            if instr.text and CITATION_FIELD_RE.search(instr.text):
                citation_field_codes += 1
        for fld in part_root.iter(f"{w_ns}fldSimple"):
            instr_val = fld.attrib.get(f"{w_ns}instr", "")
            if CITATION_FIELD_RE.search(instr_val):
                citation_field_codes += 1

        for elem in part_root.iter():
            if elem.tag == f"{m_ns}oMath":
                omml_equations += 1
            elif elem.tag == f"{m_ns}oMathPara" and elem.find(f".//{m_ns}oMath") is None:
                omml_equations += 1
            elif elem.tag == f"{w_ns}ins":
                tracked_insertions += 1
            elif elem.tag == f"{w_ns}del":
                tracked_deletions += 1

    table_count = sum(1 for _ in root.iter(f"{w_ns}tbl"))

    for part_name, part_root in extra_roots:
        for p_idx, p in enumerate(part_root.iter(f"{w_ns}p"), start=1):
            para_text = "".join(t.text or "" for t in p.iter(f"{w_ns}t")).strip()
            for match in PLACEHOLDER_RE.finditer(para_text):
                placeholders.append(
                    {
                        "location": f"{part_name}:p{p_idx}",
                        "marker": match.group(0),
                        "context": para_text[:160],
                    }
                )

    warnings: list[str] = []
    if citation_field_codes > 0:
        warnings.append(
            f"Detected {citation_field_codes} Zotero/EndNote/Word citation field code(s); "
            "do NOT rewrite OOXML directly—use Markdown Redline or manual Word edits."
        )
    if omml_equations > 0:
        warnings.append(f"Detected {omml_equations} OMML math object(s); preserve via read-only workflow.")
    if placeholders:
        warnings.append(f"Detected {len(placeholders)} unresolved placeholder or broken-reference marker(s).")

    return {
        "ok": True,
        "file": str(path),
        "summary": {
            "paragraphs": paragraph_count,
            "words": word_count,
            "tables": table_count,
            "headings": len(headings),
            "citation_field_codes": citation_field_codes,
            "omml_equations": omml_equations,
            "tracked_insertions": tracked_insertions,
            "tracked_deletions": tracked_deletions,
            "unresolved_markers": len(placeholders),
            "extra_parts_scanned": len(extra_roots),
        },
        "headings": headings,
        "unresolved_markers": placeholders,
        "warnings": warnings,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Read-only .docx structural & integrity inspector")
    parser.add_argument("docx_path", help="Path to the .docx file to inspect")
    args = parser.parse_args(argv)
    try:
        result = inspect_docx(Path(args.docx_path))
    except (FileNotFoundError, zipfile.BadZipFile, UnsafeArchiveError, ValueError) as exc:
        print(json.dumps({"ok": False, "error": str(exc)}, ensure_ascii=False, indent=2))
        return 1
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
