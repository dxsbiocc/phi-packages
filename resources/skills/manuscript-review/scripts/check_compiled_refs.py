#!/usr/bin/env python3
"""Offline LaTeX/BibTeX compiled reference auditor (pure Python 3 stdlib).

Parses .tex (including BibLaTeX cite variants and recursive \\input/\\include),
.bib (stripping % comment lines), .aux, and .log files to detect undefined
citation keys, duplicate BibTeX keys, unused entries, and compiled LaTeX
reference warnings without touching PDFs.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
from pathlib import Path

COMMENT_RE = re.compile(r"(?<!\\)((?:\\\\)*)%.*$")
# Covers \cite, \citep, \citet, \citealp, \nocite, and BibLaTeX \textcite, \parencite, \autocite, \footcite, \supercite
CITE_CMD_RE = re.compile(r"\\(?:[a-zA-Z]*cite[a-zA-Z*]*|nocite)\s*(?:\[[^\]]*\]\s*)*\{([^}]+)\}")
INPUT_CMD_RE = re.compile(r"\\(?:input|include)\s*\{([^}]+)\}")
BIB_LINE_COMMENT_RE = re.compile(r"^\s*%.*$")
BIB_ENTRY_RE = re.compile(r"(?m)^\s*@([A-Za-z]+)\s*[{(]\s*([^,\s]+)\s*,")
AUX_CITE_RE = re.compile(r"\\(?:citation|abx@aux@cite)\{([^}]+)\}")
AUX_BIBCITE_RE = re.compile(r"\\bibcite\{([^}]+)\}")
LOG_UNDEF_CITE_RE = re.compile(r"Citation [`']([^'`]+)['`] on page \S+ undefined")
LOG_UNDEF_REF_RE = re.compile(r"Reference [`']([^'`]+)['`] on page \S+ undefined")
LOG_SUMMARY_UNDEF_RE = re.compile(r"There were undefined (?:references|citations)", re.IGNORECASE)
IGNORED_BIB_TYPES = {"comment", "preamble", "string"}
IGNORED_DIRS = {"backup", "backups", "archive", "archives", "build", "dist", "out", "__pycache__", "node_modules"}


def _read_text(path: Path) -> str:
    return path.read_text(encoding="utf-8", errors="replace")


def _strip_comments(text: str) -> str:
    return "\n".join(COMMENT_RE.sub(r"\1", line) for line in text.splitlines())


def _strip_bib_comments(text: str) -> str:
    return "\n".join(line for line in text.splitlines() if not BIB_LINE_COMMENT_RE.match(line))


def _is_ignored_path(path: Path, root: Path) -> bool:
    try:
        rel_parts = path.relative_to(root).parts[:-1]
    except ValueError:
        rel_parts = path.parts[:-1]
    for part in rel_parts:
        if part.startswith(".") or part.lower() in IGNORED_DIRS:
            return True
    return False


def _collect_included_tex(entry_tex: Path) -> list[Path]:
    found: list[Path] = []
    visited: set[Path] = set()
    queue = [entry_tex.resolve()]
    base_dir = entry_tex.resolve().parent

    while queue:
        cur = queue.pop(0)
        if cur in visited or not cur.is_file():
            continue
        visited.add(cur)
        found.append(cur)
        cleaned = _strip_comments(_read_text(cur))
        for m in INPUT_CMD_RE.finditer(cleaned):
            raw_ref = m.group(1).strip()
            if not raw_ref:
                continue
            cand = Path(raw_ref)
            if not cand.suffix:
                cand = cand.with_suffix(".tex")
            for anchor in (cur.parent, base_dir):
                resolved = (anchor / cand).resolve()
                if resolved.is_file() and resolved not in visited:
                    queue.append(resolved)
                    break
    return found


def audit_latex_project(target: Path) -> dict:
    if not target.exists():
        raise FileNotFoundError(f"Path not found: {target}")

    if target.is_file():
        root_dir = target.parent
        tex_files = _collect_included_tex(target) if target.suffix == ".tex" else sorted(
            p for p in root_dir.rglob("*.tex") if not _is_ignored_path(p, root_dir)
        )
        bib_files = [target] if target.suffix == ".bib" else sorted(
            p for p in root_dir.rglob("*.bib") if not _is_ignored_path(p, root_dir)
        )
        aux_files = [target] if target.suffix == ".aux" else sorted(
            p for p in root_dir.rglob("*.aux") if not _is_ignored_path(p, root_dir)
        )
        log_files = [target] if target.suffix == ".log" else sorted(
            p for p in root_dir.rglob("*.log") if not _is_ignored_path(p, root_dir)
        )
    else:
        root_dir = target
        tex_files = sorted(p for p in target.rglob("*.tex") if not _is_ignored_path(p, root_dir))
        bib_files = sorted(p for p in target.rglob("*.bib") if not _is_ignored_path(p, root_dir))
        aux_files = sorted(p for p in target.rglob("*.aux") if not _is_ignored_path(p, root_dir))
        log_files = sorted(p for p in target.rglob("*.log") if not _is_ignored_path(p, root_dir))

    cited_keys: set[str] = set()
    nocite_all = False
    tex_question_markers: list[str] = []
    for tf in tex_files:
        cleaned = _strip_comments(_read_text(tf))
        for m in CITE_CMD_RE.finditer(cleaned):
            for key in m.group(1).split(","):
                k = key.strip()
                if k == "*":
                    nocite_all = True
                elif k:
                    cited_keys.add(k)
        if "[?]" in cleaned:
            tex_question_markers.append(str(tf))

    bib_counts: dict[str, int] = {}
    for bf in bib_files:
        text = _strip_bib_comments(_read_text(bf))
        for m in BIB_ENTRY_RE.finditer(text):
            entry_type = m.group(1).lower()
            if entry_type in IGNORED_BIB_TYPES:
                continue
            key = m.group(2).strip()
            if key:
                bib_counts[key] = bib_counts.get(key, 0) + 1

    aux_citations: set[str] = set()
    aux_bibcites: set[str] = set()
    for af in aux_files:
        text = _read_text(af)
        for m in AUX_CITE_RE.finditer(text):
            for key in m.group(1).split(","):
                k = key.strip()
                if k == "*":
                    nocite_all = True
                elif k:
                    aux_citations.add(k)
        for m in AUX_BIBCITE_RE.finditer(text):
            k = m.group(1).strip()
            if k:
                aux_bibcites.add(k)

    log_undefined_citations: set[str] = set()
    log_undefined_references: set[str] = set()
    log_has_summary_warning = False
    for lf in log_files:
        text = _read_text(lf)
        for m in LOG_UNDEF_CITE_RE.finditer(text):
            log_undefined_citations.add(m.group(1).strip())
        for m in LOG_UNDEF_REF_RE.finditer(text):
            log_undefined_references.add(m.group(1).strip())
        if LOG_SUMMARY_UNDEF_RE.search(text):
            log_has_summary_warning = True

    bib_keys = set(bib_counts.keys())
    all_cited = cited_keys | aux_citations
    undefined_in_bib = sorted(all_cited - bib_keys) if bib_files else []
    unused_in_bib = [] if nocite_all else (sorted(bib_keys - all_cited) if (bib_files and (tex_files or aux_files)) else [])
    duplicate_bib_keys = sorted(k for k, cnt in bib_counts.items() if cnt > 1)
    aux_unresolved = sorted(aux_citations - aux_bibcites) if (aux_citations and aux_bibcites) else []

    has_errors = bool(
        undefined_in_bib
        or duplicate_bib_keys
        or log_undefined_citations
        or log_undefined_references
        or log_has_summary_warning
        or aux_unresolved
        or tex_question_markers
    )

    return {
        "ok": True,
        "status": "FAIL" if has_errors else "PASS",
        "target": str(target),
        "files_scanned": {
            "tex": len(tex_files),
            "bib": len(bib_files),
            "aux": len(aux_files),
            "log": len(log_files),
        },
        "summary": {
            "cited_keys_count": len(all_cited),
            "bib_entries_count": len(bib_keys),
            "undefined_in_bib_count": len(undefined_in_bib),
            "duplicate_bib_keys_count": len(duplicate_bib_keys),
            "unused_in_bib_count": len(unused_in_bib),
            "log_undefined_citations_count": len(log_undefined_citations),
            "log_undefined_references_count": len(log_undefined_references),
            "aux_unresolved_count": len(aux_unresolved),
        },
        "undefined_in_bib": undefined_in_bib,
        "duplicate_bib_keys": duplicate_bib_keys,
        "unused_in_bib": unused_in_bib,
        "log_undefined_citations": sorted(log_undefined_citations),
        "log_undefined_references": sorted(log_undefined_references),
        "log_has_summary_warning": log_has_summary_warning,
        "aux_unresolved": aux_unresolved,
        "tex_question_markers": tex_question_markers,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Offline LaTeX/BibTeX reference auditor")
    parser.add_argument("target", help="LaTeX project directory or .tex/.bib/.aux/.log file")
    args = parser.parse_args(argv)
    try:
        result = audit_latex_project(Path(args.target))
    except FileNotFoundError as exc:
        print(json.dumps({"ok": False, "error": str(exc)}, ensure_ascii=False, indent=2))
        return 1
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
