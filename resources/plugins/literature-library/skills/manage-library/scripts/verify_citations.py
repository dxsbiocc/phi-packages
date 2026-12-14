#!/usr/bin/env python3
"""Deterministic four-source citation verifier with local SQLite cache (lit_verify_citations).

Pure Python 3 standard library. Verifies references from .bib, Markdown, or plain text
against local cache / library.sqlite and PubMed, Crossref, OpenAlex, and arXiv.
Never mutates input files; optionally writes a read-only citation_audit.json report.
"""
from __future__ import annotations

import argparse
import difflib
import json
import os
import re
import sqlite3
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any, Callable

LIB_DIR = Path(__file__).resolve().parents[3] / "lib"
if str(LIB_DIR) not in sys.path:
    sys.path.insert(0, str(LIB_DIR))

from common import emit, fail  # noqa: E402
from formats import latex_to_unicode, parse_authors  # noqa: E402

VALID_SOURCES = ("pubmed", "crossref", "openalex", "arxiv")
PREPRINT_PREFIXES = ("10.1101/", "10.21203/", "10.20944/", "10.31219/", "10.48550/")

DOI_RE = re.compile(r"\b(10\.\d{4,9}/[^\s,;}\])\"']+)", re.IGNORECASE)
PMID_RE = re.compile(r"\bPMID\s*[:#]?\s*(\d{5,9})\b", re.IGNORECASE)
ARXIV_RE = re.compile(r"\barXiv\s*[:#]?\s*(\d{4}\.\d{4,5}(?:v\d+)?)\b", re.IGNORECASE)
ANCHOR_RE = re.compile(
    r"<!--\s*ref:(?P<slug>[A-Za-z0-9_.:-]+)\s*-->\s*(?:<!--\s*anchor:(?P<kind>quote|page|section|paragraph|none):(?P<val>.*?)\s*-->)?",
    re.IGNORECASE,
)


def normalize_text(text: str) -> str:
    plain = latex_to_unicode(text or "").lower()
    return re.sub(r"\s+", " ", re.sub(r"[^a-z0-9\s]", " ", plain)).strip()


def title_similarity(a: str, b: str) -> float:
    na, nb = normalize_text(a), normalize_text(b)
    if not na or not nb:
        return 0.0
    if na == nb:
        return 1.0
    return difflib.SequenceMatcher(None, na, nb).ratio()


def first_author_family(authors_raw: Any) -> str:
    parsed = parse_authors(authors_raw)
    if not parsed:
        return ""
    return normalize_text(parsed[0].get("family", ""))


def parse_bibtex_entries(text: str) -> list[dict[str, Any]]:
    entries: list[dict[str, Any]] = []
    # Split on @type{key,
    pattern = re.compile(r"@([A-Za-z]+)\s*\{\s*([^,\s]+)\s*,", re.MULTILINE)
    matches = list(pattern.finditer(text))
    for idx, m in enumerate(matches):
        start = m.end()
        end = matches[idx + 1].start() if idx + 1 < len(matches) else len(text)
        body = text[start:end]
        cite_key = m.group(2).strip()
        fields: dict[str, str] = {}
        # Parse key = {value} or key = "value" or key = 2024
        for fm in re.finditer(
            r"([A-Za-z][A-Za-z0-9_-]*)\s*=\s*(?:\{((?:[^{}]|\{[^{}]*\})*)\}|\"([^\"]*)\"|(\d+))",
            body,
            re.DOTALL,
        ):
            k = fm.group(1).strip().lower()
            v = fm.group(2) if fm.group(2) is not None else (fm.group(3) if fm.group(3) is not None else fm.group(4))
            fields[k] = re.sub(r"\s+", " ", (v or "").strip())
        doi = fields.get("doi", "").strip()
        doi = re.sub(r"^https?://(?:dx\.)?doi\.org/", "", doi, flags=re.IGNORECASE).rstrip(".")
        entries.append(
            {
                "cite_key": cite_key,
                "title": latex_to_unicode(fields.get("title", "")),
                "first_author": first_author_family(fields.get("author", "")),
                "year": fields.get("year", ""),
                "doi": doi,
                "pmid": re.sub(r"\D", "", fields.get("pmid", "")),
                "arxiv_id": fields.get("eprint", "").strip() if "arxiv" in body.lower() or re.match(r"^\d{4}\.\d{4,5}", fields.get("eprint", "")) else "",
                "anchor": None,
            }
        )
    return entries


def parse_text_or_markdown(text: str) -> list[dict[str, Any]]:
    entries: list[dict[str, Any]] = []
    anchors_by_slug: dict[str, dict[str, str]] = {}
    for am in ANCHOR_RE.finditer(text):
        slug = am.group("slug")
        kind = (am.group("kind") or "none").lower()
        val = (am.group("val") or "").strip()
        anchors_by_slug[slug] = {"kind": kind, "value": val}

    seen_ids: set[str] = set()
    for line_no, line in enumerate(text.splitlines(), start=1):
        doi_m = DOI_RE.search(line)
        pmid_m = PMID_RE.search(line)
        arxiv_m = ARXIV_RE.search(line)
        if not (doi_m or pmid_m or arxiv_m):
            continue
        doi = doi_m.group(1).rstrip(".,;)") if doi_m else ""
        pmid = pmid_m.group(1) if pmid_m else ""
        arxiv_id = arxiv_m.group(1) if arxiv_m else ""
        ident = doi or pmid or arxiv_id
        if ident in seen_ids:
            continue
        seen_ids.add(ident)
        slug_match = ANCHOR_RE.search(line)
        slug = slug_match.group("slug") if slug_match else f"line_{line_no}"
        entries.append(
            {
                "cite_key": slug,
                "title": "",
                "first_author": "",
                "year": "",
                "doi": doi,
                "pmid": pmid,
                "arxiv_id": arxiv_id,
                "anchor": anchors_by_slug.get(slug),
            }
        )
    return entries


def parse_input_references(path: Path) -> list[dict[str, Any]]:
    text = path.read_text(encoding="utf-8", errors="replace")
    if path.suffix.lower() == ".bib" or re.search(r"^\s*@[A-Za-z]+\s*\{", text, re.MULTILINE):
        entries = parse_bibtex_entries(text)
        if entries:
            return entries
    return parse_text_or_markdown(text)


# -----------------------------
# SQLite cache
# -----------------------------


def open_cache(cache_path: Path) -> sqlite3.Connection:
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    conn = sqlite3.connect(str(cache_path))
    conn.execute(
        """
        CREATE TABLE IF NOT EXISTS citation_cache (
            cache_key TEXT PRIMARY KEY,
            fetched_at REAL NOT NULL,
            payload_json TEXT NOT NULL
        )
        """
    )
    conn.commit()
    return conn


def cache_get(conn: sqlite3.Connection, key: str, ttl_seconds: float) -> dict[str, Any] | None:
    row = conn.execute(
        "SELECT fetched_at, payload_json FROM citation_cache WHERE cache_key = ?", (key,)
    ).fetchone()
    if not row:
        return None
    if time.time() - float(row[0]) > ttl_seconds:
        return None
    try:
        return json.loads(row[1])
    except json.JSONDecodeError:
        return None


def cache_put(conn: sqlite3.Connection, key: str, payload: dict[str, Any]) -> None:
    conn.execute(
        "INSERT OR REPLACE INTO citation_cache (cache_key, fetched_at, payload_json) VALUES (?, ?, ?)",
        (key, time.time(), json.dumps(payload, ensure_ascii=False)),
    )
    conn.commit()


# -----------------------------
# Four-source HTTP fetchers (pure stdlib, injectable for offline tests)
# -----------------------------

Fetcher = Callable[[str, dict[str, Any]], dict[str, Any]]


def _http_get(url: str, timeout: float = 12.0) -> tuple[int, str]:
    mailto = os.environ.get("CROSSREF_MAILTO") or os.environ.get("OPENALEX_MAILTO") or os.environ.get("CONTACT_EMAIL") or ""
    ua = f"phi-literature-library/0.8 (mailto:{mailto})" if mailto else "phi-literature-library/0.8"
    req = urllib.request.Request(url, headers={"User-Agent": ua})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return resp.status, resp.read().decode("utf-8", errors="replace")
    except urllib.error.HTTPError as exc:
        return exc.code, ""
    except Exception:
        return 0, ""


def default_fetcher(source: str, ref: dict[str, Any]) -> dict[str, Any]:
    """Query a single authoritative source. Returns normalized record dict:
    {'ok': bool, 'found': bool, 'not_found': bool, 'title': str, 'first_author': str,
     'doi': str, 'venue': str, 'is_preprint': bool, 'published_doi': str, 'published_venue': str}
    """
    doi = ref.get("doi") or ""
    pmid = ref.get("pmid") or ""
    arxiv_id = ref.get("arxiv_id") or ""
    title = ref.get("title") or ""

    if source == "crossref":
        if doi:
            status, body = _http_get(f"https://api.crossref.org/works/{urllib.parse.quote(doi, safe='')}")
            if status == 404:
                return {"ok": True, "found": False, "not_found": True}
            if status != 200:
                return {"ok": False, "found": False, "not_found": False}
            msg = json.loads(body).get("message", {})
            t_list = msg.get("title") or []
            authors = msg.get("author") or []
            fa = normalize_text(authors[0].get("family", "")) if authors else ""
            rel = msg.get("relation", {}) or {}
            pub_doi = ""
            if isinstance(rel.get("is-preprint-of"), list) and rel["is-preprint-of"]:
                pub_doi = rel["is-preprint-of"][0].get("id", "")
            container = (msg.get("container-title") or [""])[0]
            return {
                "ok": True,
                "found": True,
                "not_found": False,
                "title": t_list[0] if t_list else "",
                "first_author": fa,
                "doi": msg.get("DOI", doi),
                "venue": container,
                "is_preprint": msg.get("type") == "posted-content" or doi.lower().startswith(PREPRINT_PREFIXES),
                "published_doi": pub_doi,
                "published_venue": "",
            }
        if title:
            q = urllib.parse.quote(title)
            status, body = _http_get(f"https://api.crossref.org/works?query.bibliographic={q}&rows=1")
            if status != 200:
                return {"ok": False, "found": False, "not_found": False}
            items = json.loads(body).get("message", {}).get("items", [])
            if not items:
                return {"ok": True, "found": False, "not_found": True}
            msg = items[0]
            t_list = msg.get("title") or []
            authors = msg.get("author") or []
            fa = normalize_text(authors[0].get("family", "")) if authors else ""
            return {
                "ok": True,
                "found": True,
                "not_found": False,
                "title": t_list[0] if t_list else "",
                "first_author": fa,
                "doi": msg.get("DOI", ""),
                "venue": (msg.get("container-title") or [""])[0],
                "is_preprint": msg.get("type") == "posted-content",
                "published_doi": "",
                "published_venue": "",
            }
        return {"ok": True, "found": False, "not_found": False}

    if source == "openalex":
        if doi:
            url = f"https://api.openalex.org/works/https://doi.org/{urllib.parse.quote(doi, safe='')}"
        elif title:
            url = f"https://api.openalex.org/works?search={urllib.parse.quote(title)}&per-page=1"
        else:
            return {"ok": True, "found": False, "not_found": False}
        status, body = _http_get(url)
        if status == 404:
            return {"ok": True, "found": False, "not_found": True}
        if status != 200:
            return {"ok": False, "found": False, "not_found": False}
        data = json.loads(body)
        work = data if "id" in data and "results" not in data else (data.get("results") or [None])[0]
        if not work:
            return {"ok": True, "found": False, "not_found": True}
        authorships = work.get("authorships") or []
        fa_name = (authorships[0].get("author") or {}).get("display_name", "") if authorships else ""
        fa = first_author_family([fa_name]) if fa_name else ""
        loc = (work.get("primary_location") or {}).get("source") or {}
        w_doi = re.sub(r"^https?://doi\.org/", "", work.get("doi") or "", flags=re.IGNORECASE)
        return {
            "ok": True,
            "found": True,
            "not_found": False,
            "title": work.get("title") or "",
            "first_author": fa,
            "doi": w_doi,
            "venue": loc.get("display_name") or "",
            "is_preprint": (work.get("type") == "preprint") or w_doi.lower().startswith(PREPRINT_PREFIXES),
            "published_doi": "",
            "published_venue": "",
        }

    if source == "pubmed":
        if pmid:
            url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&id={urllib.parse.quote(pmid)}&retmode=json"
            status, body = _http_get(url)
            if status != 200:
                return {"ok": False, "found": False, "not_found": False}
            res = json.loads(body).get("result", {})
            rec = res.get(pmid)
            if not rec or "error" in rec:
                return {"ok": True, "found": False, "not_found": True}
            authors = rec.get("authors") or []
            fa = first_author_family([authors[0].get("name", "")]) if authors else ""
            return {
                "ok": True,
                "found": True,
                "not_found": False,
                "title": rec.get("title") or "",
                "first_author": fa,
                "doi": "",
                "venue": rec.get("fulljournalname") or rec.get("source") or "",
                "is_preprint": False,
                "published_doi": "",
                "published_venue": "",
            }
        return {"ok": True, "found": False, "not_found": False}

    if source == "arxiv":
        if not arxiv_id:
            return {"ok": True, "found": False, "not_found": False}
        url = f"https://export.arxiv.org/api/query?id_list={urllib.parse.quote(arxiv_id)}"
        status, body = _http_get(url)
        if status != 200:
            return {"ok": False, "found": False, "not_found": False}
        try:
            root = ET.fromstring(body)
        except ET.ParseError:
            return {"ok": False, "found": False, "not_found": False}
        ns = {"atom": "http://www.w3.org/2005/Atom", "arxiv": "http://arxiv.org/schemas/atom"}
        entry = root.find("atom:entry", ns)
        if entry is None or entry.find("atom:title", ns) is None:
            return {"ok": True, "found": False, "not_found": True}
        t_el = entry.find("atom:title", ns)
        a_el = entry.find("atom:author/atom:name", ns)
        doi_el = entry.find("arxiv:doi", ns)
        j_el = entry.find("arxiv:journal_ref", ns)
        return {
            "ok": True,
            "found": True,
            "not_found": False,
            "title": (t_el.text or "").strip() if t_el is not None else "",
            "first_author": first_author_family([a_el.text]) if a_el is not None and a_el.text else "",
            "doi": (doi_el.text or "").strip() if doi_el is not None else "",
            "venue": (j_el.text or "").strip() if j_el is not None else "arXiv",
            "is_preprint": True,
            "published_doi": (doi_el.text or "").strip() if doi_el is not None else "",
            "published_venue": (j_el.text or "").strip() if j_el is not None else "",
        }

    return {"ok": False, "found": False, "not_found": False}


def verify_single_reference(
    ref: dict[str, Any],
    sources: list[str],
    cache_conn: sqlite3.Connection,
    ttl_seconds: float,
    offline: bool,
    fetcher: Fetcher = default_fetcher,
    local_library_hits: dict[str, dict[str, Any]] | None = None,
) -> dict[str, Any]:
    cache_key = json.dumps(
        {
            "doi": (ref.get("doi") or "").lower(),
            "pmid": ref.get("pmid") or "",
            "arxiv_id": (ref.get("arxiv_id") or "").lower(),
            "title": normalize_text(ref.get("title") or ""),
            "sources": sorted(sources),
        },
        sort_keys=True,
    )

    anchor = ref.get("anchor")
    anchor_status = (
        "ANCHORED"
        if isinstance(anchor, dict) and anchor.get("kind") in {"quote", "page", "section", "paragraph"} and anchor.get("value")
        else "NO_LOCATOR"
    )

    cached = cache_get(cache_conn, cache_key, ttl_seconds)
    if cached is not None:
        return {**cached, "cite_key": ref["cite_key"], "cache_hit": True, "anchor_status": anchor_status}

    # Check local project library.sqlite hits if available
    if local_library_hits:
        for key in (
            (ref.get("doi") or "").lower(),
            ref.get("pmid") or "",
            (ref.get("arxiv_id") or "").lower(),
        ):
            if key and key in local_library_hits:
                rec = local_library_hits[key]
                sim = title_similarity(ref.get("title") or "", rec.get("title") or "") if ref.get("title") else 1.0
                status = "VERIFIED" if sim >= 0.70 else "DOI_MISMATCH"
                res = {
                    "cite_key": ref["cite_key"],
                    "status": status,
                    "title_similarity": round(sim, 4),
                    "matched_sources": ["local_library"],
                    "published_doi": None,
                    "published_venue": None,
                    "cache_hit": True,
                    "anchor_status": anchor_status,
                }
                return res

    if offline:
        return {
            "cite_key": ref["cite_key"],
            "status": "UNVERIFIED",
            "title_similarity": 0.0,
            "matched_sources": [],
            "published_doi": None,
            "published_venue": None,
            "cache_hit": False,
            "anchor_status": anchor_status,
            "reason": "offline_cache_miss",
        }

    source_results: dict[str, dict[str, Any]] = {}
    any_ok = False
    found_records: list[tuple[str, dict[str, Any]]] = []
    explicit_not_found = 0

    for src in sources:
        res = fetcher(src, ref)
        source_results[src] = res
        if res.get("ok"):
            any_ok = True
        if res.get("found"):
            found_records.append((src, res))
        elif res.get("not_found"):
            explicit_not_found += 1

    if not found_records:
        if any_ok and explicit_not_found > 0:
            verdict = "FABRICATED"
        else:
            verdict = "UNVERIFIED"
        payload = {
            "status": verdict,
            "title_similarity": 0.0,
            "matched_sources": [],
            "published_doi": None,
            "published_venue": None,
        }
        if any_ok:
            cache_put(cache_conn, cache_key, payload)
        return {**payload, "cite_key": ref["cite_key"], "cache_hit": False, "anchor_status": anchor_status}

    # Evaluate title similarity & preprint upgrade across matched sources
    declared_title = ref.get("title") or ""
    declared_fa = ref.get("first_author") or ""
    is_declared_preprint = bool(ref.get("arxiv_id")) or (ref.get("doi") or "").lower().startswith(PREPRINT_PREFIXES)

    best_sim = 0.0
    author_ok = True
    published_doi = None
    published_venue = None
    matched_sources = [s for s, _ in found_records]

    for _, rec in found_records:
        if declared_title and rec.get("title"):
            sim = title_similarity(declared_title, rec["title"])
            if sim > best_sim:
                best_sim = sim
        elif not declared_title:
            best_sim = 1.0

        if declared_fa and rec.get("first_author"):
            if declared_fa != rec["first_author"]:
                author_ok = False

        if rec.get("published_doi"):
            published_doi = rec["published_doi"]
            published_venue = rec.get("published_venue") or rec.get("venue") or None
        elif is_declared_preprint and not rec.get("is_preprint") and rec.get("doi") and rec["doi"].lower() != (ref.get("doi") or "").lower():
            published_doi = rec["doi"]
            published_venue = rec.get("venue") or None

    if declared_title and best_sim < 0.70:
        verdict = "DOI_MISMATCH"
    elif is_declared_preprint and published_doi:
        verdict = "PREPRINT_UPGRADED"
    elif not author_ok and best_sim < 0.85:
        verdict = "DOI_MISMATCH"
    else:
        verdict = "VERIFIED"

    payload = {
        "status": verdict,
        "title_similarity": round(best_sim, 4),
        "matched_sources": matched_sources,
        "published_doi": published_doi,
        "published_venue": published_venue,
    }
    cache_put(cache_conn, cache_key, payload)
    return {**payload, "cite_key": ref["cite_key"], "cache_hit": False, "anchor_status": anchor_status}


def load_local_library_index(project_root: Path) -> dict[str, dict[str, Any]]:
    lib_db = project_root / "library.sqlite"
    if not lib_db.is_file():
        return {}
    index: dict[str, dict[str, Any]] = {}
    try:
        conn = sqlite3.connect(f"file:{lib_db}?mode=ro", uri=True)
        conn.row_factory = sqlite3.Row
        rows = conn.execute("SELECT title, doi, pmid, arxiv FROM publications").fetchall()
        for r in rows:
            rec = {"title": r["title"] or ""}
            if r["doi"]:
                index[str(r["doi"]).lower()] = rec
            if r["pmid"]:
                index[str(r["pmid"])] = rec
            if r["arxiv"]:
                index[str(r["arxiv"]).lower()] = rec
        conn.close()
    except sqlite3.Error:
        return {}
    return index


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Cross-verify citations against PubMed, Crossref, OpenAlex, and arXiv with local SQLite caching."
    )
    parser.add_argument("--project_root", required=True, help="Project root directory for cache and library lookup.")
    parser.add_argument("--input_path", required=True, help="Path to .bib, Markdown manuscript, or reference text file.")
    parser.add_argument("--audit_output", help="Optional path to write read-only citation_audit.json.")
    parser.add_argument(
        "--sources",
        default="pubmed,crossref,openalex,arxiv",
        help="Comma-separated verification sources (pubmed,crossref,openalex,arxiv).",
    )
    parser.add_argument("--offline", action="store_true", help="Only query local cache and library.sqlite; zero HTTP calls.")
    parser.add_argument("--cache_ttl_days", type=int, default=30, help="SQLite verification cache TTL in days (default 30).")
    return parser


def run_verification(
    project_root: Path,
    input_path: Path,
    sources: list[str],
    offline: bool = False,
    cache_ttl_days: int = 30,
    audit_output: Path | None = None,
    fetcher: Fetcher = default_fetcher,
) -> dict[str, Any]:
    refs = parse_input_references(input_path)
    cache_path = project_root / ".phi" / "citation_verify_cache.sqlite"
    cache_conn = open_cache(cache_path)
    local_index = load_local_library_index(project_root)
    ttl_seconds = max(0, cache_ttl_days) * 86400.0

    results = []
    counts = {
        "VERIFIED": 0,
        "DOI_MISMATCH": 0,
        "PREPRINT_UPGRADED": 0,
        "UNVERIFIED": 0,
        "FABRICATED": 0,
    }
    no_locator_count = 0
    try:
        for ref in refs:
            item = verify_single_reference(
                ref=ref,
                sources=sources,
                cache_conn=cache_conn,
                ttl_seconds=ttl_seconds,
                offline=offline,
                fetcher=fetcher,
                local_library_hits=local_index,
            )
            results.append(item)
            counts[item["status"]] = counts.get(item["status"], 0) + 1
            if item.get("anchor_status") == "NO_LOCATOR":
                no_locator_count += 1
    finally:
        cache_conn.close()

    report = {
        "ok": True,
        "input_path": str(input_path),
        "sources": sources,
        "offline": offline,
        "total_references": len(refs),
        "counts": counts,
        "no_locator_count": no_locator_count,
        "audit_output": str(audit_output) if audit_output else None,
        "results": results,
    }
    if audit_output is not None:
        audit_output.parent.mkdir(parents=True, exist_ok=True)
        audit_output.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return report


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    project_root = Path(args.project_root).resolve()
    input_path = Path(args.input_path).resolve()
    if not project_root.is_dir():
        return fail(f"project_root not found: {args.project_root}")
    if not input_path.is_file():
        return fail(f"input_path not found: {args.input_path}")

    sources = [s.strip().lower() for s in args.sources.split(",") if s.strip()]
    invalid = [s for s in sources if s not in VALID_SOURCES]
    if not sources or invalid:
        return fail(f"invalid sources: {invalid}; valid: {list(VALID_SOURCES)}")

    audit_output = Path(args.audit_output).resolve() if args.audit_output else None
    report = run_verification(
        project_root=project_root,
        input_path=input_path,
        sources=sources,
        offline=args.offline,
        cache_ttl_days=args.cache_ttl_days,
        audit_output=audit_output,
    )
    emit(report)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
