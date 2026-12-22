#!/usr/bin/env python3
"""Resumable multi-mirror SRA / ENA / GEO FASTQ bulk fetcher for Phi.

Resolves GEO (GSE/GSM), BioProject (PRJNA/PRJEB/PRJDB), SRA/ENA/DDBJ study/experiment/sample/run
accessions into run-level records, downloads FASTQ.gz files with deterministic failover
across ENA HTTPS, AWS S3 Open Data Program (ODP), and NCBI sra-tools prefetch, verifies
sizes/MD5/gzip integrity, and emits downstream schema-compliant samplesheet.csv,
run_metadata.tsv, and download_manifest.json.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import contextlib
import csv
import fcntl
import gzip
import hashlib
import http.client
import json
import os
import random
import re
import shutil
import socket
import subprocess
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path, PurePosixPath
from typing import Any, Iterator


USER_AGENT = os.environ.get("PHI_HTTP_USER_AGENT") or "phi-sra-fastq-fetch/1.1"
CHUNK_SIZE = 1024 * 1024  # 1 MiB streaming chunks

DEFAULT_ENA_API_BASE = "https://www.ebi.ac.uk/ena/portal/api"
DEFAULT_NCBI_EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
DEFAULT_AWS_S3_BASE = "https://sra-pub-run-odp.s3.amazonaws.com/sra"

ENA_FILEREPORT_FIELDS = ",".join(
    [
        "run_accession",
        "experiment_accession",
        "study_accession",
        "sample_accession",
        "sample_alias",
        "sample_title",
        "library_layout",
        "library_strategy",
        "instrument_platform",
        "fastq_ftp",
        "fastq_bytes",
        "fastq_md5",
        "sra_ftp",
        "sra_bytes",
        "sra_md5",
    ]
)

SOURCE_PRIORITY_MAP: dict[str, list[str]] = {
    "ena_first": ["ena_https", "aws_s3", "ncbi_prefetch"],
    "aws_first": ["aws_s3", "ena_https", "ncbi_prefetch"],
    "ena_only": ["ena_https"],
    "ncbi_only": ["ncbi_prefetch"],
}

TARGET_PIPELINES = (
    "generic",
    "rnaseq",
    "rna-seq",
    "rnafusion",
    "scrnaseq",
    "sarek",
    "atacseq",
    "chipseq",
    "methylseq",
    "ampliseq",
    "mag",
    "taxprofiler",
    "raredisease",
    "airrflow",
    "crisprseq",
)

SAMPLE_ID_BY_CHOICES = ("sample", "experiment", "run", "alias")
PATH_MODE_CHOICES = ("absolute", "basename")
STRANDEDNESS_CHOICES = ("auto", "forward", "reverse", "unstranded", "unknown")

ACCESSION_HEADER_NAMES = (
    "accession",
    "accessions",
    "run_accession",
    "experiment_accession",
    "sample_accession",
    "study_accession",
    "geo_accession",
    "bioproject",
    "srr",
    "err",
    "drr",
    "sra",
    "id",
    "run",
)

MAG_SHORT_PLATFORMS = {
    "ILLUMINA",
    "BGISEQ",
    "LS454",
    "ION_TORRENT",
    "DNBSEQ",
    "ELEMENT",
    "ULTIMA",
    "VELA_DIAGNOSTICS",
    "GENAPSYS",
    "GENEMIND",
    "TAPESTRI",
}

TAXPROFILER_PLATFORMS = {
    "ABI_SOLID",
    "BGISEQ",
    "CAPILLARY",
    "COMPLETE_GENOMICS",
    "DNBSEQ",
    "HELICOS",
    "ILLUMINA",
    "ION_TORRENT",
    "LS454",
    "OXFORD_NANOPORE",
    "PACBIO_SMRT",
}

VALID_ACCESSION_RE = re.compile(
    r"^(?:[SED]R[APRXS]|PRJ(?:NA|EB|DB)|SAM(?:N|EA?|D)|GS[EM])\d+$", re.IGNORECASE
)
DIRECT_RUN_RE = re.compile(r"^[SED]RR\d+$", re.IGNORECASE)
GEO_ACCESSION_RE = re.compile(r"^GS[EM]\d+$", re.IGNORECASE)
SRA_ANY_TOKEN_RE = re.compile(
    r"\b(?:[SED]R[APRXS]\d+|PRJ(?:NA|EB|DB)\d+|SAM(?:N|EA?|D)\d+)\b", re.IGNORECASE
)
FASTQ_INDEX_RE = re.compile(r"(?:_R?|_read)([1-4])(?:_\d+)?\.f(?:ast)?q\.gz$", re.IGNORECASE)


@dataclass
class FastqSourceEntry:
    name: str
    url: str
    expected_bytes: int = 0
    expected_md5: str = ""


@dataclass
class RunRecord:
    run_accession: str
    experiment_accession: str = ""
    study_accession: str = ""
    sample_accession: str = ""
    sample_name: str = ""
    library_layout: str = ""
    library_strategy: str = ""
    instrument_platform: str = ""
    fastq_entries: list[FastqSourceEntry] = field(default_factory=list)
    sra_url: str = ""
    sra_bytes: int = 0
    sra_md5: str = ""


def parse_bool(value: str | bool) -> bool:
    if isinstance(value, bool):
        return value
    lowered = str(value).strip().lower()
    if lowered in ("1", "true", "yes", "y", "on"):
        return True
    if lowered in ("0", "false", "no", "n", "off"):
        return False
    raise argparse.ArgumentTypeError(f"Invalid boolean value: {value!r}")


def clamp_max_concurrent(value: int) -> int:
    return max(1, min(4, int(value)))


def clamp_threads(value: int) -> int:
    return max(1, int(value))


def normalize_target_pipeline(pipeline: str) -> str:
    cleaned = (pipeline or "generic").strip().lower()
    if cleaned == "rna-seq":
        return "rnaseq"
    if cleaned not in TARGET_PIPELINES:
        raise ValueError(
            f"Unsupported target_pipeline {pipeline!r}; expected one of {', '.join(TARGET_PIPELINES)}"
        )
    return cleaned


def sanitize_identifier(raw: str, fallback: str) -> str:
    cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", (raw or "").strip()).strip("_")
    return cleaned or fallback


def sanitize_ampliseq_sample_id(raw: str, fallback: str) -> str:
    """Conform strictly to nf-core/ampliseq schema_input.json: ^[a-zA-Z][a-zA-Z0-9_]+$."""
    token = re.sub(r"[^A-Za-z0-9_]+", "_", (raw or "").strip())
    token = re.sub(r"_+", "_", token).strip("_")
    if not token:
        token = re.sub(r"[^A-Za-z0-9_]+", "_", fallback).strip("_") or "S1"
    if not re.match(r"^[A-Za-z]", token):
        token = f"S_{token}"
    if len(token) < 2:
        token = f"{token}_1"
    return token


def resolve_sample_id(res: dict[str, Any], sample_id_by: str) -> str:
    run_acc = str(res.get("run_accession") or "").strip() or "SAMPLE"
    exp_acc = str(res.get("experiment_accession") or "").strip()
    smp_acc = str(res.get("sample_accession") or "").strip()
    alias = str(res.get("sample_name") or "").strip()

    if sample_id_by == "run":
        chosen = run_acc
    elif sample_id_by == "experiment":
        chosen = exp_acc or smp_acc or run_acc
    elif sample_id_by == "alias":
        chosen = alias or smp_acc or exp_acc or run_acc
    else:  # "sample"
        chosen = smp_acc or exp_acc or run_acc
    return sanitize_identifier(chosen, run_acc)


def normalize_taxprofiler_platform(raw_platform: str) -> str:
    """Return an instrument_platform value compliant with nf-core/taxprofiler v2.x schema_input.json."""
    up = re.sub(r"[\s-]+", "_", (raw_platform or "").strip().upper())
    if up in TAXPROFILER_PLATFORMS:
        return up
    if "NANOPORE" in up or up == "ONT" or up.startswith("ONT_"):
        return "OXFORD_NANOPORE"
    if "PACBIO" in up or "SMRT" in up or "SEQUEL" in up or "REVIO" in up:
        return "PACBIO_SMRT"
    if "SOLID" in up:
        return "ABI_SOLID"
    if "COMPLETE" in up and "GENOMICS" in up:
        return "COMPLETE_GENOMICS"
    for cand in ("BGISEQ", "DNBSEQ", "ION_TORRENT", "LS454", "HELICOS", "CAPILLARY", "ILLUMINA"):
        if cand in up:
            return cand
    return "ILLUMINA"


def normalize_mag_platform(raw_platform: str) -> tuple[bool, str]:
    """Return (is_long_read, normalized_mag_platform) compliant with nf-core/mag 5.x schema."""
    up = re.sub(r"[\s-]+", "_", (raw_platform or "").strip().upper())
    if "NANOPORE" in up or up == "ONT":
        return True, "OXFORD_NANOPORE_HQ" if "HQ" in up else "OXFORD_NANOPORE"
    if "PACBIO" in up or "SMRT" in up:
        return True, "PACBIO_CLR" if "CLR" in up else "PACBIO_HIFI"
    if up in MAG_SHORT_PLATFORMS:
        return False, up
    for cand in ("BGISEQ", "DNBSEQ", "ION_TORRENT", "LS454", "ELEMENT", "ULTIMA", "ILLUMINA"):
        if cand in up:
            return False, cand
    return False, "ILLUMINA"


def normalize_ena_url(raw_url: str) -> str:
    cleaned = raw_url.strip()
    if not cleaned:
        return ""
    if cleaned.startswith(("https://", "http://", "file://")):
        return cleaned
    if cleaned.startswith("ftp://"):
        return "https://" + cleaned[len("ftp://") :]
    return "https://" + cleaned.lstrip("/")


def filename_from_url(url: str) -> str:
    parsed = urllib.parse.urlparse(url)
    name = PurePosixPath(parsed.path).name
    if not name:
        raise ValueError(f"Cannot derive filename from URL: {url!r}")
    return name


def parse_accessions(
    accessions_str: str | None, accessions_file: str | None
) -> list[str]:
    raw_tokens: list[str] = []

    if accessions_str:
        for tok in re.split(r"[\s,;]+", accessions_str.strip()):
            if tok:
                raw_tokens.append(tok)

    if accessions_file:
        path = Path(accessions_file)
        if not path.is_file():
            raise FileNotFoundError(f"Accessions file not found: {accessions_file}")
        raw_text = path.read_text(encoding="utf-8-sig")
        lines = [
            ln.strip()
            for ln in raw_text.splitlines()
            if ln.strip() and not ln.strip().startswith("#")
        ]
        if lines:
            first = lines[0]
            delim: str | None = None
            if "\t" in first:
                delim = "\t"
            elif "," in first:
                delim = ","

            header_col: int | None = None
            if delim is not None:
                header_cells = [
                    c.strip().strip('"').strip("'").lower()
                    for c in next(csv.reader([first], delimiter=delim))
                ]
                for preferred in ACCESSION_HEADER_NAMES:
                    if preferred in header_cells:
                        header_col = header_cells.index(preferred)
                        break

            if header_col is not None and delim is not None:
                reader = csv.reader(lines[1:], delimiter=delim)
                for row in reader:
                    if header_col < len(row):
                        cell = row[header_col].strip()
                        if cell:
                            raw_tokens.append(cell)
            else:
                start_idx = (
                    1
                    if first.strip().strip('"').strip("'").lower() in ACCESSION_HEADER_NAMES
                    else 0
                )
                for ln in lines[start_idx:]:
                    for tok in re.split(r"[\s,;]+", ln):
                        if tok:
                            raw_tokens.append(tok)

    seen: set[str] = set()
    normalized: list[str] = []
    invalid: list[str] = []
    for tok in raw_tokens:
        acc = tok.strip().strip('"').strip("'").upper()
        if not acc:
            continue
        if not VALID_ACCESSION_RE.match(acc):
            invalid.append(tok)
            continue
        if acc not in seen:
            seen.add(acc)
            normalized.append(acc)

    if invalid:
        raise ValueError(
            f"Unrecognized accession(s): {', '.join(invalid)}. "
            "Expected GSE/GSM/PRJNA/PRJEB/PRJDB/SRP/ERP/DRP/SRA/ERA/DRA/SRX/ERX/DRX/SRS/ERS/DRS/SAMN/SAMEA/SAMD/SRR/ERR/DRR."
        )
    if not normalized:
        raise ValueError(
            "No valid accessions provided. Supply --accessions and/or --accessions_file."
        )
    return normalized


def _backoff_sleep(attempt: int, base_delay: float) -> None:
    if base_delay <= 0:
        return
    delay = min(60.0, base_delay * (2 ** (attempt - 1)) * random.uniform(0.7, 1.3))
    time.sleep(delay)


def http_get_text(
    url: str,
    *,
    max_retries: int = 5,
    retry_base_delay: float = 1.0,
    timeout: float = 30.0,
) -> str:
    last_err: Exception | None = None
    attempts = max(1, int(max_retries))
    for attempt in range(1, attempts + 1):
        req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                data = resp.read()
                return data.decode("utf-8", errors="replace")
        except urllib.error.HTTPError as exc:
            last_err = exc
            if exc.code in (429, 500, 502, 503, 504) or 500 <= exc.code < 600:
                if attempt < attempts:
                    _backoff_sleep(attempt, retry_base_delay)
                    continue
            raise
        except (
            urllib.error.URLError,
            TimeoutError,
            socket.timeout,
            http.client.IncompleteRead,
            OSError,
        ) as exc:
            last_err = exc
            if attempt < attempts:
                _backoff_sleep(attempt, retry_base_delay)
                continue
            raise
    assert last_err is not None
    raise last_err


def resolve_geo_accession(
    geo_acc: str,
    *,
    ncbi_eutils_base: str,
    max_retries: int,
    retry_base_delay: float,
    timeout: float,
) -> list[str]:
    base = ncbi_eutils_base.rstrip("/")
    is_gsm = geo_acc.upper().startswith("GSM")
    term = f"{geo_acc}[ACCN]" if is_gsm else f"{geo_acc}[ACCN] AND gse[ETYP]"
    esearch_url = (
        f"{base}/esearch.fcgi?db=gds&term={urllib.parse.quote(term)}&retmax=500&retmode=json"
    )
    esearch_json = json.loads(
        http_get_text(
            esearch_url,
            max_retries=max_retries,
            retry_base_delay=retry_base_delay,
            timeout=timeout,
        )
    )
    idlist = [str(uid) for uid in esearch_json.get("esearchresult", {}).get("idlist", [])]
    if not idlist and not is_gsm:
        # Fallback if test/custom endpoint expects plain {geo_acc}[ACCN] query
        fallback_url = (
            f"{base}/esearch.fcgi?db=gds&term={urllib.parse.quote(f'{geo_acc}[ACCN]')}&retmax=500&retmode=json"
        )
        esearch_json = json.loads(
            http_get_text(
                fallback_url,
                max_retries=max_retries,
                retry_base_delay=retry_base_delay,
                timeout=timeout,
            )
        )
        idlist = [str(uid) for uid in esearch_json.get("esearchresult", {}).get("idlist", [])]
    if not idlist:
        return []

    ids_param = ",".join(idlist)
    esummary_url = f"{base}/esummary.fcgi?db=gds&id={urllib.parse.quote(ids_param)}&retmode=json"
    esummary_json = json.loads(
        http_get_text(
            esummary_url,
            max_retries=max_retries,
            retry_base_delay=retry_base_delay,
            timeout=timeout,
        )
    )
    result = esummary_json.get("result", {})
    uids = [str(u) for u in result.get("uids", idlist)]

    records = [result[u] for u in uids if isinstance(result.get(u), dict)]
    exact_matches = [
        r for r in records if str(r.get("accession", "")).upper() == geo_acc.upper()
    ]
    selected_records = exact_matches if exact_matches else records
    selected_uids = [
        str(u)
        for u in uids
        if isinstance(result.get(u), dict)
        and (
            not exact_matches
            or str(result[u].get("accession", "")).upper() == geo_acc.upper()
        )
    ] or idlist

    specific_targets: list[str] = []
    study_targets: list[str] = []

    def _collect(token: str) -> None:
        up = token.strip().upper()
        if not up or not VALID_ACCESSION_RE.match(up):
            return
        if up.startswith(("SRR", "ERR", "DRR", "SRX", "ERX", "DRX", "SRS", "ERS", "DRS", "SAM")):
            if up not in specific_targets:
                specific_targets.append(up)
        elif not is_gsm and up.startswith(("SRP", "ERP", "DRP", "SRA", "ERA", "DRA", "PRJNA", "PRJEB", "PRJDB")):
            if up not in study_targets:
                study_targets.append(up)

    for rec in selected_records:
        if not is_gsm:
            bioproject = str(rec.get("bioproject") or "").strip()
            if bioproject:
                _collect(bioproject)
        for rel in rec.get("extrelations") or []:
            if not isinstance(rel, dict):
                continue
            target_obj = str(rel.get("targetobject") or "").strip()
            if target_obj:
                for m in SRA_ANY_TOKEN_RE.findall(target_obj):
                    _collect(m)
        for key in ("srp", "sra", "sra_accession"):
            val = rec.get(key)
            if isinstance(val, str):
                for m in SRA_ANY_TOKEN_RE.findall(val):
                    _collect(m)

    if is_gsm:
        if specific_targets:
            return specific_targets
    elif study_targets or specific_targets:
        combined: list[str] = []
        for item in study_targets + specific_targets:
            if item not in combined:
                combined.append(item)
        return combined

    # Fallback: elink gds -> sra on selected_uids, then esummary db=sra
    elink_ids = ",".join(selected_uids)
    elink_url = (
        f"{base}/elink.fcgi?dbfrom=gds&db=sra&id={urllib.parse.quote(elink_ids)}&retmode=json"
    )
    elink_json = json.loads(
        http_get_text(
            elink_url,
            max_retries=max_retries,
            retry_base_delay=retry_base_delay,
            timeout=timeout,
        )
    )
    sra_ids: list[str] = []
    for linkset in elink_json.get("linksets", []):
        for lsdb in linkset.get("linksetdbs", []):
            for lid in lsdb.get("links", []):
                s = str(lid).strip()
                if s and s not in sra_ids:
                    sra_ids.append(s)
    if not sra_ids:
        return []

    sra_summary_url = (
        f"{base}/esummary.fcgi?db=sra&id={urllib.parse.quote(','.join(sra_ids))}&retmode=json"
    )
    sra_summary_json = json.loads(
        http_get_text(
            sra_summary_url,
            max_retries=max_retries,
            retry_base_delay=retry_base_delay,
            timeout=timeout,
        )
    )
    sra_res = sra_summary_json.get("result", {})
    sra_runs: list[str] = []
    sra_exps: list[str] = []
    sra_other: list[str] = []
    for suid in sra_res.get("uids", sra_ids):
        srec = sra_res.get(str(suid))
        if not isinstance(srec, dict):
            continue
        blob = f"{srec.get('runs', '')} {srec.get('expxml', '')}"
        for m in SRA_ANY_TOKEN_RE.findall(blob):
            up = m.upper()
            if DIRECT_RUN_RE.match(up):
                if up not in sra_runs:
                    sra_runs.append(up)
            elif up.startswith(("SRX", "ERX", "DRX", "SRS", "ERS", "DRS", "SAM")):
                if up not in sra_exps:
                    sra_exps.append(up)
            elif not is_gsm:
                if up not in sra_other:
                    sra_other.append(up)
    if sra_runs:
        return sra_runs
    if sra_exps:
        return sra_exps
    return sra_other


def query_ena_filereport(
    accession: str,
    *,
    ena_api_base: str,
    max_retries: int,
    retry_base_delay: float,
    timeout: float,
) -> list[RunRecord]:
    base = ena_api_base.rstrip("/")
    url = (
        f"{base}/filereport?accession={urllib.parse.quote(accession)}"
        f"&result=read_run&fields={urllib.parse.quote(ENA_FILEREPORT_FIELDS)}&format=tsv"
    )
    try:
        tsv_text = http_get_text(
            url,
            max_retries=max_retries,
            retry_base_delay=retry_base_delay,
            timeout=timeout,
        )
    except Exception as exc:
        if DIRECT_RUN_RE.match(accession):
            print(
                f"[warn] ENA filereport unavailable for {accession} ({exc}); "
                "falling back to minimal run record for AWS S3 / NCBI prefetch.",
                file=sys.stderr,
            )
            return [RunRecord(run_accession=accession.upper())]
        raise

    lines = [ln for ln in tsv_text.splitlines() if ln.strip()]
    if len(lines) < 2:
        if DIRECT_RUN_RE.match(accession):
            return [RunRecord(run_accession=accession.upper())]
        return []

    reader = csv.DictReader(lines, delimiter="\t")
    runs: list[RunRecord] = []
    for row in reader:
        run_acc = (row.get("run_accession") or "").strip().upper()
        if not run_acc:
            continue
        ftp_list = [u.strip() for u in (row.get("fastq_ftp") or "").split(";") if u.strip()]
        bytes_list = [b.strip() for b in (row.get("fastq_bytes") or "").split(";") if b.strip()]
        md5_list = [m.strip().lower() for m in (row.get("fastq_md5") or "").split(";") if m.strip()]

        entries: list[FastqSourceEntry] = []
        for idx, raw_url in enumerate(ftp_list):
            url_norm = normalize_ena_url(raw_url)
            if not url_norm:
                continue
            exp_bytes = 0
            if idx < len(bytes_list):
                try:
                    exp_bytes = int(bytes_list[idx])
                except ValueError:
                    exp_bytes = 0
            exp_md5 = md5_list[idx] if idx < len(md5_list) else ""
            entries.append(
                FastqSourceEntry(
                    name=filename_from_url(url_norm),
                    url=url_norm,
                    expected_bytes=exp_bytes,
                    expected_md5=exp_md5,
                )
            )

        sra_ftp_raw = (row.get("sra_ftp") or "").split(";")[0].strip()
        sra_url = normalize_ena_url(sra_ftp_raw) if sra_ftp_raw else ""
        sra_bytes_raw = (row.get("sra_bytes") or "").split(";")[0].strip()
        try:
            sra_bytes = int(sra_bytes_raw) if sra_bytes_raw else 0
        except ValueError:
            sra_bytes = 0
        sra_md5 = (row.get("sra_md5") or "").split(";")[0].strip().lower()

        sample_name = (
            (row.get("sample_alias") or "").strip()
            or (row.get("sample_title") or "").strip()
            or (row.get("sample_accession") or "").strip()
            or run_acc
        )
        runs.append(
            RunRecord(
                run_accession=run_acc,
                experiment_accession=(row.get("experiment_accession") or "").strip(),
                study_accession=(row.get("study_accession") or "").strip(),
                sample_accession=(row.get("sample_accession") or "").strip(),
                sample_name=sample_name,
                library_layout=(row.get("library_layout") or "").strip(),
                library_strategy=(row.get("library_strategy") or "").strip(),
                instrument_platform=(row.get("instrument_platform") or "").strip(),
                fastq_entries=entries,
                sra_url=sra_url,
                sra_bytes=sra_bytes,
                sra_md5=sra_md5,
            )
        )

    if not runs and DIRECT_RUN_RE.match(accession):
        return [RunRecord(run_accession=accession.upper())]
    return runs


def resolve_all_runs(
    accessions: list[str],
    *,
    ena_api_base: str,
    ncbi_eutils_base: str,
    max_retries: int,
    retry_base_delay: float,
    timeout: float,
) -> list[RunRecord]:
    expanded_targets: list[str] = []
    for acc in accessions:
        if GEO_ACCESSION_RE.match(acc):
            geo_targets = resolve_geo_accession(
                acc,
                ncbi_eutils_base=ncbi_eutils_base,
                max_retries=max_retries,
                retry_base_delay=retry_base_delay,
                timeout=timeout,
            )
            if not geo_targets:
                print(
                    f"[warn] GEO accession {acc} did not resolve to any SRA/BioProject accession.",
                    file=sys.stderr,
                )
            for t in geo_targets:
                if t not in expanded_targets:
                    expanded_targets.append(t)
        else:
            if acc not in expanded_targets:
                expanded_targets.append(acc)

    by_run: dict[str, RunRecord] = {}
    ordered_ids: list[str] = []
    for target in expanded_targets:
        records = query_ena_filereport(
            target,
            ena_api_base=ena_api_base,
            max_retries=max_retries,
            retry_base_delay=retry_base_delay,
            timeout=timeout,
        )
        for rec in records:
            if rec.run_accession not in by_run:
                by_run[rec.run_accession] = rec
                ordered_ids.append(rec.run_accession)
            elif not by_run[rec.run_accession].fastq_entries and rec.fastq_entries:
                by_run[rec.run_accession] = rec

    resolved = [by_run[rid] for rid in ordered_ids]
    if not resolved:
        raise RuntimeError(
            f"Resolved 0 sequencing runs from input accession(s): {', '.join(accessions)}. "
            "Verify the accessions exist and contain public SRA/ENA read runs."
        )
    return resolved


class _Md5FileWrapper:
    """Wrap a binary stream to compute MD5 in the same pass as gzip verification."""

    def __init__(self, raw_fh: Any) -> None:
        self._raw = raw_fh
        self.hasher = hashlib.md5()

    def read(self, size: int = -1) -> bytes:
        chunk = self._raw.read(size)
        if chunk:
            self.hasher.update(chunk)
        return chunk


def compute_md5(path: Path) -> str:
    h = hashlib.md5()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(CHUNK_SIZE)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def verify_file_md5_and_gzip(path: Path, *, verify_gzip: bool = True) -> tuple[str, bool]:
    """Compute file MD5 and optionally verify gzip integrity in a single sequential read."""
    if not path.is_file() or path.stat().st_size == 0:
        return "", False
    if not verify_gzip:
        return compute_md5(path), True

    with path.open("rb") as raw:
        magic = raw.read(2)
        if magic != b"\x1f\x8b":
            return "", False
        raw.seek(0)
        md5_wrapper = _Md5FileWrapper(raw)
        try:
            with gzip.GzipFile(fileobj=md5_wrapper, mode="rb") as gz:
                while True:
                    chunk = gz.read(CHUNK_SIZE)
                    if not chunk:
                        break
            # Drain any trailing unread bytes so MD5 covers the entire file deterministically
            while md5_wrapper.read(CHUNK_SIZE):
                pass
            return md5_wrapper.hasher.hexdigest(), True
        except (OSError, EOFError, gzip.BadGzipFile, Exception):
            return "", False


def verify_gzip_file(path: Path) -> bool:
    _, gz_ok = verify_file_md5_and_gzip(path, verify_gzip=True)
    return gz_ok


@contextlib.contextmanager
def run_file_lock(locks_dir: Path, run_accession: str) -> Iterator[None]:
    locks_dir.mkdir(parents=True, exist_ok=True)
    lock_path = locks_dir / f"{run_accession}.lock"
    fh = lock_path.open("a+", encoding="utf-8")
    try:
        fcntl.flock(fh.fileno(), fcntl.LOCK_EX)
        yield
    finally:
        try:
            fcntl.flock(fh.fileno(), fcntl.LOCK_UN)
        finally:
            fh.close()


def sort_fastq_names(names: list[str]) -> list[str]:
    def _sort_key(name: str) -> tuple[int, int, str]:
        m = FASTQ_INDEX_RE.search(name)
        if m:
            return (0, int(m.group(1)), name)
        return (1, 0, name)

    return sorted(names, key=_sort_key)


def _link_or_copy(src: Path, dst: Path) -> None:
    if dst.exists() or dst.is_symlink():
        with contextlib.suppress(OSError):
            if dst.exists() and dst.resolve() == src.resolve():
                return
        dst.unlink()
    try:
        os.symlink(src.resolve(), dst)
    except OSError:
        tmp_dst = dst.with_suffix(dst.suffix + ".copytmp")
        shutil.copy2(src, tmp_dst)
        os.replace(tmp_dst, dst)


def find_reusable_files(
    run: RunRecord,
    *,
    outdir: Path,
    existing_dir: Path | None,
    verify_gzip: bool,
) -> tuple[str, list[dict[str, Any]]] | None:
    candidate_dirs: list[tuple[str, Path]] = [("outdir_cache", outdir)]
    if existing_dir is not None and existing_dir.is_dir():
        if existing_dir.resolve() != outdir.resolve():
            candidate_dirs.append(("existing_dir", existing_dir))

    for source_label, cand_dir in candidate_dirs:
        if run.fastq_entries:
            matched: list[tuple[Path, str, int, str, bool]] = []
            ok = True
            for entry in run.fastq_entries:
                cand_path = cand_dir / entry.name
                if not cand_path.is_file():
                    ok = False
                    break
                size = cand_path.stat().st_size
                if size == 0:
                    ok = False
                    break
                if entry.expected_bytes > 0 and size != entry.expected_bytes:
                    ok = False
                    break
                md5_val, gz_ok = verify_file_md5_and_gzip(cand_path, verify_gzip=verify_gzip)
                if not gz_ok:
                    ok = False
                    break
                if entry.expected_md5 and md5_val.lower() != entry.expected_md5.lower():
                    ok = False
                    break
                matched.append((cand_path, entry.name, size, md5_val, gz_ok))
            if ok and matched:
                files_info: list[dict[str, Any]] = []
                for src_path, fname, size, md5_val, gz_ok in matched:
                    if source_label != "outdir_cache":
                        _link_or_copy(src_path, outdir / fname)
                    files_info.append(
                        {
                            "name": fname,
                            "bytes": size,
                            "md5": md5_val,
                            "gzip_ok": gz_ok,
                        }
                    )
                return source_label, files_info
        else:
            prefix = run.run_accession
            canonical_re = re.compile(
                rf"^{re.escape(prefix)}(?:_(?:R?[1-4]|[1-4]))?\.f(?:ast)?q\.gz$",
                re.IGNORECASE,
            )
            found = [
                p
                for p in cand_dir.iterdir()
                if p.is_file() and canonical_re.match(p.name)
            ]
            if not found:
                continue
            if run.library_layout.strip().upper() == "PAIRED" and len(found) < 2:
                continue
            ordered_names = sort_fastq_names([p.name for p in found])
            matched_generic: list[tuple[Path, str, int, str, bool]] = []
            ok = True
            for fname in ordered_names:
                cand_path = cand_dir / fname
                size = cand_path.stat().st_size
                if size == 0:
                    ok = False
                    break
                md5_val, gz_ok = verify_file_md5_and_gzip(cand_path, verify_gzip=verify_gzip)
                if not gz_ok:
                    ok = False
                    break
                matched_generic.append((cand_path, fname, size, md5_val, gz_ok))
            if ok and matched_generic:
                files_info = []
                for src_path, fname, size, md5_val, gz_ok in matched_generic:
                    if source_label != "outdir_cache":
                        _link_or_copy(src_path, outdir / fname)
                    files_info.append(
                        {
                            "name": fname,
                            "bytes": size,
                            "md5": md5_val,
                            "gzip_ok": gz_ok,
                        }
                    )
                return source_label, files_info
    return None


def _parse_content_range(header_val: str) -> tuple[int | None, int | None]:
    """Parse HTTP Content-Range header, returning (range_start, total_bytes)."""
    m_range = re.match(r"^\s*bytes\s+(\d+)-(\d+)/(\d+|\*)\s*$", header_val or "", re.IGNORECASE)
    if m_range:
        start = int(m_range.group(1))
        total = int(m_range.group(3)) if m_range.group(3).isdigit() else None
        return start, total
    m_unsat = re.match(r"^\s*bytes\s+\*/(\d+)\s*$", header_val or "", re.IGNORECASE)
    if m_unsat:
        return None, int(m_unsat.group(1))
    return None, None


def download_file_resumable(
    url: str,
    part_path: Path,
    *,
    expected_bytes: int = 0,
    expected_md5: str = "",
    verify_gzip: bool = False,
    max_retries: int = 5,
    retry_base_delay: float = 1.0,
    timeout: float = 60.0,
) -> tuple[int, str]:
    part_path.parent.mkdir(parents=True, exist_ok=True)

    if url.startswith("file://"):
        parsed = urllib.parse.urlparse(url)
        src_path = Path(urllib.request.url2pathname(parsed.path))
        if not src_path.is_file():
            raise FileNotFoundError(f"Local file URL not found: {src_path}")
        total = 0
        with src_path.open("rb") as src_fh, part_path.open("wb") as dst_fh:
            while True:
                chunk = src_fh.read(CHUNK_SIZE)
                if not chunk:
                    break
                dst_fh.write(chunk)
                total += len(chunk)
        if expected_bytes > 0 and total != expected_bytes:
            part_path.unlink(missing_ok=True)
            raise RuntimeError(
                f"Size mismatch for {url}: expected {expected_bytes} bytes, got {total}"
            )
        md5_val, gz_ok = verify_file_md5_and_gzip(part_path, verify_gzip=verify_gzip)
        if verify_gzip and not gz_ok:
            part_path.unlink(missing_ok=True)
            raise RuntimeError(f"Gzip integrity verification failed for {url}")
        if expected_md5 and md5_val.lower() != expected_md5.lower():
            part_path.unlink(missing_ok=True)
            raise RuntimeError(
                f"MD5 mismatch for {url}: expected {expected_md5}, got {md5_val}"
            )
        return total, md5_val

    attempts = max(1, int(max_retries))
    last_err: Exception | None = None
    effective_expected = expected_bytes

    for attempt in range(1, attempts + 1):
        existing_size = part_path.stat().st_size if part_path.exists() else 0

        if effective_expected > 0 and existing_size == effective_expected:
            md5_val, gz_ok = verify_file_md5_and_gzip(part_path, verify_gzip=verify_gzip)
            if (not verify_gzip or gz_ok) and (
                not expected_md5 or md5_val.lower() == expected_md5.lower()
            ):
                return existing_size, md5_val
            part_path.unlink(missing_ok=True)
            existing_size = 0
        elif effective_expected > 0 and existing_size > effective_expected:
            part_path.unlink(missing_ok=True)
            existing_size = 0

        headers = {"User-Agent": USER_AGENT}
        if existing_size > 0:
            headers["Range"] = f"bytes={existing_size}-"

        req = urllib.request.Request(url, headers=headers)
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                status = getattr(resp, "status", resp.getcode())
                content_length_raw = resp.headers.get("Content-Length") if resp.headers else None
                content_length = (
                    int(content_length_raw)
                    if content_length_raw and content_length_raw.strip().isdigit()
                    else 0
                )
                if existing_size > 0 and status == 206:
                    cr_header = resp.headers.get("Content-Range", "") if resp.headers else ""
                    range_start, range_total = _parse_content_range(cr_header)
                    if range_start is not None and range_start != existing_size:
                        raise RuntimeError(
                            f"Unexpected HTTP 206 Content-Range start {range_start} != {existing_size} for {url}"
                        )
                    if effective_expected == 0:
                        if range_total and range_total > 0:
                            effective_expected = range_total
                        elif content_length > 0:
                            effective_expected = existing_size + content_length
                    mode = "ab"
                else:
                    if expected_bytes == 0:
                        effective_expected = content_length if content_length > 0 else 0
                    mode = "wb"
                with part_path.open(mode) as out_fh:
                    while True:
                        chunk = resp.read(CHUNK_SIZE)
                        if not chunk:
                            break
                        out_fh.write(chunk)
        except urllib.error.HTTPError as exc:
            last_err = exc
            if exc.code == 416 and existing_size > 0:
                content_range = exc.headers.get("Content-Range", "") if exc.headers else ""
                _, remote_total = _parse_content_range(content_range)
                if (effective_expected > 0 and existing_size == effective_expected) or (
                    remote_total and existing_size == remote_total
                ):
                    md5_val, gz_ok = verify_file_md5_and_gzip(part_path, verify_gzip=verify_gzip)
                    if (not verify_gzip or gz_ok) and (
                        not expected_md5 or md5_val.lower() == expected_md5.lower()
                    ):
                        return existing_size, md5_val
                part_path.unlink(missing_ok=True)
                if attempt < attempts:
                    _backoff_sleep(attempt, retry_base_delay)
                    continue
                raise
            if exc.code in (429, 500, 502, 503, 504) or 500 <= exc.code < 600:
                if attempt < attempts:
                    _backoff_sleep(attempt, retry_base_delay)
                    continue
                raise
            # Non-retryable 4xx (404, 403, etc.): fail fast for mirror fallback
            raise
        except (
            urllib.error.URLError,
            TimeoutError,
            socket.timeout,
            http.client.IncompleteRead,
            OSError,
            RuntimeError,
        ) as exc:
            last_err = exc
            if isinstance(exc, RuntimeError) and "Content-Range start" in str(exc):
                part_path.unlink(missing_ok=True)
            if attempt < attempts:
                _backoff_sleep(attempt, retry_base_delay)
                continue
            raise

        actual_size = part_path.stat().st_size if part_path.exists() else 0
        if actual_size == 0:
            last_err = RuntimeError(f"Downloaded 0 bytes from {url}")
            part_path.unlink(missing_ok=True)
            if attempt < attempts:
                _backoff_sleep(attempt, retry_base_delay)
                continue
            raise last_err

        if effective_expected > 0 and actual_size < effective_expected:
            # Keep partial file so next retry sends Range resume
            last_err = RuntimeError(
                f"Incomplete download for {url}: got {actual_size}/{effective_expected} bytes"
            )
            if attempt < attempts:
                _backoff_sleep(attempt, retry_base_delay)
                continue
            raise last_err

        if effective_expected > 0 and actual_size > effective_expected:
            last_err = RuntimeError(
                f"Oversized download for {url}: got {actual_size}, expected {effective_expected}"
            )
            part_path.unlink(missing_ok=True)
            if attempt < attempts:
                _backoff_sleep(attempt, retry_base_delay)
                continue
            raise last_err

        actual_md5, gz_ok = verify_file_md5_and_gzip(part_path, verify_gzip=verify_gzip)
        if verify_gzip and not gz_ok:
            last_err = RuntimeError(f"Gzip integrity verification failed for {url}")
            part_path.unlink(missing_ok=True)
            if attempt < attempts:
                _backoff_sleep(attempt, retry_base_delay)
                continue
            raise last_err
        if expected_md5 and actual_md5.lower() != expected_md5.lower():
            last_err = RuntimeError(
                f"MD5 mismatch for {url}: expected {expected_md5}, got {actual_md5}"
            )
            part_path.unlink(missing_ok=True)
            if attempt < attempts:
                _backoff_sleep(attempt, retry_base_delay)
                continue
            raise last_err

        return actual_size, actual_md5

    assert last_err is not None
    raise last_err


def _compress_fastq_to_gz(src_fastq: Path, dst_gz_part: Path, threads: int) -> None:
    pigz_bin = shutil.which("pigz")
    if pigz_bin:
        with dst_gz_part.open("wb") as out_fh:
            proc = subprocess.run(
                [pigz_bin, "-p", str(threads), "-c", str(src_fastq)],
                stdout=out_fh,
                stderr=subprocess.PIPE,
                check=False,
            )
        if proc.returncode != 0:
            dst_gz_part.unlink(missing_ok=True)
            raise RuntimeError(
                f"pigz failed on {src_fastq.name} (exit {proc.returncode}): "
                f"{proc.stderr.decode('utf-8', errors='replace').strip()}"
            )
        return

    with src_fastq.open("rb") as in_fh, gzip.open(dst_gz_part, "wb", compresslevel=6) as gz_fh:
        while True:
            chunk = in_fh.read(CHUNK_SIZE)
            if not chunk:
                break
            gz_fh.write(chunk)


def convert_sra_to_fastq_gz(
    sra_path: Path,
    *,
    run_tmp: Path,
    outdir: Path,
    threads: int,
    include_technical: bool,
    verify_gzip: bool,
) -> list[dict[str, Any]]:
    fasterq_bin = shutil.which("fasterq-dump")
    if not fasterq_bin:
        raise FileNotFoundError(
            "fasterq-dump binary not found on PATH (required for aws_s3 / ncbi_prefetch conversion)"
        )

    fq_outdir = run_tmp / "fastq_raw"
    fq_outdir.mkdir(parents=True, exist_ok=True)
    cmd = [
        fasterq_bin,
        "--split-files",
        "--threads",
        str(threads),
        "--temp",
        str(run_tmp),
        "--outdir",
        str(fq_outdir),
    ]
    if include_technical:
        cmd.append("--include-technical")
    cmd.append(str(sra_path))

    proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        raise RuntimeError(
            f"fasterq-dump failed (exit {proc.returncode}): {(proc.stderr or proc.stdout).strip()}"
        )

    raw_fastqs = sorted(
        [
            p
            for p in fq_outdir.iterdir()
            if p.is_file() and (p.name.endswith(".fastq") or p.name.endswith(".fq"))
        ],
        key=lambda p: sort_fastq_names([p.name + ".gz"])[0],
    )
    if not raw_fastqs:
        raise RuntimeError(f"fasterq-dump produced no FASTQ files for {sra_path.name}")

    staged: list[tuple[Path, str, int, str, bool]] = []
    for fq in raw_fastqs:
        final_name = fq.name + ".gz"
        gz_part = run_tmp / (final_name + ".part")
        _compress_fastq_to_gz(fq, gz_part, threads)
        # Immediately remove uncompressed FASTQ to keep disk usage bounded
        fq.unlink(missing_ok=True)
        md5_val, gz_ok = verify_file_md5_and_gzip(gz_part, verify_gzip=verify_gzip)
        if not gz_ok:
            gz_part.unlink(missing_ok=True)
            raise RuntimeError(f"Gzip integrity check failed after compressing {final_name}")
        size = gz_part.stat().st_size
        staged.append((gz_part, final_name, size, md5_val, gz_ok))

    ordered_names = sort_fastq_names([item[1] for item in staged])
    staged_by_name = {item[1]: item for item in staged}
    files_info: list[dict[str, Any]] = []
    for fname in ordered_names:
        gz_part, _, size, md5_val, gz_ok = staged_by_name[fname]
        dst_file = outdir / fname
        if dst_file.is_symlink():
            dst_file.unlink()
        os.replace(gz_part, dst_file)
        files_info.append(
            {
                "name": fname,
                "bytes": size,
                "md5": md5_val,
                "gzip_ok": gz_ok,
            }
        )
    return files_info


def fetch_via_ena_https(
    run: RunRecord,
    *,
    outdir: Path,
    verify_gzip: bool,
    max_retries: int,
    retry_base_delay: float,
    timeout: float,
) -> list[dict[str, Any]]:
    if not run.fastq_entries:
        raise RuntimeError(f"No ENA fastq_ftp URLs available for {run.run_accession}")

    run_tmp = outdir / ".tmp" / run.run_accession
    run_tmp.mkdir(parents=True, exist_ok=True)

    staged: list[tuple[Path, str, int, str, bool]] = []
    for entry in run.fastq_entries:
        part_path = run_tmp / f"{entry.name}.part"
        size, md5_val = download_file_resumable(
            entry.url,
            part_path,
            expected_bytes=entry.expected_bytes,
            expected_md5=entry.expected_md5,
            verify_gzip=verify_gzip,
            max_retries=max_retries,
            retry_base_delay=retry_base_delay,
            timeout=timeout,
        )
        staged.append((part_path, entry.name, size, md5_val, bool(verify_gzip)))

    ordered_names = sort_fastq_names([item[1] for item in staged])
    staged_by_name = {item[1]: item for item in staged}
    files_info: list[dict[str, Any]] = []
    for fname in ordered_names:
        part_path, _, size, md5_val, gz_ok = staged_by_name[fname]
        dst_file = outdir / fname
        if dst_file.is_symlink():
            dst_file.unlink()
        os.replace(part_path, dst_file)
        files_info.append(
            {
                "name": fname,
                "bytes": size,
                "md5": md5_val,
                "gzip_ok": gz_ok,
            }
        )

    shutil.rmtree(run_tmp, ignore_errors=True)
    return files_info


def fetch_via_aws_s3(
    run: RunRecord,
    *,
    outdir: Path,
    aws_s3_base: str,
    threads: int,
    include_technical: bool,
    verify_gzip: bool,
    max_retries: int,
    retry_base_delay: float,
    timeout: float,
) -> list[dict[str, Any]]:
    if not shutil.which("fasterq-dump"):
        raise FileNotFoundError(
            "fasterq-dump binary not found on PATH (required for aws_s3 / ncbi_prefetch conversion)"
        )
    run_tmp = outdir / ".tmp" / f"{run.run_accession}_aws_s3"
    run_tmp.mkdir(parents=True, exist_ok=True)
    try:
        sra_url = f"{aws_s3_base.rstrip('/')}/{run.run_accession}/{run.run_accession}"
        sra_part = run_tmp / f"{run.run_accession}.sra.part"
        download_file_resumable(
            sra_url,
            sra_part,
            expected_bytes=0,
            expected_md5="",
            max_retries=max_retries,
            retry_base_delay=retry_base_delay,
            timeout=timeout,
        )
        sra_path = run_tmp / f"{run.run_accession}.sra"
        os.replace(sra_part, sra_path)
        files_info = convert_sra_to_fastq_gz(
            sra_path,
            run_tmp=run_tmp,
            outdir=outdir,
            threads=threads,
            include_technical=include_technical,
            verify_gzip=verify_gzip,
        )
        # Clean up any leftover ENA partial dir now that this run succeeded
        shutil.rmtree(outdir / ".tmp" / run.run_accession, ignore_errors=True)
        return files_info
    finally:
        shutil.rmtree(run_tmp, ignore_errors=True)


def _locate_prefetched_sra(run_tmp: Path, run_acc: str) -> Path:
    candidates = [
        run_tmp / run_acc / f"{run_acc}.sra",
        run_tmp / run_acc / f"{run_acc}.sralite",
        run_tmp / f"{run_acc}.sra",
        run_tmp / f"{run_acc}.sralite",
    ]
    for cand in candidates:
        if cand.is_file():
            return cand
    for found in sorted(run_tmp.rglob("*.sra*")):
        if found.is_file() and not found.name.endswith((".lock", ".tmp", ".prf")):
            return found
    raise FileNotFoundError(
        f"prefetch finished for {run_acc} but no .sra/.sralite file was found under {run_tmp}"
    )


def fetch_via_ncbi_prefetch(
    run: RunRecord,
    *,
    outdir: Path,
    threads: int,
    include_technical: bool,
    verify_gzip: bool,
) -> list[dict[str, Any]]:
    prefetch_bin = shutil.which("prefetch")
    if not prefetch_bin:
        raise FileNotFoundError(
            "prefetch binary not found on PATH (required for ncbi_prefetch mirror)"
        )
    if not shutil.which("fasterq-dump"):
        raise FileNotFoundError(
            "fasterq-dump binary not found on PATH (required for aws_s3 / ncbi_prefetch conversion)"
        )

    run_tmp = outdir / ".tmp" / f"{run.run_accession}_ncbi_prefetch"
    run_tmp.mkdir(parents=True, exist_ok=True)
    try:
        cmd = [
            prefetch_bin,
            "--max-size",
            "u",
            "--resume",
            "yes",
            "--output-directory",
            str(run_tmp),
            run.run_accession,
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if proc.returncode != 0:
            raise RuntimeError(
                f"prefetch failed for {run.run_accession} (exit {proc.returncode}): "
                f"{(proc.stderr or proc.stdout).strip()}"
            )
        sra_path = _locate_prefetched_sra(run_tmp, run.run_accession)
        files_info = convert_sra_to_fastq_gz(
            sra_path,
            run_tmp=run_tmp,
            outdir=outdir,
            threads=threads,
            include_technical=include_technical,
            verify_gzip=verify_gzip,
        )
        shutil.rmtree(outdir / ".tmp" / run.run_accession, ignore_errors=True)
        return files_info
    finally:
        shutil.rmtree(run_tmp, ignore_errors=True)


def process_single_run(
    run: RunRecord,
    *,
    outdir: Path,
    existing_dir: Path | None,
    mirrors: list[str],
    aws_s3_base: str,
    threads: int,
    include_technical: bool,
    verify_gzip: bool,
    max_retries: int,
    retry_base_delay: float,
    timeout: float,
) -> dict[str, Any]:
    t0 = time.monotonic()
    mirror_attempts: list[dict[str, Any]] = []

    with run_file_lock(outdir / ".locks", run.run_accession):
        reused = find_reusable_files(
            run,
            outdir=outdir,
            existing_dir=existing_dir,
            verify_gzip=verify_gzip,
        )
        if reused is not None:
            source_label, files_info = reused
            total_bytes = sum(int(f["bytes"]) for f in files_info)
            return {
                "run_accession": run.run_accession,
                "experiment_accession": run.experiment_accession,
                "study_accession": run.study_accession,
                "sample_accession": run.sample_accession,
                "sample_name": run.sample_name or run.run_accession,
                "library_layout": run.library_layout,
                "library_strategy": run.library_strategy,
                "instrument_platform": run.instrument_platform,
                "status": "reused",
                "source_used": source_label,
                "fastq_files": [f["name"] for f in files_info],
                "files": files_info,
                "total_bytes": total_bytes,
                "mirror_attempts": mirror_attempts,
                "duration_s": round(time.monotonic() - t0, 3),
                "error": None,
            }

        last_error: str | None = None
        for mirror in mirrors:
            m_t0 = time.monotonic()
            try:
                if mirror == "ena_https":
                    files_info = fetch_via_ena_https(
                        run,
                        outdir=outdir,
                        verify_gzip=verify_gzip,
                        max_retries=max_retries,
                        retry_base_delay=retry_base_delay,
                        timeout=timeout,
                    )
                elif mirror == "aws_s3":
                    files_info = fetch_via_aws_s3(
                        run,
                        outdir=outdir,
                        aws_s3_base=aws_s3_base,
                        threads=threads,
                        include_technical=include_technical,
                        verify_gzip=verify_gzip,
                        max_retries=max_retries,
                        retry_base_delay=retry_base_delay,
                        timeout=timeout,
                    )
                elif mirror == "ncbi_prefetch":
                    files_info = fetch_via_ncbi_prefetch(
                        run,
                        outdir=outdir,
                        threads=threads,
                        include_technical=include_technical,
                        verify_gzip=verify_gzip,
                    )
                else:
                    raise ValueError(f"Unknown mirror source: {mirror}")

                mirror_attempts.append(
                    {
                        "source": mirror,
                        "status": "succeeded",
                        "error": None,
                        "duration_s": round(time.monotonic() - m_t0, 3),
                    }
                )
                total_bytes = sum(int(f["bytes"]) for f in files_info)
                return {
                    "run_accession": run.run_accession,
                    "experiment_accession": run.experiment_accession,
                    "study_accession": run.study_accession,
                    "sample_accession": run.sample_accession,
                    "sample_name": run.sample_name or run.run_accession,
                    "library_layout": run.library_layout,
                    "library_strategy": run.library_strategy,
                    "instrument_platform": run.instrument_platform,
                    "status": "succeeded",
                    "source_used": mirror,
                    "fastq_files": [f["name"] for f in files_info],
                    "files": files_info,
                    "total_bytes": total_bytes,
                    "mirror_attempts": mirror_attempts,
                    "duration_s": round(time.monotonic() - t0, 3),
                    "error": None,
                }
            except Exception as exc:
                err_msg = f"{type(exc).__name__}: {exc}"
                last_error = err_msg
                mirror_attempts.append(
                    {
                        "source": mirror,
                        "status": "failed",
                        "error": err_msg,
                        "duration_s": round(time.monotonic() - m_t0, 3),
                    }
                )

        return {
            "run_accession": run.run_accession,
            "experiment_accession": run.experiment_accession,
            "study_accession": run.study_accession,
            "sample_accession": run.sample_accession,
            "sample_name": run.sample_name or run.run_accession,
            "library_layout": run.library_layout,
            "library_strategy": run.library_strategy,
            "instrument_platform": run.instrument_platform,
            "status": "failed",
            "source_used": None,
            "fastq_files": [],
            "files": [],
            "total_bytes": 0,
            "mirror_attempts": mirror_attempts,
            "duration_s": round(time.monotonic() - t0, 3),
            "error": last_error or "All configured mirrors failed",
        }


def _peek_first_fastq_read_length(path: Path) -> int | None:
    """Inspect the sequence length of the first FASTQ record in O(1) without reading the file."""
    try:
        with gzip.open(path, "rt", encoding="ascii", errors="replace") as fh:
            header = fh.readline()
            if not header.startswith("@"):
                return None
            seq = fh.readline().strip()
            return len(seq) if seq else None
    except Exception:
        return None


def pair_fastq_for_samplesheet(
    fastq_files: list[str], outdir: Path | None = None
) -> tuple[str, str]:
    ordered = sort_fastq_names(fastq_files)
    if not ordered:
        return "", ""
    if len(ordered) == 1:
        return ordered[0], ""
    if len(ordered) == 2:
        r1 = next(
            (f for f in ordered if re.search(r"(?:_1|_R1)(?:_\d+)?\.f(?:ast)?q\.gz$", f, re.I)),
            ordered[0],
        )
        r2 = next((f for f in ordered if f != r1), ordered[1])
        return r1, r2
    # 3+ files (e.g. 10x single-cell/spatial: I1 8-10bp + R1 26-28bp + R2 90-150bp):
    # Skip short sample-index FASTQ (<= 14 bp) when selecting canonical (fastq_1, fastq_2)
    # so downstream pipelines like nf-core/scrnaseq align R1+R2 instead of I1+R1.
    if outdir is not None:
        non_index = [
            f
            for f in ordered
            if (rlen := _peek_first_fastq_read_length(outdir / f)) is None or rlen > 14
        ]
        if len(non_index) >= 2:
            return non_index[0], non_index[1]
    return ordered[0], ordered[1]


def _atomic_write_text(target: Path, content: str) -> None:
    """Write text atomically via a sibling temporary file so existing publishDir symlinks
    in outdir are replaced rather than mutating cached Nextflow work/ files."""
    tmp_path = target.with_name(f".{target.name}.{os.getpid()}.tmp")
    tmp_path.write_text(content, encoding="utf-8")
    if target.is_symlink():
        target.unlink()
    os.replace(tmp_path, target)


def build_samplesheet_rows(
    results: list[dict[str, Any]],
    *,
    outdir: Path,
    target_pipeline: str = "generic",
    strandedness: str = "auto",
    sample_id_by: str = "sample",
    path_mode: str = "absolute",
    samplesheet_fastq_dir: str | None = None,
) -> tuple[list[str], list[dict[str, Any]], dict[str, str]]:
    """Build downstream nf-core schema-compliant and runtime-validated samplesheet rows."""
    pipeline = normalize_target_pipeline(target_pipeline)
    base_dir = Path(samplesheet_fastq_dir) if samplesheet_fastq_dir else outdir

    def _fmt_path(fname: str) -> str:
        if not fname:
            return ""
        if path_mode == "basename":
            return fname
        full = str(base_dir / fname)
        if re.search(r"\s", full):
            print(
                f"[warn] Output path contains whitespace ({full!r}), which nf-core schema_input.json "
                "patterns forbid; consider using a whitespace-free --outdir.",
                file=sys.stderr,
            )
        return full

    def _clean_sid(raw_id: str, fallback: str) -> str:
        if pipeline == "ampliseq":
            return sanitize_ampliseq_sample_id(raw_id, fallback)
        return sanitize_identifier(raw_id, fallback)

    valid_runs = [
        res
        for res in results
        if res.get("status") in ("succeeded", "reused") and res.get("fastq_files")
    ]

    # Pre-pair FASTQs and inspect layouts/platforms across runs
    paired_fastqs: list[tuple[str, str]] = [
        pair_fastq_for_samplesheet(res["fastq_files"], outdir=outdir)
        for res in valid_runs
    ]
    raw_sample_ids: list[str] = [
        _clean_sid(
            resolve_sample_id(res, sample_id_by),
            str(res.get("run_accession") or "S1"),
        )
        for res in valid_runs
    ]

    # Pre-normalize taxprofiler platform and effective fastq_2 (ONT/PacBio require fastq_2 == "")
    tp_norms: list[tuple[str, str]] = []
    tp_platforms_by_sid: dict[str, set[str]] = {}
    tp_endedness_by_sid_plat: dict[tuple[str, str], set[bool]] = {}
    if pipeline == "taxprofiler":
        for res, sid, (_fq1, fq2) in zip(valid_runs, raw_sample_ids, paired_fastqs):
            plat = normalize_taxprofiler_platform(str(res.get("instrument_platform") or ""))
            eff_fq2 = "" if plat in ("OXFORD_NANOPORE", "PACBIO_SMRT") else fq2
            tp_norms.append((plat, eff_fq2))
            tp_platforms_by_sid.setdefault(sid, set()).add(plat)
            # Match taxprofiler Groovy single_end rule:
            # single_end = (fastq_1 && !fastq_2 && instrument_platform not in ['OXFORD_NANOPORE', 'PACBIO_SMRT'])
            is_se = bool(not eff_fq2 and plat not in ("OXFORD_NANOPORE", "PACBIO_SMRT"))
            tp_endedness_by_sid_plat.setdefault((sid, plat), set()).add(is_se)

    # Detect samples that mix single-end and paired-end runs (rejected at runtime by
    # nf-core/rnaseq, scrnaseq, atacseq, chipseq, ampliseq, and rnafusion)
    layouts_by_sid: dict[str, set[bool]] = {}
    for sid, (_fq1, fq2) in zip(raw_sample_ids, paired_fastqs):
        layouts_by_sid.setdefault(sid, set()).add(bool(fq2))

    # For nf-core/mag, detect studies that span >1 platform/modality so binning_map_mode='group'
    # never crashes with "Multiple short- or long read sequencing platforms found for group"
    mag_platforms_by_study: dict[str, set[tuple[bool, str]]] = {}
    if pipeline == "mag":
        for res in valid_runs:
            study_id = sanitize_identifier(str(res.get("study_accession") or ""), "0")
            plat_key = normalize_mag_platform(str(res.get("instrument_platform") or ""))
            mag_platforms_by_study.setdefault(study_id, set()).add(plat_key)

    if pipeline == "crisprseq":
        cohort_endedness = {bool(fq2) for _fq1, fq2 in paired_fastqs}
        if len(cohort_endedness) > 1:
            print(
                "[warn] Cohort mixes single-end and paired-end runs across samples; "
                "nf-core/crisprseq screening mode rejects mixed SE/PE samplesheets.",
                file=sys.stderr,
            )

    # Apply mixed-endedness / multi-platform disambiguation before uniqueness counting
    layout_adjusted_sids: list[str] = []
    enforces_uniform_endedness = pipeline in (
        "rnaseq",
        "scrnaseq",
        "atacseq",
        "chipseq",
        "ampliseq",
        "rnafusion",
        "raredisease",
        "airrflow",
        "crisprseq",
    )
    for idx, (res, sid, (_fq1, fq2)) in enumerate(
        zip(valid_runs, raw_sample_ids, paired_fastqs)
    ):
        run_acc = sanitize_identifier(str(res.get("run_accession") or ""), "RUN1")
        if pipeline == "taxprofiler":
            tp_plat, tp_fq2 = tp_norms[idx]
            multi_plat = len(tp_platforms_by_sid.get(sid, set())) > 1
            mixed_end = len(tp_endedness_by_sid_plat.get((sid, tp_plat), set())) > 1
            if multi_plat or mixed_end:
                parts = [sid]
                if multi_plat:
                    parts.append(tp_plat)
                if mixed_end:
                    parts.append("PE" if tp_fq2 else "SE")
                new_sid = _clean_sid("_".join(parts), run_acc)
                print(
                    f"[warn] Sample {sid!r} spans multiple platforms or endedness; "
                    f"disambiguating {run_acc} as {new_sid!r} for nf-core/taxprofiler.",
                    file=sys.stderr,
                )
                layout_adjusted_sids.append(new_sid)
            else:
                layout_adjusted_sids.append(sid)
        elif enforces_uniform_endedness and len(layouts_by_sid.get(sid, set())) > 1:
            suffix = "PE" if fq2 else "SE"
            new_sid = _clean_sid(f"{sid}_{suffix}", run_acc)
            print(
                f"[warn] Sample {sid!r} mixes single-end and paired-end runs; "
                f"disambiguating {run_acc} as {new_sid!r} for nf-core/{pipeline}.",
                file=sys.stderr,
            )
            layout_adjusted_sids.append(new_sid)
        else:
            layout_adjusted_sids.append(sid)

    counts: dict[str, int] = {}
    for sid in layout_adjusted_sids:
        counts[sid] = counts.get(sid, 0) + 1

    # Pipelines whose schema_input.json enforces uniqueEntries: ["sample"]
    requires_unique_sample = pipeline in ("ampliseq", "rnafusion")

    if pipeline == "rnaseq":
        columns = ["sample", "fastq_1", "fastq_2", "strandedness"]
        eff_strand = "auto" if strandedness == "unknown" else strandedness
    elif pipeline == "rnafusion":
        columns = ["sample", "fastq_1", "fastq_2", "strandedness"]
        eff_strand = "unknown" if strandedness == "auto" else strandedness
    elif pipeline == "sarek":
        columns = ["patient", "sample", "lane", "fastq_1", "fastq_2"]
        eff_strand = strandedness
    elif pipeline == "atacseq":
        columns = ["sample", "fastq_1", "fastq_2", "replicate"]
        eff_strand = strandedness
    elif pipeline == "chipseq":
        # nf-core/chipseq bin/check_samplesheet.py requires all 7 header columns even without control/antibody
        columns = [
            "sample",
            "fastq_1",
            "fastq_2",
            "replicate",
            "antibody",
            "control",
            "control_replicate",
        ]
        eff_strand = strandedness
    elif pipeline == "ampliseq":
        columns = ["sample", "fastq_1", "fastq_2", "run"]
        eff_strand = strandedness
    elif pipeline == "mag":
        columns = [
            "sample",
            "run",
            "group",
            "short_reads_1",
            "short_reads_2",
            "short_reads_platform",
            "long_reads",
            "long_reads_platform",
        ]
        eff_strand = strandedness
    elif pipeline == "taxprofiler":
        columns = [
            "sample",
            "run_accession",
            "instrument_platform",
            "fastq_1",
            "fastq_2",
            "fasta",
        ]
        eff_strand = strandedness
    elif pipeline == "raredisease":
        columns = [
            "sample",
            "lane",
            "fastq_1",
            "fastq_2",
            "sex",
            "phenotype",
            "paternal_id",
            "maternal_id",
            "case_id",
        ]
        eff_strand = strandedness
    elif pipeline == "airrflow":
        columns = [
            "sample_id",
            "subject_id",
            "species",
            "pcr_target_locus",
            "tissue",
            "sex",
            "age",
            "biomaterial_provider",
            "single_cell",
            "filename_R1",
            "filename_R2",
        ]
        eff_strand = strandedness
    elif pipeline == "crisprseq":
        columns = ["sample", "fastq_1", "fastq_2", "condition"]
        eff_strand = strandedness
    else:  # generic, scrnaseq, methylseq
        columns = ["sample", "fastq_1", "fastq_2"]
        eff_strand = strandedness

    rows: list[dict[str, Any]] = []
    sample_by_run: dict[str, str] = {}
    used_sids: set[str] = set()
    sarek_patient_by_sid: dict[str, str] = {}
    first_study = next(
        (
            str(r.get("study_accession") or "").strip()
            for r in valid_runs
            if str(r.get("study_accession") or "").strip()
        ),
        "",
    )
    raredisease_case_id = sanitize_identifier(first_study, "case_1")

    for res, base_sid, (fq1_raw, fq2_raw) in zip(
        valid_runs, layout_adjusted_sids, paired_fastqs
    ):
        run_acc = sanitize_identifier(str(res.get("run_accession") or ""), "RUN1")
        sid = base_sid
        if requires_unique_sample and (counts.get(base_sid, 0) > 1 or sid in used_sids):
            sid = _clean_sid(f"{base_sid}_{run_acc}", run_acc)
            dedup_idx = 2
            orig_sid = sid
            while sid in used_sids:
                sid = _clean_sid(f"{orig_sid}_{dedup_idx}", run_acc)
                dedup_idx += 1
        used_sids.add(sid)

        fq1 = _fmt_path(fq1_raw)
        fq2 = _fmt_path(fq2_raw)

        if pipeline in ("scrnaseq", "rnafusion", "sarek", "raredisease", "airrflow") and not fq2:
            print(
                f"[warn] Run {run_acc} is single-end (missing fastq_2), which "
                f"nf-core/{pipeline} requires for paired-end FASTQ mapping.",
                file=sys.stderr,
            )

        if pipeline in ("rnaseq", "rnafusion"):
            rows.append(
                {
                    "sample": sid,
                    "fastq_1": fq1,
                    "fastq_2": fq2,
                    "strandedness": eff_strand,
                }
            )
        elif pipeline == "sarek":
            patient_raw = str(res.get("sample_accession") or "").strip() or sid
            patient_id = sanitize_identifier(patient_raw, sid)
            # sarek SAMPLESHEET_TO_CHANNEL halts if one sample ID maps to >1 patient ID
            if sid in sarek_patient_by_sid and sarek_patient_by_sid[sid] != patient_id:
                sid = sanitize_identifier(f"{sid}_{patient_id}", run_acc)
            sarek_patient_by_sid[sid] = patient_id
            rows.append(
                {
                    "patient": patient_id,
                    "sample": sid,
                    "lane": run_acc,
                    "fastq_1": fq1,
                    "fastq_2": fq2,
                }
            )
        elif pipeline == "atacseq":
            rows.append(
                {
                    "sample": sid,
                    "fastq_1": fq1,
                    "fastq_2": fq2,
                    "replicate": 1,
                }
            )
        elif pipeline == "chipseq":
            rows.append(
                {
                    "sample": sid,
                    "fastq_1": fq1,
                    "fastq_2": fq2,
                    "replicate": 1,
                    "antibody": "",
                    "control": "",
                    "control_replicate": "",
                }
            )
        elif pipeline == "ampliseq":
            rows.append(
                {
                    "sample": sid,
                    "fastq_1": fq1,
                    "fastq_2": fq2,
                    "run": "1",
                }
            )
        elif pipeline == "mag":
            is_long, mag_plat = normalize_mag_platform(str(res.get("instrument_platform") or ""))
            study_id = sanitize_identifier(str(res.get("study_accession") or ""), "0")
            if len(mag_platforms_by_study.get(study_id, set())) > 1:
                group_id = sanitize_identifier(f"{study_id}_{mag_plat}", study_id)
            else:
                group_id = study_id
            rows.append(
                {
                    "sample": sid,
                    "run": run_acc,
                    "group": group_id,
                    "short_reads_1": "" if is_long else fq1,
                    "short_reads_2": "" if is_long else fq2,
                    "short_reads_platform": "" if is_long else mag_plat,
                    "long_reads": fq1 if is_long else "",
                    "long_reads_platform": mag_plat if is_long else "",
                }
            )
        elif pipeline == "taxprofiler":
            plat = normalize_taxprofiler_platform(str(res.get("instrument_platform") or ""))
            # nf-core/taxprofiler halts if fastq_2 is non-empty for OXFORD_NANOPORE or PACBIO_SMRT
            tp_fq2 = "" if plat in ("OXFORD_NANOPORE", "PACBIO_SMRT") else fq2
            rows.append(
                {
                    "sample": sid,
                    "run_accession": run_acc,
                    "instrument_platform": plat,
                    "fastq_1": fq1,
                    "fastq_2": tp_fq2,
                    "fasta": "",
                }
            )
        elif pipeline == "raredisease":
            rows.append(
                {
                    "sample": sid,
                    "lane": run_acc,
                    "fastq_1": fq1,
                    "fastq_2": fq2,
                    "sex": 0,
                    "phenotype": 0,
                    "paternal_id": "",
                    "maternal_id": "",
                    "case_id": raredisease_case_id,
                }
            )
        elif pipeline == "airrflow":
            subject_raw = str(res.get("sample_accession") or "").strip() or sid
            rows.append(
                {
                    "sample_id": sid,
                    "subject_id": sanitize_identifier(subject_raw, sid),
                    "species": "human",
                    "pcr_target_locus": "TR",
                    "tissue": "NA",
                    "sex": "NA",
                    "age": "NA",
                    "biomaterial_provider": "SRA",
                    "single_cell": "FALSE",
                    "filename_R1": fq1,
                    "filename_R2": fq2,
                }
            )
        elif pipeline == "crisprseq":
            rows.append(
                {
                    "sample": sid,
                    "fastq_1": fq1,
                    "fastq_2": fq2,
                    "condition": sid,
                }
            )
        else:
            rows.append(
                {
                    "sample": sid,
                    "fastq_1": fq1,
                    "fastq_2": fq2,
                }
            )

        sample_by_run[str(res.get("run_accession") or run_acc)] = sid

    return columns, rows, sample_by_run


def write_outputs(
    outdir: Path,
    results: list[dict[str, Any]],
    *,
    source_priority: str,
    max_concurrent: int,
    threads: int,
    include_technical: bool,
    verify_gzip: bool,
    target_pipeline: str = "generic",
    strandedness: str = "auto",
    sample_id_by: str = "sample",
    path_mode: str = "absolute",
    samplesheet_fastq_dir: str | None = None,
) -> dict[str, Any]:
    import io

    norm_pipeline = normalize_target_pipeline(target_pipeline)
    ss_columns, ss_rows, sample_by_run = build_samplesheet_rows(
        results,
        outdir=outdir,
        target_pipeline=norm_pipeline,
        strandedness=strandedness,
        sample_id_by=sample_id_by,
        path_mode=path_mode,
        samplesheet_fastq_dir=samplesheet_fastq_dir,
    )

    ss_buf = io.StringIO()
    ss_writer = csv.DictWriter(ss_buf, fieldnames=ss_columns, lineterminator="\n")
    ss_writer.writeheader()
    for row in ss_rows:
        ss_writer.writerow(row)
    _atomic_write_text(outdir / "samplesheet.csv", ss_buf.getvalue())

    samplesheet_tsv_name: str | None = None
    if norm_pipeline == "airrflow":
        tsv_buf = io.StringIO()
        tsv_writer = csv.DictWriter(
            tsv_buf, fieldnames=ss_columns, delimiter="\t", lineterminator="\n"
        )
        tsv_writer.writeheader()
        for row in ss_rows:
            tsv_writer.writerow(row)
        _atomic_write_text(outdir / "samplesheet.tsv", tsv_buf.getvalue())
        samplesheet_tsv_name = "samplesheet.tsv"

    meta_columns = [
        "run_accession",
        "experiment_accession",
        "study_accession",
        "sample_accession",
        "sample_name",
        "samplesheet_sample",
        "library_layout",
        "library_strategy",
        "instrument_platform",
        "source_used",
        "status",
        "fastq_files",
        "total_bytes",
    ]
    meta_buf = io.StringIO()
    meta_writer = csv.DictWriter(
        meta_buf, fieldnames=meta_columns, delimiter="\t", lineterminator="\n"
    )
    meta_writer.writeheader()
    for res in results:
        r_acc = str(res.get("run_accession") or "")
        meta_writer.writerow(
            {
                "run_accession": r_acc,
                "experiment_accession": res.get("experiment_accession", ""),
                "study_accession": res.get("study_accession", ""),
                "sample_accession": res.get("sample_accession", ""),
                "sample_name": res.get("sample_name", r_acc),
                "samplesheet_sample": sample_by_run.get(r_acc, ""),
                "library_layout": res.get("library_layout", ""),
                "library_strategy": res.get("library_strategy", ""),
                "instrument_platform": res.get("instrument_platform", ""),
                "source_used": res.get("source_used") or "",
                "status": res.get("status", ""),
                "fastq_files": ";".join(res.get("fastq_files") or []),
                "total_bytes": res.get("total_bytes", 0),
            }
        )
    _atomic_write_text(outdir / "run_metadata.tsv", meta_buf.getvalue())

    succeeded_count = sum(1 for r in results if r["status"] == "succeeded")
    reused_count = sum(1 for r in results if r["status"] == "reused")
    failed_count = sum(1 for r in results if r["status"] == "failed")

    manifest = {
        "schema_version": 1,
        "source_priority": source_priority,
        "max_concurrent": max_concurrent,
        "threads": threads,
        "include_technical": include_technical,
        "verify_gzip": verify_gzip,
        "target_pipeline": norm_pipeline,
        "strandedness": strandedness,
        "sample_id_by": sample_id_by,
        "path_mode": path_mode,
        "samplesheet_columns": ss_columns,
        "samplesheet_file": samplesheet_tsv_name or "samplesheet.csv",
        "succeeded": succeeded_count,
        "reused": reused_count,
        "failed": failed_count,
        "runs": results,
    }
    _atomic_write_text(
        outdir / "download_manifest.json", json.dumps(manifest, indent=2) + "\n"
    )
    return manifest


def build_arg_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Resumable multi-mirror SRA / ENA / GEO FASTQ bulk downloader."
    )
    parser.add_argument(
        "--accessions",
        default="",
        help="Comma/semicolon/whitespace-separated GEO/SRA/ENA accessions.",
    )
    parser.add_argument(
        "--accessions_file",
        default=None,
        help="Path to txt/csv/tsv file containing accessions.",
    )
    parser.add_argument(
        "--outdir",
        required=True,
        help="Output directory for FASTQ.gz files, samplesheet.csv, run_metadata.tsv, and download_manifest.json.",
    )
    parser.add_argument(
        "--source_priority",
        default="ena_first",
        choices=list(SOURCE_PRIORITY_MAP.keys()),
        help="Mirror failover priority.",
    )
    parser.add_argument(
        "--max_concurrent",
        type=int,
        default=2,
        help="Maximum concurrent run downloads (clamped to 1..4).",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=4,
        help="Threads for fasterq-dump and pigz (clamped >= 1).",
    )
    parser.add_argument(
        "--include_technical",
        type=parse_bool,
        default=True,
        help="Pass --include-technical to fasterq-dump (essential for 10x single-cell/spatial reads).",
    )
    parser.add_argument(
        "--verify_gzip",
        type=parse_bool,
        default=True,
        help="Perform streaming gzip CRC/ISIZE integrity verification before atomic publish.",
    )
    parser.add_argument(
        "--max_retries",
        type=int,
        default=5,
        help="Maximum retry attempts per file/request with jittered exponential backoff.",
    )
    parser.add_argument(
        "--existing_dir",
        default=None,
        help="Optional directory of already-downloaded verified *.fastq.gz files to reuse idempotently.",
    )
    parser.add_argument(
        "--target_pipeline",
        default="generic",
        choices=list(TARGET_PIPELINES),
        help="Downstream nf-core pipeline schema to format samplesheet.csv for.",
    )
    parser.add_argument(
        "--strandedness",
        default="auto",
        choices=list(STRANDEDNESS_CHOICES),
        help="Strandedness value written when --target_pipeline is rnaseq or rnafusion.",
    )
    parser.add_argument(
        "--sample_id_by",
        default="sample",
        choices=list(SAMPLE_ID_BY_CHOICES),
        help="Metadata level used for the samplesheet sample column (merges multi-run technical replicates when set to sample or experiment).",
    )
    parser.add_argument(
        "--path_mode",
        default="absolute",
        choices=list(PATH_MODE_CHOICES),
        help="Write resolved full file paths (absolute) or bare filenames (basename) in samplesheet.csv.",
    )
    parser.add_argument(
        "--samplesheet_fastq_dir",
        default=None,
        help="Optional published directory prefix used for FASTQ paths in samplesheet.csv when running inside a staging work directory.",
    )
    parser.add_argument(
        "--ena_api_base",
        default=DEFAULT_ENA_API_BASE,
        help="Base URL for ENA Portal API (overridable for hermetic tests).",
    )
    parser.add_argument(
        "--ncbi_eutils_base",
        default=DEFAULT_NCBI_EUTILS_BASE,
        help="Base URL for NCBI E-utilities (overridable for hermetic tests).",
    )
    parser.add_argument(
        "--aws_s3_base",
        default=DEFAULT_AWS_S3_BASE,
        help="Base URL for AWS S3 SRA Open Data Program mirror (overridable for hermetic tests).",
    )
    parser.add_argument(
        "--retry_base_delay",
        type=float,
        default=1.0,
        help="Base delay in seconds for jittered exponential backoff.",
    )
    parser.add_argument(
        "--timeout",
        type=float,
        default=60.0,
        help="Network read/connect timeout in seconds.",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_arg_parser()
    args = parser.parse_args(argv)

    max_concurrent = clamp_max_concurrent(args.max_concurrent)
    threads = clamp_threads(args.threads)
    max_retries = max(1, int(args.max_retries))
    retry_base_delay = max(0.0, float(args.retry_base_delay))
    timeout = max(1.0, float(args.timeout))
    target_pipeline = normalize_target_pipeline(args.target_pipeline)

    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    existing_dir = Path(args.existing_dir).resolve() if args.existing_dir else None

    accessions = parse_accessions(args.accessions, args.accessions_file)
    runs = resolve_all_runs(
        accessions,
        ena_api_base=args.ena_api_base,
        ncbi_eutils_base=args.ncbi_eutils_base,
        max_retries=max_retries,
        retry_base_delay=retry_base_delay,
        timeout=timeout,
    )

    mirrors = SOURCE_PRIORITY_MAP[args.source_priority]
    results_by_idx: dict[int, dict[str, Any]] = {}

    with concurrent.futures.ThreadPoolExecutor(max_workers=max_concurrent) as pool:
        future_map = {
            pool.submit(
                process_single_run,
                run,
                outdir=outdir,
                existing_dir=existing_dir,
                mirrors=mirrors,
                aws_s3_base=args.aws_s3_base,
                threads=threads,
                include_technical=args.include_technical,
                verify_gzip=args.verify_gzip,
                max_retries=max_retries,
                retry_base_delay=retry_base_delay,
                timeout=timeout,
            ): idx
            for idx, run in enumerate(runs)
        }
        for fut in concurrent.futures.as_completed(future_map):
            idx = future_map[fut]
            results_by_idx[idx] = fut.result()

    ordered_results = [results_by_idx[i] for i in range(len(runs))]
    manifest = write_outputs(
        outdir,
        ordered_results,
        source_priority=args.source_priority,
        max_concurrent=max_concurrent,
        threads=threads,
        include_technical=args.include_technical,
        verify_gzip=args.verify_gzip,
        target_pipeline=target_pipeline,
        strandedness=args.strandedness,
        sample_id_by=args.sample_id_by,
        path_mode=args.path_mode,
        samplesheet_fastq_dir=args.samplesheet_fastq_dir,
    )

    # Clean up empty .tmp / .locks directories without unlinking active lockfiles
    if manifest["failed"] == 0:
        tmp_dir = outdir / ".tmp"
        if tmp_dir.is_dir():
            with contextlib.suppress(OSError):
                if not any(tmp_dir.iterdir()):
                    tmp_dir.rmdir()
        locks_dir = outdir / ".locks"
        if locks_dir.is_dir():
            with contextlib.suppress(OSError):
                locks_dir.rmdir()
        return 0

    failed_runs = [r["run_accession"] for r in ordered_results if r["status"] == "failed"]
    print(
        f"[error] {manifest['failed']} run(s) failed: {', '.join(failed_runs)}. "
        f"See {outdir / 'download_manifest.json'} for mirror attempt details.",
        file=sys.stderr,
    )
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
