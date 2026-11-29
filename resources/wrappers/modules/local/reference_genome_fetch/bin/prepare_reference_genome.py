#!/usr/bin/env python3
"""Unified Reference Genome & Annotation fetcher and normalizer for Phi.

Supports:
  1. Tier-1 / Tier-2 GENCODE primary assembly presets:
     - hg38 (GENCODE v47, GRCh38.p14, aligns with ENCODE v2 hg38 blacklist)
     - mm10 (GENCODE M25, GRCm38.p6, aligns with ENCODE v2 mm10 blacklist)
     - mm39 (GENCODE M36, GRCm39)
     - hg19 (GENCODE v19, GRCh37.p13)
  2. NCBI Datasets v2 resolution and download for all other organisms by
     RefSeq/GenBank accession (GCF_*/GCA_*), scientific name, or TaxID, as well
     as offline NCBI Datasets .zip archives (--local_archive).

Emits harmonized outputs in --outdir:
  - genome.fa
  - genome.fa.fai
  - chrom.sizes
  - chrom_alias.tsv
  - reference_manifest.json
  - genes.gtf (when annotation exists; synthesized from GFF3 if needed)
  - genes.gff3 (when GFF3 exists in an NCBI archive)
  - tx2gene.tsv (when annotation exists)
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import re
import sys
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any


USER_AGENT = "phi-reference-genome-fetch/1.0"
CHUNK_SIZE = 1024 * 1024  # 1 MiB
FASTA_WRAP = 60

NCBI_ALT_PATCH_ROLES = {"alt-scaffold", "fix-patch", "novel-patch"}

GENCODE_PRESETS: dict[str, dict[str, Any]] = {
    "hg38": {
        "species": "Homo sapiens",
        "tax_id": 9606,
        "assembly": "GRCh38.p14",
        "release": "GENCODE v47",
        "assembly_accession": "GCF_000001405.40",
        "base_url": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47",
        "fasta_file": "GRCh38.primary_assembly.genome.fa.gz",
        "gtf_file": "gencode.v47.primary_assembly.annotation.gtf.gz",
        "md5_file": "MD5SUMS",
        "phi_bundled_blacklist": "hg38",
        "default_mito_prefix": "MT-",
    },
    "mm10": {
        "species": "Mus musculus",
        "tax_id": 10090,
        "assembly": "GRCm38.p6",
        "release": "GENCODE M25",
        "assembly_accession": "GCF_000001635.26",
        "base_url": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25",
        "fasta_file": "GRCm38.primary_assembly.genome.fa.gz",
        "gtf_file": "gencode.vM25.primary_assembly.annotation.gtf.gz",
        "md5_file": "MD5SUMS",
        "phi_bundled_blacklist": "mm10",
        "default_mito_prefix": "mt-",
    },
    "mm39": {
        "species": "Mus musculus",
        "tax_id": 10090,
        "assembly": "GRCm39",
        "release": "GENCODE M36",
        "assembly_accession": "GCF_000001635.27",
        "base_url": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M36",
        "fasta_file": "GRCm39.primary_assembly.genome.fa.gz",
        "gtf_file": "gencode.vM36.primary_assembly.annotation.gtf.gz",
        "md5_file": "MD5SUMS",
        "phi_bundled_blacklist": None,
        "default_mito_prefix": "mt-",
    },
    "hg19": {
        "species": "Homo sapiens",
        "tax_id": 9606,
        "assembly": "GRCh37.p13",
        "release": "GENCODE v19",
        "assembly_accession": "GCF_000001405.25",
        "base_url": "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_19",
        "fasta_file": "GRCh37.p13.genome.fa.gz",
        "gtf_file": "gencode.v19.annotation.gtf.gz",
        "md5_file": "MD5SUMS",
        "phi_bundled_blacklist": None,
        "default_mito_prefix": "MT-",
    },
}

_ENSEMBL_CHR_RE = re.compile(r"^chr([0-9]+|X|Y|W|Z)$")
_ACCESSION_RE = re.compile(r"^GC[FA]_\d+\.\d+$")
_GTF_ATTR_RE = re.compile(r'([A-Za-z0-9_.-]+)\s+"([^"]*)"')
_TX_LIKE_TYPES = {"exon", "CDS", "UTR", "transcript", "start_codon", "stop_codon", "Selenocysteine"}
_GFF_TX_TYPES = {
    "mRNA",
    "transcript",
    "lnc_RNA",
    "ncRNA",
    "tRNA",
    "rRNA",
    "snRNA",
    "snoRNA",
    "miRNA",
    "V_gene_segment",
    "C_gene_segment",
    "J_gene_segment",
    "D_gene_segment",
    "primary_transcript",
}


def log(msg: str) -> None:
    print(f"[reference_genome_fetch] {msg}", file=sys.stderr)


def parse_bool_flag(val: Any) -> bool:
    if isinstance(val, bool):
        return val
    s = str(val).strip().lower()
    if s in {"1", "true", "yes", "y", "on"}:
        return True
    if s in {"0", "false", "no", "n", "off"}:
        return False
    raise ValueError(f"Invalid boolean flag value: {val!r}")


def _build_request(url: str, headers: dict[str, str] | None = None) -> urllib.request.Request:
    req_headers = {"User-Agent": USER_AGENT}
    if headers:
        req_headers.update(headers)
    return urllib.request.Request(url, headers=req_headers)


def download_stream(
    url: str,
    dest_path: Path,
    headers: dict[str, str] | None = None,
    retries: int = 3,
    timeout: int = 120,
) -> Path:
    """Download HTTP(S) or file:// URL to dest_path in 1 MiB chunks with retries."""
    dest_path.parent.mkdir(parents=True, exist_ok=True)
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            req = _build_request(url, headers=headers)
            with urllib.request.urlopen(req, timeout=timeout) as resp, open(dest_path, "wb") as out_fh:
                while True:
                    chunk = resp.read(CHUNK_SIZE)
                    if not chunk:
                        break
                    out_fh.write(chunk)
            return dest_path
        except urllib.error.HTTPError as err:
            last_err = err
            if err.code not in {429, 500, 502, 503, 504} or attempt == retries - 1:
                raise
        except (urllib.error.URLError, TimeoutError, OSError) as err:
            last_err = err
            if attempt == retries - 1:
                raise
        wait_s = min(16.0, 2.0 ** attempt)
        log(f"Transient download error for {url} ({last_err}); retrying in {wait_s:.0f}s...")
        time.sleep(wait_s)
    raise RuntimeError(f"Failed to download {url}: {last_err}")


def fetch_json(
    url: str,
    headers: dict[str, str] | None = None,
    retries: int = 3,
    timeout: int = 60,
) -> dict[str, Any]:
    """Fetch JSON from an HTTP(S) or file:// endpoint with retries on transient errors."""
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            req = _build_request(url, headers=headers)
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return json.loads(resp.read().decode("utf-8"))
        except urllib.error.HTTPError as err:
            last_err = err
            if err.code not in {429, 500, 502, 503, 504} or attempt == retries - 1:
                raise
        except (urllib.error.URLError, TimeoutError, OSError) as err:
            last_err = err
            if attempt == retries - 1:
                raise
        time.sleep(min(16.0, 2.0 ** attempt))
    raise RuntimeError(f"Failed to fetch JSON from {url}: {last_err}")


def compute_digest(file_path: Path, algorithm: str = "md5") -> str:
    h = hashlib.new(algorithm)
    with open(file_path, "rb") as fh:
        while True:
            chunk = fh.read(CHUNK_SIZE)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def verify_gencode_md5(md5sums_text: str, filename: str, file_path: Path) -> str:
    """Parse GENCODE MD5SUMS content and validate file_path MD5."""
    expected: str | None = None
    target_name = Path(filename).name
    for raw_line in md5sums_text.splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) < 2:
            continue
        digest, fname = parts[0].lower(), Path(parts[-1].lstrip("*")).name
        if fname == target_name:
            expected = digest
            break
    if expected is None:
        raise RuntimeError(f"MD5 entry for {target_name!r} not found in MD5SUMS")
    actual = compute_digest(file_path, "md5")
    if actual != expected:
        raise RuntimeError(
            f"GENCODE MD5 mismatch for {target_name}: expected {expected}, got {actual}"
        )
    return actual


def verify_ncbi_zip_md5(extract_dir: Path) -> dict[str, str]:
    """Verify extracted files against NCBI dataset md5sum.txt if present."""
    md5_path = extract_dir / "md5sum.txt"
    if not md5_path.is_file():
        return {}
    verified: dict[str, str] = {}
    for raw_line in md5_path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw_line.strip()
        if not line:
            continue
        parts = line.split(None, 1)
        if len(parts) != 2:
            continue
        expected_md5 = parts[0].lower()
        rel_path = parts[1].strip().lstrip("*").lstrip("./")
        candidate = extract_dir / rel_path
        if candidate.is_file():
            actual_md5 = compute_digest(candidate, "md5")
            if actual_md5 != expected_md5:
                raise RuntimeError(
                    f"NCBI archive MD5 mismatch for {rel_path}: expected {expected_md5}, got {actual_md5}"
                )
            verified[rel_path] = actual_md5
    return verified


def _refseq_category_rank(report: dict[str, Any]) -> int:
    cat = str(report.get("assembly_info", {}).get("refseq_category", "")).strip().lower()
    if cat == "reference genome":
        return 2
    if cat == "representative genome":
        return 1
    return 0


def _assembly_level_rank(report: dict[str, Any]) -> int:
    lvl = str(report.get("assembly_info", {}).get("assembly_level", "")).strip().lower()
    if lvl == "complete genome":
        return 4
    if lvl == "chromosome":
        return 3
    if lvl == "scaffold":
        return 2
    if lvl == "contig":
        return 1
    return 0


def select_best_ncbi_assembly(
    reports: list[dict[str, Any]],
    assembly_source: str = "refseq_preferred",
) -> dict[str, Any]:
    """Deterministically rank NCBI dataset_report entries and choose the best assembly."""
    if not reports:
        raise RuntimeError("No NCBI genome assembly reports returned")

    if assembly_source == "refseq_only":
        pool = [r for r in reports if str(r.get("accession", "")).startswith("GCF_")]
        if not pool:
            raise RuntimeError("No RefSeq (GCF_*) assembly available for assembly_source=refseq_only")
    elif assembly_source == "genbank":
        pool = [r for r in reports if str(r.get("accession", "")).startswith("GCA_")]
        if not pool:
            pool = list(reports)
    else:
        pool = list(reports)

    def _score(r: dict[str, Any]) -> tuple[int, int, int, int, str, int]:
        acc = str(r.get("accession", ""))
        is_refseq = acc.startswith("GCF_")
        source_rank = (1 if is_refseq else 0) if assembly_source != "genbank" else (0 if is_refseq else 1)
        has_annot = 1 if r.get("annotation_info") else 0
        cat_rank = _refseq_category_rank(r)
        lvl_rank = _assembly_level_rank(r)
        rel_date = str(r.get("assembly_info", {}).get("release_date", ""))
        contig_n50 = int(r.get("assembly_stats", {}).get("contig_n50", 0) or 0)
        return (source_rank, has_annot, cat_rank, lvl_rank, rel_date, contig_n50)

    return max(pool, key=_score)


def _ncbi_headers() -> dict[str, str]:
    headers = {"Accept": "application/json"}
    api_key = os.environ.get("NCBI_API_KEY", "").strip()
    if api_key:
        headers["api-key"] = api_key
    return headers


def resolve_and_fetch_ncbi(
    ncbi_query: str,
    assembly_source: str,
    work_dir: Path,
    local_archive: Path | None = None,
    api_base: str = "https://api.ncbi.nlm.nih.gov/datasets/v2",
) -> dict[str, Any]:
    """Resolve an NCBI Datasets v2 genome archive (or unpack a local .zip archive)."""
    extract_dir = work_dir / "ncbi_extracted"
    extract_dir.mkdir(parents=True, exist_ok=True)
    selected_report: dict[str, Any] = {}

    if local_archive is not None:
        if not local_archive.is_file():
            raise FileNotFoundError(f"Local NCBI archive not found: {local_archive}")
        log(f"Unpacking local NCBI archive: {local_archive}")
        with zipfile.ZipFile(local_archive, "r") as zf:
            zf.extractall(extract_dir)
    else:
        query = ncbi_query.strip()
        if not query:
            raise ValueError("ncbi_query must be non-empty when preset is none/unused")
        headers = _ncbi_headers()
        base = api_base.rstrip("/")
        if _ACCESSION_RE.match(query):
            rep_url = f"{base}/genome/accession/{urllib.parse.quote(query)}/dataset_report"
            data = fetch_json(rep_url, headers=headers)
            reports = data.get("reports", []) or []
            if not reports:
                raise RuntimeError(f"NCBI assembly accession not found: {query}")
            selected_report = reports[0]
            paired_acc = selected_report.get("paired_accession")
            if (
                assembly_source == "refseq_preferred"
                and str(selected_report.get("accession", "")).startswith("GCA_")
                and isinstance(paired_acc, str)
                and paired_acc.startswith("GCF_")
            ):
                paired_data = fetch_json(
                    f"{base}/genome/accession/{urllib.parse.quote(paired_acc)}/dataset_report",
                    headers=headers,
                )
                paired_reports = paired_data.get("reports", []) or []
                if paired_reports and paired_reports[0].get("annotation_info"):
                    selected_report = paired_reports[0]
        else:
            q_enc = urllib.parse.quote(query)
            ref_url = (
                f"{base}/genome/taxon/{q_enc}/dataset_report"
                "?page_size=50&filters.reference_only=true"
            )
            data = fetch_json(ref_url, headers=headers)
            reports = data.get("reports", []) or []
            if not reports:
                all_url = f"{base}/genome/taxon/{q_enc}/dataset_report?page_size=50"
                data = fetch_json(all_url, headers=headers)
                reports = data.get("reports", []) or []
            if not reports:
                raise RuntimeError(f"No NCBI genome assemblies matched query: {query!r}")
            selected_report = select_best_ncbi_assembly(reports, assembly_source=assembly_source)

        accession = str(selected_report["accession"])
        log(
            f"Resolved NCBI query {query!r} -> {accession} "
            f"({selected_report.get('organism', {}).get('organism_name', 'unknown')})"
        )
        zip_path = work_dir / f"{accession}.zip"
        dl_base = f"{base}/genome/accession/{urllib.parse.quote(accession)}/download"
        dl_url_full = (
            f"{dl_base}?include_annotation_type="
            "GENOME_FASTA,GENOME_GTF,GENOME_GFF,SEQUENCE_REPORT&hydrated=FULLY_HYDRATED"
        )
        try:
            download_stream(dl_url_full, zip_path, headers=headers, timeout=300)
        except urllib.error.HTTPError as err:
            if err.code in {400, 404}:
                log(
                    f"Annotation download unavailable for {accession} (HTTP {err.code}); "
                    "retrying GENOME_FASTA + SEQUENCE_REPORT only"
                )
                dl_url_fasta = (
                    f"{dl_base}?include_annotation_type="
                    "GENOME_FASTA,SEQUENCE_REPORT&hydrated=FULLY_HYDRATED"
                )
                download_stream(dl_url_fasta, zip_path, headers=headers, timeout=300)
            else:
                raise
        with zipfile.ZipFile(zip_path, "r") as zf:
            zf.extractall(extract_dir)

    verified_md5 = verify_ncbi_zip_md5(extract_dir)

    data_root = extract_dir / "ncbi_dataset" / "data"
    if not data_root.is_dir():
        raise RuntimeError(f"Malformed NCBI archive: missing {data_root}")

    report_jsonl = data_root / "assembly_data_report.jsonl"
    if report_jsonl.is_file():
        lines = [ln.strip() for ln in report_jsonl.read_text(encoding="utf-8").splitlines() if ln.strip()]
        if lines:
            selected_report = json.loads(lines[0])

    accession = str(selected_report.get("accession", ""))
    asm_dirs = [p for p in data_root.iterdir() if p.is_dir()]
    if accession and (data_root / accession).is_dir():
        asm_dir = data_root / accession
    elif asm_dirs:
        asm_dir = sorted(asm_dirs)[0]
        if not accession:
            accession = asm_dir.name
    else:
        raise RuntimeError(f"No assembly directory found inside {data_root}")

    fasta_files = sorted(asm_dir.glob("*_genomic.fna")) + sorted(asm_dir.glob("*_genomic.fna.gz"))
    if not fasta_files:
        fasta_files = sorted(asm_dir.glob("*.fna")) + sorted(asm_dir.glob("*.fa"))
    if not fasta_files:
        raise RuntimeError(f"No genomic FASTA found in {asm_dir}")

    gtf_files = sorted(asm_dir.glob("*.gtf")) + sorted(asm_dir.glob("*.gtf.gz"))
    gff_files = sorted(asm_dir.glob("*.gff")) + sorted(asm_dir.glob("*.gff3")) + sorted(asm_dir.glob("*.gff.gz"))
    seq_reports = sorted(asm_dir.glob("sequence_report.jsonl"))

    return {
        "accession": accession,
        "report": selected_report,
        "fasta_path": fasta_files[0],
        "gtf_path": gtf_files[0] if gtf_files else None,
        "gff_path": gff_files[0] if gff_files else None,
        "sequence_report_path": seq_reports[0] if seq_reports else None,
        "verified_md5": verified_md5,
    }


def _open_text_maybe_gz(path: Path):
    if str(path).lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return open(path, "rt", encoding="utf-8", errors="replace")


def _open_binary_maybe_gz(path: Path):
    if str(path).lower().endswith(".gz"):
        return gzip.open(path, "rb")
    return open(path, "rb")


@dataclass
class ContigMeta:
    original_id: str
    canonical_id: str
    refseq_accession: str
    genbank_accession: str
    ensembl_name: str
    ucsc_name: str
    role: str
    molecule_type: str
    keep: bool


def _is_gencode_alt_or_patch(seq_id: str, header_desc: str) -> bool:
    if seq_id.startswith("HSCHR") or seq_id.startswith("HG"):
        return True
    desc_upper = header_desc.upper()
    return "PATCH" in desc_upper or "ALT_REF_LOCI" in desc_upper


def _gencode_canonical_name(seq_id: str, chr_style: str) -> str:
    if chr_style == "ensembl":
        if seq_id == "chrM":
            return "MT"
        m = _ENSEMBL_CHR_RE.match(seq_id)
        if m:
            return m.group(1)
    return seq_id


def _load_ncbi_sequence_map(
    seq_report_path: Path | None,
    chr_style: str,
    primary_only: bool,
) -> dict[str, ContigMeta]:
    """Build contig routing/renaming map keyed by all known NCBI sequence identifiers."""
    if seq_report_path is None or not seq_report_path.is_file():
        return {}

    records: list[dict[str, Any]] = []
    with open(seq_report_path, "rt", encoding="utf-8") as fh:
        for line in fh:
            s = line.strip()
            if s:
                records.append(json.loads(s))

    meta_by_key: dict[str, ContigMeta] = {}
    used_targets: set[str] = set()

    for rec in records:
        refseq_acc = str(rec.get("refseqAccession", "") or "").strip()
        genbank_acc = str(rec.get("genbankAccession", "") or "").strip()
        chr_name = str(rec.get("chrName", "") or "").strip()
        ucsc_name = str(rec.get("ucscStyleName", "") or "").strip()
        role = str(rec.get("role", "") or "").strip()
        mol_type = str(rec.get("assignedMoleculeLocationType", "") or "").strip()

        orig_id = refseq_acc or genbank_acc or chr_name
        if not orig_id:
            continue

        keep = not (primary_only and role in NCBI_ALT_PATCH_ROLES)
        ensembl_name = "MT" if mol_type.lower() == "mitochondrion" else chr_name
        if not ucsc_name and mol_type.lower() == "mitochondrion":
            ucsc_name = "chrM"
        elif not ucsc_name and role == "assembled-molecule" and chr_name:
            ucsc_name = f"chr{chr_name}"

        candidate = orig_id
        if keep:
            if chr_style == "ucsc":
                if ucsc_name and ucsc_name not in used_targets:
                    candidate = ucsc_name
                elif mol_type.lower() == "mitochondrion" and "chrM" not in used_targets:
                    candidate = "chrM"
                elif role == "assembled-molecule" and chr_name:
                    cand_chr = chr_name if chr_name.startswith("chr") else f"chr{chr_name}"
                    if cand_chr not in used_targets:
                        candidate = cand_chr
            elif chr_style == "ensembl":
                if mol_type.lower() == "mitochondrion" and "MT" not in used_targets:
                    candidate = "MT"
                elif role == "assembled-molecule" and chr_name and chr_name not in used_targets:
                    candidate = chr_name
            if candidate in used_targets:
                candidate = orig_id
            used_targets.add(candidate)

        meta = ContigMeta(
            original_id=orig_id,
            canonical_id=candidate,
            refseq_accession=refseq_acc,
            genbank_accession=genbank_acc,
            ensembl_name=ensembl_name,
            ucsc_name=ucsc_name,
            role=role,
            molecule_type=mol_type,
            keep=keep,
        )
        for key in (orig_id, refseq_acc, genbank_acc, rec.get("assignedMolecule")):
            if key and str(key).strip() not in meta_by_key:
                meta_by_key[str(key).strip()] = meta

    return meta_by_key


def stream_normalize_fasta(
    fasta_path: Path,
    out_fa: Path,
    out_fai: Path,
    out_sizes: Path,
    out_alias: Path,
    chr_style: str,
    primary_only: bool,
    ncbi_meta: dict[str, ContigMeta] | None = None,
) -> tuple[dict[str, str], dict[str, int], list[ContigMeta]]:
    """Stream FASTA to 60-bp wrapped genome.fa and emit exact .fai, chrom.sizes, and alias TSV."""
    id_map: dict[str, str] = {}
    excluded_ids: set[str] = set()
    seq_lengths: dict[str, int] = {}
    kept_metas: list[ContigMeta] = []
    seen_targets: set[str] = set()

    current_keep = False
    current_target = ""
    current_len = 0
    current_offset = 0
    pending_buf = bytearray()

    with (
        _open_binary_maybe_gz(fasta_path) as in_fh,
        open(out_fa, "wb") as fa_fh,
        open(out_fai, "wt", encoding="utf-8", newline="\n") as fai_fh,
        open(out_sizes, "wt", encoding="utf-8", newline="\n") as sizes_fh,
    ):

        def _flush_contig() -> None:
            nonlocal current_keep, current_target, current_len, current_offset, pending_buf
            if not current_keep or not current_target:
                pending_buf.clear()
                return
            if pending_buf:
                fa_fh.write(pending_buf)
                fa_fh.write(b"\n")
                pending_buf.clear()
            seq_lengths[current_target] = current_len
            if current_len > 0:
                line_bases = FASTA_WRAP if current_len >= FASTA_WRAP else current_len
                line_bytes = line_bases + 1
            else:
                line_bases = 0
                line_bytes = 0
            fai_fh.write(f"{current_target}\t{current_len}\t{current_offset}\t{line_bases}\t{line_bytes}\n")
            sizes_fh.write(f"{current_target}\t{current_len}\n")
            current_keep = False
            current_target = ""
            current_len = 0
            current_offset = 0

        for raw_line in in_fh:
            line = raw_line.rstrip(b"\r\n")
            if not line:
                continue
            if line.startswith(b">"):
                _flush_contig()
                header_text = line[1:].decode("utf-8", errors="replace").strip()
                if not header_text:
                    current_keep = False
                    continue
                parts = header_text.split(None, 1)
                orig_id = parts[0]
                desc = parts[1] if len(parts) > 1 else ""

                if ncbi_meta is not None:
                    cm = ncbi_meta.get(orig_id)
                    if cm is None:
                        keep = not (primary_only and ("PATCH" in desc.upper() or "ALT" in desc.upper()))
                        target = orig_id
                        mol_type = "Mitochondrion" if ("mitochondri" in desc.lower()) else "Chromosome"
                        cm = ContigMeta(
                            original_id=orig_id,
                            canonical_id=target,
                            refseq_accession=orig_id if orig_id.startswith(("NC_", "NW_", "NT_")) else "",
                            genbank_accession=orig_id if not orig_id.startswith(("NC_", "NW_", "NT_")) else "",
                            ensembl_name="MT" if mol_type == "Mitochondrion" else orig_id,
                            ucsc_name="chrM" if mol_type == "Mitochondrion" else "",
                            role="unplaced-scaffold",
                            molecule_type=mol_type,
                            keep=keep,
                        )
                    else:
                        keep = cm.keep
                        target = cm.canonical_id
                else:
                    keep = not (primary_only and _is_gencode_alt_or_patch(orig_id, desc))
                    target = _gencode_canonical_name(orig_id, chr_style) if keep else orig_id
                    is_mito = orig_id in {"chrM", "MT"}
                    cm = ContigMeta(
                        original_id=orig_id,
                        canonical_id=target,
                        refseq_accession="",
                        genbank_accession="",
                        ensembl_name=_gencode_canonical_name(orig_id, "ensembl"),
                        ucsc_name=orig_id if orig_id.startswith("chr") else ("chrM" if is_mito else ""),
                        role="assembled-molecule" if orig_id.startswith("chr") else "unplaced-scaffold",
                        molecule_type="Mitochondrion" if is_mito else "Chromosome",
                        keep=keep,
                    )

                if not keep:
                    excluded_ids.add(orig_id)
                    current_keep = False
                    continue

                if target in seen_targets:
                    target = orig_id
                seen_targets.add(target)
                cm.canonical_id = target
                id_map[orig_id] = target
                kept_metas.append(cm)

                fa_fh.write(f">{target}\n".encode("ascii"))
                current_keep = True
                current_target = target
                current_len = 0
                current_offset = fa_fh.tell()
            elif current_keep:
                seq_chunk = line.strip()
                if not seq_chunk:
                    continue
                current_len += len(seq_chunk)
                pending_buf.extend(seq_chunk)
                while len(pending_buf) >= FASTA_WRAP:
                    fa_fh.write(pending_buf[:FASTA_WRAP])
                    fa_fh.write(b"\n")
                    del pending_buf[:FASTA_WRAP]

        _flush_contig()

    with open(out_alias, "wt", encoding="utf-8", newline="\n") as alias_fh:
        alias_fh.write(
            "canonical_id\toriginal_id\trefseq_accession\tgenbank_accession\t"
            "ensembl_name\tucsc_name\trole\tmolecule_type\tlength\n"
        )
        for cm in kept_metas:
            length = seq_lengths.get(cm.canonical_id, 0)
            alias_fh.write(
                f"{cm.canonical_id}\t{cm.original_id}\t{cm.refseq_accession}\t"
                f"{cm.genbank_accession}\t{cm.ensembl_name}\t{cm.ucsc_name}\t"
                f"{cm.role}\t{cm.molecule_type}\t{length}\n"
            )

    if not seq_lengths:
        raise RuntimeError(f"Zero sequences retained from FASTA: {fasta_path}")

    return id_map, seq_lengths, kept_metas


def _parse_gtf_attrs(attr_str: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for key, val in _GTF_ATTR_RE.findall(attr_str):
        attrs[key] = val
    return attrs


def _format_gtf_attrs(attrs: dict[str, str]) -> str:
    return " ".join(f'{k} "{v}";' for k, v in attrs.items())


def _parse_gff3_attrs(attr_str: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for item in attr_str.split(";"):
        item = item.strip()
        if "=" not in item:
            continue
        k, v = item.split("=", 1)
        attrs[k.strip()] = urllib.parse.unquote(v.strip())
    return attrs


def process_gtf_and_tx2gene(
    gtf_path: Path,
    out_gtf: Path,
    out_tx2gene: Path,
    id_map: dict[str, str],
    kept_metas: list[ContigMeta],
) -> dict[str, Any]:
    """Filter/rename GTF seqnames, fix empty transcript_id attrs, and write tx2gene.tsv."""
    mito_chroms = {cm.canonical_id for cm in kept_metas if cm.molecule_type.lower() == "mitochondrion"}
    tx_rows: dict[str, tuple[str, str, str]] = {}
    mito_gene_names: list[str] = []
    retained_features = 0
    dropped_features = 0
    repaired_empty_tx = 0

    with (
        _open_text_maybe_gz(gtf_path) as in_fh,
        open(out_gtf, "wt", encoding="utf-8", newline="\n") as gtf_fh,
    ):
        for raw_line in in_fh:
            line = raw_line.rstrip("\r\n")
            if not line:
                continue
            if line.startswith("#"):
                gtf_fh.write(line + "\n")
                continue
            cols = line.split("\t")
            if len(cols) < 9:
                continue
            orig_seq = cols[0]
            canonical_seq = id_map.get(orig_seq)
            if canonical_seq is None:
                dropped_features += 1
                continue

            cols[0] = canonical_seq
            ftype = cols[2]
            attrs = _parse_gtf_attrs(cols[8])
            gene_id = attrs.get("gene_id", "").strip()
            tx_id = attrs.get("transcript_id", "").strip()
            gene_name = attrs.get("gene_name", "") or attrs.get("gene", "") or gene_id
            biotype = attrs.get("gene_type", "") or attrs.get("gene_biotype", "") or "unknown"

            if ftype in _TX_LIKE_TYPES and not tx_id and gene_id:
                tx_id = f"{gene_id}.tx"
                attrs["transcript_id"] = tx_id
                cols[8] = _format_gtf_attrs(attrs)
                repaired_empty_tx += 1

            gtf_fh.write("\t".join(cols) + "\n")
            retained_features += 1

            if tx_id and gene_id and tx_id not in tx_rows:
                tx_rows[tx_id] = (gene_id, gene_name, biotype)
            if ftype == "gene" and canonical_seq in mito_chroms and gene_name:
                mito_gene_names.append(gene_name)

    with open(out_tx2gene, "wt", encoding="utf-8", newline="\n") as tx_fh:
        tx_fh.write("transcript_id\tgene_id\tgene_name\tgene_biotype\n")
        for tx_id, (gid, gname, biotype) in tx_rows.items():
            tx_fh.write(f"{tx_id}\t{gid}\t{gname}\t{biotype}\n")

    return {
        "n_retained_features": retained_features,
        "n_dropped_features": dropped_features,
        "n_repaired_empty_tx": repaired_empty_tx,
        "n_transcripts": len(tx_rows),
        "n_genes": len({v[0] for v in tx_rows.values()}),
        "mito_gene_names": mito_gene_names,
    }


def process_gff3_to_gtf_and_tx2gene(
    gff_path: Path,
    out_gff: Path,
    out_gtf: Path,
    out_tx2gene: Path,
    id_map: dict[str, str],
    kept_metas: list[ContigMeta],
) -> dict[str, Any]:
    """Filter/rename GFF3 seqnames and synthesize GTF + tx2gene.tsv when NCBI ships GFF3 only."""
    mito_chroms = {cm.canonical_id for cm in kept_metas if cm.molecule_type.lower() == "mitochondrion"}
    gene_info: dict[str, tuple[str, str, str]] = {}  # id -> (gene_id, gene_name, biotype)
    # Map GFF transcript feature ID (and tx_id) -> (tx_id, gene_id, gene_name, biotype)
    tx_feature_meta: dict[str, tuple[str, str, str, str]] = {}
    tx_rows: dict[str, tuple[str, str, str]] = {}
    mito_gene_names: list[str] = []
    retained_features = 0
    dropped_features = 0
    gtf_lines = 0

    with (
        _open_text_maybe_gz(gff_path) as in_fh,
        open(out_gff, "wt", encoding="utf-8", newline="\n") as gff_fh,
        open(out_gtf, "wt", encoding="utf-8", newline="\n") as gtf_fh,
    ):
        gtf_fh.write("#!synthesized-by reference_genome_fetch from GFF3\n")
        for raw_line in in_fh:
            line = raw_line.rstrip("\r\n")
            if not line:
                continue
            if line.startswith("#"):
                gff_fh.write(line + "\n")
                continue
            cols = line.split("\t")
            if len(cols) < 9:
                continue
            canonical_seq = id_map.get(cols[0])
            if canonical_seq is None:
                dropped_features += 1
                continue

            cols[0] = canonical_seq
            gff_fh.write("\t".join(cols) + "\n")
            retained_features += 1

            ftype = cols[2]
            attrs = _parse_gff3_attrs(cols[8])
            feat_id = attrs.get("ID", "")
            parents = [p for p in attrs.get("Parent", "").split(",") if p]

            if ftype == "gene":
                gid = attrs.get("gene", "") or feat_id
                gname = attrs.get("Name", "") or attrs.get("gene", "") or gid
                biotype = attrs.get("gene_biotype", "") or attrs.get("biotype", "") or "unknown"
                if feat_id:
                    gene_info[feat_id] = (gid, gname, biotype)
                gtf_attrs = {
                    "gene_id": gid,
                    "gene_name": gname,
                    "gene_biotype": biotype,
                }
                gtf_fh.write("\t".join(cols[:8] + [_format_gtf_attrs(gtf_attrs)]) + "\n")
                gtf_lines += 1
                if canonical_seq in mito_chroms and gname:
                    mito_gene_names.append(gname)

            elif ftype in _GFF_TX_TYPES:
                parent_gid = ""
                for p in parents:
                    if p in gene_info:
                        parent_gid, gname, biotype = gene_info[p]
                        break
                else:
                    parent_gid = attrs.get("gene", "") or (parents[0] if parents else feat_id)
                    gname = attrs.get("gene", "") or attrs.get("Name", "") or parent_gid
                    biotype = attrs.get("gene_biotype", "") or attrs.get("biotype", "") or ftype
                tx_id = attrs.get("transcript_id", "") or feat_id or f"{parent_gid}.tx"
                if feat_id:
                    tx_feature_meta[feat_id] = (tx_id, parent_gid, gname, biotype)
                tx_feature_meta.setdefault(tx_id, (tx_id, parent_gid, gname, biotype))
                tx_rows.setdefault(tx_id, (parent_gid, gname, biotype))
                gtf_attrs = {
                    "gene_id": parent_gid,
                    "transcript_id": tx_id,
                    "gene_name": gname,
                    "gene_biotype": biotype,
                }
                gtf_fh.write("\t".join(cols[:8] + [_format_gtf_attrs(gtf_attrs)]) + "\n")
                gtf_lines += 1

            elif ftype in {"exon", "CDS"}:
                parent_tx = parents[0] if parents else ""
                tx_meta = tx_feature_meta.get(parent_tx)
                if tx_meta is not None:
                    resolved_tx_id, gid, gname, biotype = tx_meta
                    tx_id = attrs.get("transcript_id", "") or resolved_tx_id
                elif parent_tx in gene_info:
                    gid, gname, biotype = gene_info[parent_tx]
                    tx_id = attrs.get("transcript_id", "") or f"{gid}.tx"
                else:
                    gid = attrs.get("gene", "") or parent_tx or "unknown_gene"
                    tx_id = attrs.get("transcript_id", "") or (parent_tx if parent_tx else f"{gid}.tx")
                    gname = attrs.get("gene", "") or gid
                    biotype = "unknown"
                tx_rows.setdefault(tx_id, (gid, gname, biotype))
                gtf_attrs = {
                    "gene_id": gid,
                    "transcript_id": tx_id,
                    "gene_name": gname,
                    "gene_biotype": biotype,
                }
                gtf_fh.write("\t".join(cols[:8] + [_format_gtf_attrs(gtf_attrs)]) + "\n")
                gtf_lines += 1

    with open(out_tx2gene, "wt", encoding="utf-8", newline="\n") as tx_fh:
        tx_fh.write("transcript_id\tgene_id\tgene_name\tgene_biotype\n")
        for tx_id, (gid, gname, biotype) in tx_rows.items():
            tx_fh.write(f"{tx_id}\t{gid}\t{gname}\t{biotype}\n")

    return {
        "n_retained_features": retained_features,
        "n_dropped_features": dropped_features,
        "n_gtf_synthesized": gtf_lines,
        "n_transcripts": len(tx_rows),
        "n_genes": len({v[0] for v in tx_rows.values()}),
        "mito_gene_names": mito_gene_names,
    }


def infer_mito_gene_prefix(mito_gene_names: list[str], default_prefix: str | None) -> str | None:
    if not mito_gene_names:
        return default_prefix
    n = len(mito_gene_names)
    if sum(1 for g in mito_gene_names if g.startswith("MT-")) >= 0.5 * n:
        return "MT-"
    if sum(1 for g in mito_gene_names if g.startswith("mt-")) >= 0.5 * n:
        return "mt-"
    if default_prefix:
        return default_prefix
    return None


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Download and standardize GENCODE (hg38/mm10/mm39/hg19) or NCBI Datasets v2 reference genomes."
    )
    parser.add_argument("--outdir", required=True, help="Output directory for normalized reference files.")
    parser.add_argument(
        "--preset",
        default="hg38",
        choices=["hg38", "mm10", "mm39", "hg19", "none"],
        help="Preset reference build (prioritizes hg38 / mm10). Ignored when --ncbi_query is set.",
    )
    parser.add_argument(
        "--ncbi_query",
        default="",
        help="NCBI accession (GCF_*/GCA_*), organism scientific name, or TaxID for non-human/mouse species.",
    )
    parser.add_argument(
        "--chr_style",
        default="auto",
        choices=["auto", "ucsc", "ensembl", "refseq"],
        help="Target chromosome naming style (auto => ucsc for GENCODE presets, refseq for NCBI).",
    )
    parser.add_argument(
        "--assembly_source",
        default="refseq_preferred",
        choices=["refseq_preferred", "refseq_only", "genbank"],
        help="NCBI assembly preference when resolving a taxon or GCA accession.",
    )
    parser.add_argument(
        "--primary_only",
        default="true",
        help="true/false: drop alt-scaffolds and patches (recommended).",
    )
    parser.add_argument("--local_archive", default=None, help="Offline NCBI Datasets .zip archive path.")
    parser.add_argument("--local_fasta", default=None, help="Override local FASTA/FASTA.GZ file.")
    parser.add_argument("--local_gtf", default=None, help="Override local GTF/GTF.GZ file.")
    parser.add_argument("--local_md5sums", default=None, help="Override local GENCODE MD5SUMS file.")
    parser.add_argument("--gencode_base_url", default=None, help="Override GENCODE mirror base URL.")
    parser.add_argument(
        "--ncbi_api_base",
        default="https://api.ncbi.nlm.nih.gov/datasets/v2",
        help="NCBI Datasets v2 REST API base URL.",
    )
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    primary_only = parse_bool_flag(args.primary_only)

    ncbi_query = str(args.ncbi_query or "").strip()
    local_archive = Path(args.local_archive) if args.local_archive else None

    use_ncbi = bool(ncbi_query or local_archive is not None or args.preset == "none")
    if use_ncbi and not ncbi_query and local_archive is None:
        raise ValueError("Specify --preset (hg38/mm10/mm39/hg19) or --ncbi_query / --local_archive")

    effective_chr_style = args.chr_style
    if effective_chr_style == "auto":
        effective_chr_style = "refseq" if use_ncbi else "ucsc"

    out_fa = outdir / "genome.fa"
    out_fai = outdir / "genome.fa.fai"
    out_sizes = outdir / "chrom.sizes"
    out_alias = outdir / "chrom_alias.tsv"
    out_gtf = outdir / "genes.gtf"
    out_gff = outdir / "genes.gff3"
    out_tx2gene = outdir / "tx2gene.tsv"
    out_manifest = outdir / "reference_manifest.json"

    with tempfile.TemporaryDirectory(prefix="phi_ref_fetch_") as tmp:
        tmp_dir = Path(tmp)
        md5_verified: dict[str, str] = {}

        if not use_ncbi:
            preset_cfg = GENCODE_PRESETS[args.preset]
            base_url = (args.gencode_base_url or preset_cfg["base_url"]).rstrip("/")

            if args.local_md5sums:
                md5_text = Path(args.local_md5sums).read_text(encoding="utf-8", errors="replace")
            else:
                md5_dest = tmp_dir / "MD5SUMS"
                try:
                    download_stream(f"{base_url}/{preset_cfg['md5_file']}", md5_dest, timeout=60)
                    md5_text = md5_dest.read_text(encoding="utf-8", errors="replace")
                except urllib.error.HTTPError as err:
                    if err.code == 404 and not args.gencode_base_url:
                        md5_text = ""
                    else:
                        raise

            if args.local_fasta:
                fasta_src = Path(args.local_fasta)
            else:
                fasta_src = tmp_dir / preset_cfg["fasta_file"]
                log(f"Downloading {args.preset} FASTA from {base_url}/{preset_cfg['fasta_file']}...")
                download_stream(f"{base_url}/{preset_cfg['fasta_file']}", fasta_src, timeout=600)

            if args.local_gtf:
                gtf_src: Path | None = Path(args.local_gtf)
            else:
                gtf_src = tmp_dir / preset_cfg["gtf_file"]
                log(f"Downloading {args.preset} GTF from {base_url}/{preset_cfg['gtf_file']}...")
                download_stream(f"{base_url}/{preset_cfg['gtf_file']}", gtf_src, timeout=300)

            if md5_text:
                if not args.local_fasta:
                    md5_verified[preset_cfg["fasta_file"]] = verify_gencode_md5(
                        md5_text, preset_cfg["fasta_file"], fasta_src
                    )
                if gtf_src and not args.local_gtf:
                    md5_verified[preset_cfg["gtf_file"]] = verify_gencode_md5(
                        md5_text, preset_cfg["gtf_file"], gtf_src
                    )

            id_map, seq_lengths, kept_metas = stream_normalize_fasta(
                fasta_src,
                out_fa,
                out_fai,
                out_sizes,
                out_alias,
                chr_style=effective_chr_style,
                primary_only=primary_only,
                ncbi_meta=None,
            )
            annot_stats = process_gtf_and_tx2gene(gtf_src, out_gtf, out_tx2gene, id_map, kept_metas)
            has_annotation = True
            has_gff3 = False

            mito_chroms = [cm.canonical_id for cm in kept_metas if cm.molecule_type.lower() == "mitochondrion"]
            manifest = {
                "schema_version": 1,
                "source": "gencode",
                "preset": args.preset,
                "species": preset_cfg["species"],
                "tax_id": preset_cfg["tax_id"],
                "assembly_name": preset_cfg["assembly"],
                "assembly_accession": preset_cfg["assembly_accession"],
                "annotation_release": preset_cfg["release"],
                "chr_style": effective_chr_style,
                "primary_only": primary_only,
                "has_annotation": has_annotation,
                "has_gff3": has_gff3,
                "mito_chrom": mito_chroms[0] if mito_chroms else None,
                "mito_gene_prefix": infer_mito_gene_prefix(
                    annot_stats["mito_gene_names"], preset_cfg["default_mito_prefix"]
                ),
                "phi_bundled_blacklist": preset_cfg["phi_bundled_blacklist"],
                "n_contigs": len(seq_lengths),
                "total_bp": sum(seq_lengths.values()),
                "n_genes": annot_stats["n_genes"],
                "n_transcripts": annot_stats["n_transcripts"],
                "n_dropped_orphan_features": annot_stats["n_dropped_features"],
                "n_repaired_empty_transcript_ids": annot_stats["n_repaired_empty_tx"],
                "verified_md5": md5_verified,
                "genome_fa_sha256": compute_digest(out_fa, "sha256"),
                "outputs": {
                    "fasta": "genome.fa",
                    "fai": "genome.fa.fai",
                    "chrom_sizes": "chrom.sizes",
                    "chrom_alias": "chrom_alias.tsv",
                    "gtf": "genes.gtf",
                    "tx2gene": "tx2gene.tsv",
                },
            }
        else:
            fetched = resolve_and_fetch_ncbi(
                ncbi_query=ncbi_query,
                assembly_source=args.assembly_source,
                work_dir=tmp_dir,
                local_archive=local_archive,
                api_base=args.ncbi_api_base,
            )
            report = fetched["report"]
            ncbi_meta = _load_ncbi_sequence_map(
                fetched["sequence_report_path"],
                chr_style=effective_chr_style,
                primary_only=primary_only,
            )
            id_map, seq_lengths, kept_metas = stream_normalize_fasta(
                fetched["fasta_path"],
                out_fa,
                out_fai,
                out_sizes,
                out_alias,
                chr_style=effective_chr_style,
                primary_only=primary_only,
                ncbi_meta=ncbi_meta,
            )

            gtf_src = fetched["gtf_path"]
            gff_src = fetched["gff_path"]
            has_gff3 = False
            has_annotation = False
            annot_stats = {
                "n_genes": 0,
                "n_transcripts": 0,
                "n_dropped_features": 0,
                "n_repaired_empty_tx": 0,
                "mito_gene_names": [],
            }

            if gtf_src is not None:
                annot_stats = process_gtf_and_tx2gene(gtf_src, out_gtf, out_tx2gene, id_map, kept_metas)
                has_annotation = True
                if gff_src is not None:
                    # Also write contig-aligned GFF3 when supplied alongside GTF.
                    with (
                        _open_text_maybe_gz(gff_src) as in_fh,
                        open(out_gff, "wt", encoding="utf-8", newline="\n") as gff_fh,
                    ):
                        for raw_line in in_fh:
                            ln = raw_line.rstrip("\r\n")
                            if not ln:
                                continue
                            if ln.startswith("#"):
                                gff_fh.write(ln + "\n")
                                continue
                            cols = ln.split("\t")
                            if len(cols) >= 9 and cols[0] in id_map:
                                cols[0] = id_map[cols[0]]
                                gff_fh.write("\t".join(cols) + "\n")
                    has_gff3 = True
            elif gff_src is not None:
                log("NCBI archive provides GFF3 without GTF; converting to genes.gtf and tx2gene.tsv...")
                annot_stats = process_gff3_to_gtf_and_tx2gene(
                    gff_src, out_gff, out_gtf, out_tx2gene, id_map, kept_metas
                )
                has_annotation = True
                has_gff3 = True
            else:
                log(
                    f"WARNING: NCBI assembly {fetched['accession']} contains no GTF/GFF annotation "
                    "(unannotated assembly; RNA-seq/scRNA quantification requires annotated genes.gtf)."
                )

            mito_chroms = [cm.canonical_id for cm in kept_metas if cm.molecule_type.lower() == "mitochondrion"]
            org = report.get("organism", {})
            asm_info = report.get("assembly_info", {})
            annot_info = report.get("annotation_info", {})
            outputs_map = {
                "fasta": "genome.fa",
                "fai": "genome.fa.fai",
                "chrom_sizes": "chrom.sizes",
                "chrom_alias": "chrom_alias.tsv",
            }
            if has_annotation:
                outputs_map["gtf"] = "genes.gtf"
                outputs_map["tx2gene"] = "tx2gene.tsv"
            if has_gff3:
                outputs_map["gff3"] = "genes.gff3"

            manifest = {
                "schema_version": 1,
                "source": "ncbi_datasets_v2",
                "preset": None,
                "ncbi_query": ncbi_query or fetched["accession"],
                "species": org.get("organism_name"),
                "tax_id": org.get("tax_id"),
                "assembly_name": asm_info.get("assembly_name"),
                "assembly_accession": fetched["accession"],
                "paired_accession": report.get("paired_accession"),
                "refseq_category": asm_info.get("refseq_category"),
                "assembly_level": asm_info.get("assembly_level"),
                "annotation_release": annot_info.get("name") or annot_info.get("source"),
                "chr_style": effective_chr_style,
                "primary_only": primary_only,
                "has_annotation": has_annotation,
                "has_gff3": has_gff3,
                "mito_chrom": mito_chroms[0] if mito_chroms else None,
                "mito_gene_prefix": infer_mito_gene_prefix(annot_stats.get("mito_gene_names", []), None),
                "phi_bundled_blacklist": None,
                "n_contigs": len(seq_lengths),
                "total_bp": sum(seq_lengths.values()),
                "n_genes": annot_stats["n_genes"],
                "n_transcripts": annot_stats["n_transcripts"],
                "n_dropped_orphan_features": annot_stats["n_dropped_features"],
                "n_repaired_empty_transcript_ids": annot_stats.get("n_repaired_empty_tx", 0),
                "verified_md5": fetched["verified_md5"],
                "genome_fa_sha256": compute_digest(out_fa, "sha256"),
                "outputs": outputs_map,
            }

    out_manifest.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    log(
        f"Done: {manifest['assembly_accession']} ({manifest['species']}) -> "
        f"{manifest['n_contigs']} contigs, {manifest['total_bp']} bp, "
        f"annotation={'yes' if manifest['has_annotation'] else 'no'}"
    )


if __name__ == "__main__":
    main()
