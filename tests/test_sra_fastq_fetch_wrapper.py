import csv
import gzip
import hashlib
import http.server
import importlib.util
import json
import os
import re
import socketserver
import stat
import subprocess
import sys
import tempfile
import threading
import unittest
import urllib.parse
from pathlib import Path
from typing import Any


REPO_ROOT = Path(__file__).resolve().parents[1]
WRAPPER_DIR = REPO_ROOT / "resources/wrappers/modules/local/sra_fastq_fetch"
FETCHNGS_DIR = REPO_ROOT / "resources/wrappers/workflows/nf-core/fetchngs"
SCRIPT_PATH = WRAPPER_DIR / "bin/fetch_sra_fastq.py"

# Ensure local 127.0.0.1 mock HTTP servers bypass macOS/Linux system HTTP proxies
os.environ.setdefault("NO_PROXY", "127.0.0.1,localhost")
os.environ.setdefault("no_proxy", "127.0.0.1,localhost")


def _load_script_module():
    spec = importlib.util.spec_from_file_location("fetch_sra_fastq", SCRIPT_PATH)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def _md5_bytes(data: bytes) -> str:
    return hashlib.md5(data).hexdigest()


def _make_fastq_gz(read_id: str, seq: str, qual: str) -> bytes:
    payload = f"@{read_id}\n{seq}\n+\n{qual}\n".encode("utf-8")
    return gzip.compress(payload)


def _write_executable(path: Path, content: str) -> None:
    path.write_text(content, encoding="utf-8")
    path.chmod(path.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)


class _MockBioServer:
    """Hermetic local ThreadingHTTPServer implementing ENA API, NCBI E-utilities,
    ENA HTTPS FASTQ files with HTTP Range support, and AWS S3 ODP .sra objects."""

    def __init__(self) -> None:
        self.routes_text: dict[str, tuple[int, str, str]] = {}
        self.routes_bytes: dict[str, tuple[int, bytes, str]] = {}
        self.requests_log: list[dict] = []
        self._lock = threading.Lock()

        parent = self

        class Handler(http.server.BaseHTTPRequestHandler):
            protocol_version = "HTTP/1.1"

            def log_message(self, fmt, *args):  # silence stderr noise
                return

            def end_headers(self):
                self.send_header("Connection", "close")
                self.close_connection = True
                super().end_headers()

            def do_GET(self):
                parsed = urllib.parse.urlsplit(self.path)
                full_key = self.path
                path_only = parsed.path
                range_hdr = self.headers.get("Range")

                with parent._lock:
                    parent.requests_log.append(
                        {
                            "path": self.path,
                            "path_only": path_only,
                            "query": parsed.query,
                            "range": range_hdr,
                        }
                    )

                if full_key in parent.routes_text:
                    status, body_str, ctype = parent.routes_text[full_key]
                    data = body_str.encode("utf-8")
                    self.send_response(status)
                    self.send_header("Content-Type", ctype)
                    self.send_header("Content-Length", str(len(data)))
                    self.end_headers()
                    self.wfile.write(data)
                    return

                if path_only in parent.routes_text:
                    status, body_str, ctype = parent.routes_text[path_only]
                    data = body_str.encode("utf-8")
                    self.send_response(status)
                    self.send_header("Content-Type", ctype)
                    self.send_header("Content-Length", str(len(data)))
                    self.end_headers()
                    self.wfile.write(data)
                    return

                if path_only in parent.routes_bytes:
                    status, data, ctype = parent.routes_bytes[path_only]
                    if status != 200:
                        self.send_response(status)
                        self.send_header("Content-Type", "text/plain")
                        self.send_header("Content-Length", str(len(data)))
                        self.end_headers()
                        self.wfile.write(data)
                        return

                    total = len(data)
                    if range_hdr:
                        m = re.match(r"bytes=(\d+)-(\d*)$", range_hdr.strip())
                        if m:
                            start = int(m.group(1))
                            end = int(m.group(2)) if m.group(2) else total - 1
                            if start >= total:
                                self.send_response(416)
                                self.send_header("Content-Range", f"bytes */{total}")
                                self.send_header("Content-Length", "0")
                                self.end_headers()
                                return
                            end = min(end, total - 1)
                            chunk = data[start : end + 1]
                            self.send_response(206)
                            self.send_header("Content-Type", ctype)
                            self.send_header("Accept-Ranges", "bytes")
                            self.send_header(
                                "Content-Range", f"bytes {start}-{end}/{total}"
                            )
                            self.send_header("Content-Length", str(len(chunk)))
                            self.end_headers()
                            self.wfile.write(chunk)
                            return

                    self.send_response(200)
                    self.send_header("Content-Type", ctype)
                    self.send_header("Accept-Ranges", "bytes")
                    self.send_header("Content-Length", str(total))
                    self.end_headers()
                    self.wfile.write(data)
                    return

                self.send_response(404)
                self.send_header("Content-Type", "text/plain")
                self.send_header("Content-Length", "9")
                self.end_headers()
                self.wfile.write(b"not found")

        class ReusableThreadingTCPServer(socketserver.ThreadingMixIn, http.server.HTTPServer):
            daemon_threads = True
            allow_reuse_address = True

            def server_bind(self):
                socketserver.TCPServer.server_bind(self)
                self.server_name = "127.0.0.1"
                self.server_port = self.server_address[1]

        self._server = ReusableThreadingTCPServer(("127.0.0.1", 0), Handler)
        self.port = self._server.server_address[1]
        self.base_url = f"http://127.0.0.1:{self.port}"
        self._thread = threading.Thread(target=self._server.serve_forever, daemon=True)

    def __enter__(self) -> "_MockBioServer":
        self._thread.start()
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self._server.shutdown()
        self._server.server_close()
        self._thread.join(timeout=5)


def _ena_filereport_tsv(rows: list[dict[str, str]]) -> str:
    cols = [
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
    out_lines = ["\t".join(cols)]
    for r in rows:
        out_lines.append("\t".join(r.get(c, "") for c in cols))
    return "\n".join(out_lines) + "\n"


def _top_yaml_keys(yaml_text: str) -> list[str]:
    return re.findall(r"^([A-Za-z_][A-Za-z0-9_-]*):", yaml_text, flags=re.M)


def _yaml_scalar(yaml_text: str, key: str) -> str:
    m = re.search(rf"^{re.escape(key)}:\s*(.*)$", yaml_text, flags=re.M)
    assert m is not None, f"Missing YAML key {key!r}"
    return m.group(1).strip().strip("'\"")


def _validate_samplesheet_against_nfcore_schema(
    csv_path: Path, schema_path: Path
) -> list[dict[str, Any]]:
    """Validate a generated samplesheet.csv directly against a vendored nf-core schema_input.json."""
    schema = json.loads(schema_path.read_text(encoding="utf-8"))
    items_schema = schema.get("items", {})
    props = items_schema.get("properties", {})

    with csv_path.open("r", encoding="utf-8") as fh:
        raw_rows = list(csv.DictReader(fh))
    assert len(raw_rows) > 0, f"Empty samplesheet: {csv_path}"

    parsed_rows: list[dict[str, Any]] = []
    for row_idx, raw_row in enumerate(raw_rows):
        # nf-schema strips empty CSV cells before JSON Schema object validation
        non_empty: dict[str, Any] = {
            k: v for k, v in raw_row.items() if v is not None and v != ""
        }
        for col, val in list(non_empty.items()):
            p_spec = props.get(col, {})
            p_type = p_spec.get("type")
            allowed_types = p_type if isinstance(p_type, list) else ([p_type] if p_type else [])
            if allowed_types == ["integer"]:
                assert re.match(r"^-?\d+$", str(val)), (
                    f"{schema_path.parent.parent.name} row {row_idx} {col}={val!r} is not integer"
                )
                if "pattern" in p_spec:
                    assert re.match(p_spec["pattern"], str(val)), (
                        f"{schema_path.parent.parent.name} row {row_idx} {col}={val!r} "
                        f"fails pattern {p_spec['pattern']!r}"
                    )
                non_empty[col] = int(val)
            else:
                if "pattern" in p_spec:
                    assert re.match(p_spec["pattern"], str(val)), (
                        f"{schema_path.parent.parent.name} row {row_idx} {col}={val!r} "
                        f"fails pattern {p_spec['pattern']!r}"
                    )
            if "enum" in p_spec:
                assert non_empty[col] in p_spec["enum"], (
                    f"{schema_path.parent.parent.name} row {row_idx} {col}={non_empty[col]!r} "
                    f"not in enum {p_spec['enum']}"
                )
            if p_spec.get("exists") is True:
                p_obj = Path(str(val))
                assert p_obj.is_absolute(), (
                    f"{schema_path.parent.parent.name} row {row_idx} {col}={val!r} "
                    "must be an existing path (absolute required for cross-workdir execution)"
                )
                assert p_obj.is_file(), (
                    f"{schema_path.parent.parent.name} row {row_idx} {col}={val!r} does not exist"
                )

        for req_key in items_schema.get("required") or []:
            assert req_key in non_empty, (
                f"{schema_path.parent.parent.name} row {row_idx} missing required {req_key!r}"
            )

        dep_req = items_schema.get("dependentRequired") or {}
        for trigger_key, needed_keys in dep_req.items():
            if trigger_key in non_empty:
                for nk in needed_keys:
                    assert nk in non_empty, (
                        f"{schema_path.parent.parent.name} row {row_idx} has {trigger_key!r} "
                        f"but misses dependentRequired {nk!r}"
                    )

        if "anyOf" in items_schema:
            matched_any = False
            for branch in items_schema["anyOf"]:
                ok = True
                for rk in branch.get("required") or []:
                    if rk not in non_empty:
                        ok = False
                        break
                for tk, nks in (branch.get("dependentRequired") or {}).items():
                    if tk in non_empty and any(nk not in non_empty for nk in nks):
                        ok = False
                        break
                if ok:
                    matched_any = True
                    break
            assert matched_any, (
                f"{schema_path.parent.parent.name} row {row_idx} failed items.anyOf: {non_empty}"
            )

        if "oneOf" in items_schema:
            matches = 0
            for branch in items_schema["oneOf"]:
                ok = all(rk in non_empty for rk in (branch.get("required") or []))
                not_any = (branch.get("not") or {}).get("anyOf") or []
                for forbidden_branch in not_any:
                    if all(fk in non_empty for fk in (forbidden_branch.get("required") or [])):
                        ok = False
                if ok:
                    matches += 1
            assert matches == 1, (
                f"{schema_path.parent.parent.name} row {row_idx} matched {matches} oneOf branches"
            )

        parsed_rows.append(non_empty)

    # Check uniqueEntries at top-level, top-level allOf, and items-level
    unique_specs: list[list[str]] = []
    if schema.get("uniqueEntries"):
        unique_specs.append(list(schema["uniqueEntries"]))
    for entry in schema.get("allOf") or []:
        if entry.get("uniqueEntries"):
            unique_specs.append(list(entry["uniqueEntries"]))
    if items_schema.get("uniqueEntries"):
        unique_specs.append(list(items_schema["uniqueEntries"]))

    for ucols in unique_specs:
        seen_tuples: set[tuple[Any, ...]] = set()
        for r in parsed_rows:
            if all(c not in r for c in ucols):
                continue
            key_tuple = tuple(r.get(c, "") for c in ucols)
            assert key_tuple not in seen_tuples, (
                f"{schema_path.parent.parent.name} duplicate uniqueEntries {ucols}: {key_tuple}"
            )
            seen_tuples.add(key_tuple)

    return parsed_rows


class TestSraFastqFetchWrapper(unittest.TestCase):
    def test_01_ena_https_multi_file_download_md5_gzip_and_outputs(self):
        r1 = _make_fastq_gz("read1/1", "ACGTACGTACGT", "IIIIIIIIIIII")
        r2 = _make_fastq_gz("read1/2", "TGCATGCATGCA", "IIIIIIIIIIII")

        with _MockBioServer() as srv, tempfile.TemporaryDirectory() as tmp:
            outdir = Path(tmp) / "out"
            srv.routes_bytes["/vol1/fastq/SRR100001_1.fastq.gz"] = (200, r1, "application/gzip")
            srv.routes_bytes["/vol1/fastq/SRR100001_2.fastq.gz"] = (200, r2, "application/gzip")

            tsv = _ena_filereport_tsv(
                [
                    {
                        "run_accession": "SRR100001",
                        "experiment_accession": "SRX100001",
                        "study_accession": "SRP100001",
                        "sample_accession": "SRS100001",
                        "sample_alias": "ctrl_rep1",
                        "library_layout": "PAIRED",
                        "library_strategy": "RNA-Seq",
                        "instrument_platform": "ILLUMINA",
                        "fastq_ftp": f"{srv.base_url}/vol1/fastq/SRR100001_1.fastq.gz;{srv.base_url}/vol1/fastq/SRR100001_2.fastq.gz",
                        "fastq_bytes": f"{len(r1)};{len(r2)}",
                        "fastq_md5": f"{_md5_bytes(r1)};{_md5_bytes(r2)}",
                    }
                ]
            )
            srv.routes_text["/ena/filereport"] = (200, tsv, "text/tab-separated-values")

            proc = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(SCRIPT_PATH),
                    "--accessions",
                    "SRR100001",
                    "--outdir",
                    str(outdir),
                    "--ena_api_base",
                    f"{srv.base_url}/ena",
                    "--retry_base_delay",
                    "0",
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            resolved_out = outdir.resolve()
            self.assertEqual((outdir / "SRR100001_1.fastq.gz").read_bytes(), r1)
            self.assertEqual((outdir / "SRR100001_2.fastq.gz").read_bytes(), r2)

            with (outdir / "samplesheet.csv").open("r", encoding="utf-8") as fh:
                ss_rows = list(csv.DictReader(fh))
            self.assertEqual(
                ss_rows,
                [
                    {
                        "sample": "SRS100001",
                        "fastq_1": str(resolved_out / "SRR100001_1.fastq.gz"),
                        "fastq_2": str(resolved_out / "SRR100001_2.fastq.gz"),
                    }
                ],
            )

            with (outdir / "run_metadata.tsv").open("r", encoding="utf-8") as fh:
                meta_rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(len(meta_rows), 1)
            self.assertEqual(meta_rows[0]["source_used"], "ena_https")
            self.assertEqual(meta_rows[0]["status"], "succeeded")
            self.assertEqual(meta_rows[0]["samplesheet_sample"], "SRS100001")
            self.assertEqual(meta_rows[0]["instrument_platform"], "ILLUMINA")
            self.assertEqual(
                meta_rows[0]["fastq_files"], "SRR100001_1.fastq.gz;SRR100001_2.fastq.gz"
            )
            self.assertEqual(int(meta_rows[0]["total_bytes"]), len(r1) + len(r2))

            manifest = json.loads((outdir / "download_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(manifest["schema_version"], 1)
            self.assertEqual(manifest["target_pipeline"], "generic")
            self.assertEqual(manifest["sample_id_by"], "sample")
            self.assertEqual(manifest["path_mode"], "absolute")
            self.assertEqual(manifest["samplesheet_columns"], ["sample", "fastq_1", "fastq_2"])
            self.assertEqual(manifest["succeeded"], 1)
            self.assertEqual(manifest["reused"], 0)
            self.assertEqual(manifest["failed"], 0)
            self.assertEqual(manifest["runs"][0]["files"][0]["md5"], _md5_bytes(r1))
            self.assertTrue(manifest["runs"][0]["files"][0]["gzip_ok"])

    def test_02_http_range_resume_from_existing_part_file(self):
        big_fq = ("@r1\n" + ("ACGT" * 200) + "\n+\n" + ("I" * 800) + "\n") * 20
        r1 = gzip.compress(big_fq.encode("utf-8"))
        split_at = len(r1) // 2
        self.assertGreater(split_at, 10)

        with _MockBioServer() as srv, tempfile.TemporaryDirectory() as tmp:
            outdir = Path(tmp) / "out"
            part_dir = outdir / ".tmp" / "SRR200001"
            part_dir.mkdir(parents=True, exist_ok=True)
            (part_dir / "SRR200001_1.fastq.gz.part").write_bytes(r1[:split_at])

            srv.routes_bytes["/vol1/fastq/SRR200001_1.fastq.gz"] = (200, r1, "application/gzip")
            tsv = _ena_filereport_tsv(
                [
                    {
                        "run_accession": "SRR200001",
                        "library_layout": "SINGLE",
                        "fastq_ftp": f"{srv.base_url}/vol1/fastq/SRR200001_1.fastq.gz",
                        "fastq_bytes": str(len(r1)),
                        "fastq_md5": _md5_bytes(r1),
                    }
                ]
            )
            srv.routes_text["/ena/filereport"] = (200, tsv, "text/tab-separated-values")

            proc = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(SCRIPT_PATH),
                    "--accessions",
                    "SRR200001",
                    "--outdir",
                    str(outdir),
                    "--ena_api_base",
                    f"{srv.base_url}/ena",
                    "--retry_base_delay",
                    "0",
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual((outdir / "SRR200001_1.fastq.gz").read_bytes(), r1)
            self.assertEqual(_md5_bytes((outdir / "SRR200001_1.fastq.gz").read_bytes()), _md5_bytes(r1))

            fq_reqs = [
                req
                for req in srv.requests_log
                if req["path_only"] == "/vol1/fastq/SRR200001_1.fastq.gz"
            ]
            self.assertEqual(len(fq_reqs), 1)
            self.assertEqual(fq_reqs[0]["range"], f"bytes={split_at}-")

    def test_03_mirror_failover_ena_503_to_aws_s3_odp_and_temp_cleanup(self):
        with _MockBioServer() as srv, tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            outdir = tmp_path / "out"
            fake_bin = tmp_path / "bin"
            fake_bin.mkdir()
            fasterq_args_log = tmp_path / "fasterq_args.json"

            _write_executable(
                fake_bin / "fasterq-dump",
                f"""#!/usr/bin/env python3
import json, sys
from pathlib import Path
args = sys.argv[1:]
Path({str(fasterq_args_log)!r}).write_text(json.dumps(args), encoding="utf-8")
outdir = Path(args[args.index("--outdir") + 1])
sra = Path(args[-1])
assert sra.is_file(), f"Missing sra: {{sra}}"
(outdir / "SRR300001_1.fastq").write_text("@r1/1\\nACGTACGT\\n+\\nIIIIIIII\\n", encoding="utf-8")
(outdir / "SRR300001_2.fastq").write_text("@r1/2\\nCCCCCCCCGGGGGGGG\\n+\\nIIIIIIIIIIIIIIII\\n", encoding="utf-8")
(outdir / "SRR300001_3.fastq").write_text("@r1/3\\nTTTTTTTTAAAAAAAA\\n+\\nIIIIIIIIIIIIIIII\\n", encoding="utf-8")
""",
            )

            srv.routes_bytes["/vol1/fastq/SRR300001_1.fastq.gz"] = (
                503,
                b"service unavailable",
                "text/plain",
            )
            srv.routes_bytes["/sra/SRR300001/SRR300001"] = (
                200,
                b"MOCK_SRA_BINARY_PAYLOAD_12345",
                "application/octet-stream",
            )
            tsv = _ena_filereport_tsv(
                [
                    {
                        "run_accession": "SRR300001",
                        "library_layout": "PAIRED",
                        "library_strategy": "RNA-Seq",
                        "fastq_ftp": f"{srv.base_url}/vol1/fastq/SRR300001_1.fastq.gz",
                        "fastq_bytes": "123",
                        "fastq_md5": "0" * 32,
                    }
                ]
            )
            srv.routes_text["/ena/filereport"] = (200, tsv, "text/tab-separated-values")

            env = os.environ.copy()
            env["PATH"] = f"{fake_bin}{os.pathsep}{env.get('PATH', '')}"

            proc = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(SCRIPT_PATH),
                    "--accessions",
                    "SRR300001",
                    "--outdir",
                    str(outdir),
                    "--source_priority",
                    "ena_first",
                    "--include_technical",
                    "true",
                    "--max_retries",
                    "2",
                    "--retry_base_delay",
                    "0",
                    "--ena_api_base",
                    f"{srv.base_url}/ena",
                    "--aws_s3_base",
                    f"{srv.base_url}/sra",
                ],
                env=env,
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)

            recorded_args = json.loads(fasterq_args_log.read_text(encoding="utf-8"))
            self.assertIn("--split-files", recorded_args)
            self.assertIn("--include-technical", recorded_args)

            for idx in (1, 2, 3):
                gz_path = outdir / f"SRR300001_{idx}.fastq.gz"
                self.assertTrue(gz_path.is_file(), f"Missing {gz_path}")
                with gzip.open(gz_path, "rt", encoding="utf-8") as fh:
                    self.assertTrue(fh.read().startswith(f"@r1/{idx}\n"))

            leftover_sra = list(outdir.rglob("*.sra*"))
            leftover_fq = [p for p in outdir.rglob("*.fastq") if p.is_file()]
            self.assertEqual(leftover_sra, [])
            self.assertEqual(leftover_fq, [])

            manifest = json.loads((outdir / "download_manifest.json").read_text(encoding="utf-8"))
            run_entry = manifest["runs"][0]
            self.assertEqual(run_entry["source_used"], "aws_s3")
            self.assertEqual(len(run_entry["mirror_attempts"]), 2)
            self.assertEqual(run_entry["mirror_attempts"][0]["source"], "ena_https")
            self.assertEqual(run_entry["mirror_attempts"][0]["status"], "failed")
            self.assertEqual(run_entry["mirror_attempts"][1]["source"], "aws_s3")
            self.assertEqual(run_entry["mirror_attempts"][1]["status"], "succeeded")

    def test_04_ncbi_prefetch_fallback_passes_max_size_u(self):
        with _MockBioServer() as srv, tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            outdir = tmp_path / "out"
            fake_bin = tmp_path / "bin"
            fake_bin.mkdir()
            prefetch_log = tmp_path / "prefetch_args.json"
            fasterq_log = tmp_path / "fasterq_args.json"

            _write_executable(
                fake_bin / "prefetch",
                f"""#!/usr/bin/env python3
import json, sys
from pathlib import Path
args = sys.argv[1:]
Path({str(prefetch_log)!r}).write_text(json.dumps(args), encoding="utf-8")
out_dir = Path(args[args.index("--output-directory") + 1])
run_acc = args[-1]
target = out_dir / run_acc / f"{{run_acc}}.sra"
target.parent.mkdir(parents=True, exist_ok=True)
target.write_bytes(b"MOCK_PREFETCH_SRA")
""",
            )
            _write_executable(
                fake_bin / "fasterq-dump",
                f"""#!/usr/bin/env python3
import json, sys
from pathlib import Path
args = sys.argv[1:]
Path({str(fasterq_log)!r}).write_text(json.dumps(args), encoding="utf-8")
out_dir = Path(args[args.index("--outdir") + 1])
(out_dir / "SRR400001_1.fastq").write_text("@r1/1\\nACGT\\n+\\nIIII\\n", encoding="utf-8")
""",
            )

            srv.routes_text["/ena/filereport"] = (200, "", "text/plain")
            srv.routes_bytes["/sra/SRR400001/SRR400001"] = (404, b"missing", "text/plain")

            env = os.environ.copy()
            env["PATH"] = f"{fake_bin}{os.pathsep}{env.get('PATH', '')}"

            proc = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(SCRIPT_PATH),
                    "--accessions",
                    "SRR400001",
                    "--outdir",
                    str(outdir),
                    "--source_priority",
                    "ena_first",
                    "--max_retries",
                    "1",
                    "--retry_base_delay",
                    "0",
                    "--ena_api_base",
                    f"{srv.base_url}/ena",
                    "--aws_s3_base",
                    f"{srv.base_url}/sra",
                ],
                env=env,
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)

            pf_args = json.loads(prefetch_log.read_text(encoding="utf-8"))
            self.assertIn("--max-size", pf_args)
            self.assertEqual(pf_args[pf_args.index("--max-size") + 1], "u")
            self.assertIn("--resume", pf_args)
            self.assertEqual(pf_args[pf_args.index("--resume") + 1], "yes")

            manifest = json.loads((outdir / "download_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(manifest["runs"][0]["source_used"], "ncbi_prefetch")
            self.assertTrue((outdir / "SRR400001_1.fastq.gz").is_file())
            self.assertEqual(list(outdir.rglob("*.sra*")), [])

    def test_05_gse_accession_resolution_via_ncbi_eutils_to_ena(self):
        r1 = _make_fastq_gz("gse_read1", "GGGGAAAA", "IIIIIIII")

        with _MockBioServer() as srv, tempfile.TemporaryDirectory() as tmp:
            outdir = Path(tmp) / "out"
            srv.routes_text["/eutils/esearch.fcgi"] = (
                200,
                json.dumps({"esearchresult": {"idlist": ["200123456"]}}),
                "application/json",
            )
            srv.routes_text["/eutils/esummary.fcgi"] = (
                200,
                json.dumps(
                    {
                        "result": {
                            "uids": ["200123456"],
                            "200123456": {
                                "accession": "GSE123456",
                                "bioproject": "PRJNA555555",
                                "extrelations": [
                                    {"relationtype": "SRA", "targetobject": "SRP555555"}
                                ],
                            },
                        }
                    }
                ),
                "application/json",
            )
            srv.routes_bytes["/vol1/fastq/SRR555001.fastq.gz"] = (200, r1, "application/gzip")
            tsv = _ena_filereport_tsv(
                [
                    {
                        "run_accession": "SRR555001",
                        "experiment_accession": "SRX555001",
                        "study_accession": "SRP555555",
                        "sample_accession": "SRS555001",
                        "sample_title": "gse_sample_1",
                        "library_layout": "SINGLE",
                        "library_strategy": "RNA-Seq",
                        "fastq_ftp": f"{srv.base_url}/vol1/fastq/SRR555001.fastq.gz",
                        "fastq_bytes": str(len(r1)),
                        "fastq_md5": _md5_bytes(r1),
                    }
                ]
            )
            srv.routes_text["/ena/filereport"] = (200, tsv, "text/tab-separated-values")

            proc = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(SCRIPT_PATH),
                    "--accessions",
                    "GSE123456",
                    "--outdir",
                    str(outdir),
                    "--ncbi_eutils_base",
                    f"{srv.base_url}/eutils",
                    "--ena_api_base",
                    f"{srv.base_url}/ena",
                    "--retry_base_delay",
                    "0",
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual((outdir / "SRR555001.fastq.gz").read_bytes(), r1)
            manifest = json.loads((outdir / "download_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(manifest["succeeded"], 1)
            self.assertEqual(manifest["runs"][0]["run_accession"], "SRR555001")
            self.assertEqual(manifest["runs"][0]["study_accession"], "SRP555555")

    def test_06_idempotent_reuse_from_existing_dir_zero_http_download(self):
        r1 = _make_fastq_gz("cached1", "ATCGATCG", "IIIIIIII")
        r2 = _make_fastq_gz("cached2", "TAGCTAGC", "IIIIIIII")

        with _MockBioServer() as srv, tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            existing_dir = tmp_path / "cache"
            existing_dir.mkdir()
            outdir = tmp_path / "out"

            (existing_dir / "SRR600001_1.fastq.gz").write_bytes(r1)
            (existing_dir / "SRR600001_2.fastq.gz").write_bytes(r2)

            srv.routes_bytes["/vol1/fastq/SRR600001_1.fastq.gz"] = (500, b"boom", "text/plain")
            srv.routes_bytes["/vol1/fastq/SRR600001_2.fastq.gz"] = (500, b"boom", "text/plain")
            tsv = _ena_filereport_tsv(
                [
                    {
                        "run_accession": "SRR600001",
                        "library_layout": "PAIRED",
                        "fastq_ftp": f"{srv.base_url}/vol1/fastq/SRR600001_1.fastq.gz;{srv.base_url}/vol1/fastq/SRR600001_2.fastq.gz",
                        "fastq_bytes": f"{len(r1)};{len(r2)}",
                        "fastq_md5": f"{_md5_bytes(r1)};{_md5_bytes(r2)}",
                    }
                ]
            )
            srv.routes_text["/ena/filereport"] = (200, tsv, "text/tab-separated-values")

            proc = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(SCRIPT_PATH),
                    "--accessions",
                    "SRR600001",
                    "--existing_dir",
                    str(existing_dir),
                    "--outdir",
                    str(outdir),
                    "--ena_api_base",
                    f"{srv.base_url}/ena",
                    "--retry_base_delay",
                    "0",
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            self.assertEqual((outdir / "SRR600001_1.fastq.gz").read_bytes(), r1)
            self.assertEqual((outdir / "SRR600001_2.fastq.gz").read_bytes(), r2)

            fq_hits = [r for r in srv.requests_log if "/vol1/fastq/" in r["path_only"]]
            self.assertEqual(fq_hits, [])

            manifest = json.loads((outdir / "download_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(manifest["succeeded"], 0)
            self.assertEqual(manifest["reused"], 1)
            self.assertEqual(manifest["failed"], 0)
            self.assertEqual(manifest["runs"][0]["status"], "reused")
            self.assertEqual(manifest["runs"][0]["source_used"], "existing_dir")

    def test_07_concurrency_clamping_lock_safety_and_accessions_file_headers(self):
        mod = _load_script_module()
        self.assertEqual(mod.clamp_max_concurrent(-5), 1)
        self.assertEqual(mod.clamp_max_concurrent(0), 1)
        self.assertEqual(mod.clamp_max_concurrent(3), 3)
        self.assertEqual(mod.clamp_max_concurrent(16), 4)
        self.assertEqual(mod.normalize_ena_url("ftp.sra.ebi.ac.uk/vol1/fastq/SRR1.fastq.gz"), "https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR1.fastq.gz")
        self.assertEqual(mod.normalize_ena_url("ftp://ftp.sra.ebi.ac.uk/vol1/a.fastq.gz"), "https://ftp.sra.ebi.ac.uk/vol1/a.fastq.gz")
        self.assertEqual(mod.normalize_ena_url("http://127.0.0.1:8000/a.fastq.gz"), "http://127.0.0.1:8000/a.fastq.gz")

        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            csv_file = tmp_path / "accs.csv"
            csv_file.write_text(
                "# comment line\nrun_accession,condition\nSRR700001,ctrl\nSRR700002,treat\n",
                encoding="utf-8",
            )
            parsed = mod.parse_accessions("SRR700001, ERR700003, SRA800004", str(csv_file))
            self.assertEqual(parsed, ["SRR700001", "ERR700003", "SRA800004", "SRR700002"])

            # Single-column CSV with header (pandas .to_csv(index=False) / SRA Run Selector)
            single_col = tmp_path / "single_col.csv"
            single_col.write_text("run_accession\nSRR700010\n\"ERR700011\"\n", encoding="utf-8")
            self.assertEqual(mod.parse_accessions("", str(single_col)), ["SRR700010", "ERR700011"])

            # Multi-column CSV with geo_accession header
            geo_csv = tmp_path / "geo.csv"
            geo_csv.write_text("geo_accession,group\nGSE123456,case\nGSM4432381,ctrl\n", encoding="utf-8")
            self.assertEqual(mod.parse_accessions("", str(geo_csv)), ["GSE123456", "GSM4432381"])

            # Verify per-run advisory file lock serializes concurrent writers cleanly
            locks_dir = tmp_path / ".locks"
            events: list[str] = []

            def worker(label: str):
                with mod.run_file_lock(locks_dir, "SRR700001"):
                    events.append(f"enter:{label}")
                    import time
                    time.sleep(0.05)
                    events.append(f"exit:{label}")

            t1 = threading.Thread(target=worker, args=("A",))
            t2 = threading.Thread(target=worker, args=("B",))
            t1.start()
            t2.start()
            t1.join()
            t2.join()
            self.assertEqual(len(events), 4)
            self.assertEqual(events[0].split(":")[1], events[1].split(":")[1])
            self.assertEqual(events[2].split(":")[1], events[3].split(":")[1])

    def test_08_wrapper_contract_fetchngs_v2_and_sibling_differentiation(self):
        self.assertTrue(os.access(SCRIPT_PATH, os.X_OK), "fetch_sra_fastq.py must be executable")

        allowed_keys = {"id", "name", "summary", "params", "outputs"}
        sibling_wrappers = {
            "fetchngs": FETCHNGS_DIR / "wrapper/wrapper.yaml",
            "sra_fastq_fetch": WRAPPER_DIR / "wrapper/wrapper.yaml",
            "pysradb": REPO_ROOT / "resources/wrappers/modules/local/pysradb/wrapper/wrapper.yaml",
            "reference_genome_fetch": REPO_ROOT / "resources/wrappers/modules/local/reference_genome_fetch/wrapper/wrapper.yaml",
            "sratools_subworkflow": REPO_ROOT / "resources/wrappers/subworkflows/nf-core/fastq_download_prefetch_fasterqdump_sratools/wrapper/wrapper.yaml",
            "fastqdl": REPO_ROOT / "resources/wrappers/modules/nf-core/fastqdl/wrapper/wrapper.yaml",
            "geofetch": REPO_ROOT / "resources/wrappers/modules/nf-core/geofetch/wrapper/wrapper.yaml",
        }

        summaries: dict[str, str] = {}
        for label, wy_path in sibling_wrappers.items():
            text = wy_path.read_text(encoding="utf-8")
            keys = set(_top_yaml_keys(text))
            self.assertEqual(keys, allowed_keys, f"{label}: invalid top-level keys {keys}")
            name = _yaml_scalar(text, "name")
            summary = _yaml_scalar(text, "summary")
            self.assertGreaterEqual(len(name), 1, f"{label}: empty name")
            self.assertLessEqual(len(name), 80, f"{label}: name > 80 chars ({len(name)})")
            self.assertGreaterEqual(len(summary), 1, f"{label}: empty summary")
            self.assertLessEqual(len(summary), 300, f"{label}: summary > 300 chars ({len(summary)})")
            summaries[label] = summary

        # Verify sra_fastq_fetch main.nf isolates staged inputs via stageAs
        sra_main_nf = (WRAPPER_DIR / "main.nf").read_text(encoding="utf-8")
        self.assertIn("stageAs: 'inputs_acc/*'", sra_main_nf)
        self.assertIn("stageAs: 'inputs_existing_dir'", sra_main_nf)

        # Verify params.json validity for sra_fastq_fetch v1.1.0
        params_json = json.loads((WRAPPER_DIR / "wrapper/params.json").read_text(encoding="utf-8"))
        self.assertEqual(params_json["source_priority"], "ena_first")
        self.assertEqual(params_json["target_pipeline"], "generic")
        self.assertEqual(params_json["strandedness"], "auto")
        self.assertEqual(params_json["sample_id_by"], "sample")
        self.assertEqual(params_json["path_mode"], "absolute")
        self.assertEqual(params_json["max_concurrent"], 2)
        self.assertTrue(params_json["include_technical"])
        self.assertEqual(params_json["publish_mode"], "symlink")

        # Verify nf-core/fetchngs v2.0.0 wrapper structure, output paths, and clean params.json
        fetchngs_wy_text = (FETCHNGS_DIR / "wrapper/wrapper.yaml").read_text(encoding="utf-8")
        self.assertEqual(_yaml_scalar(fetchngs_wy_text, "id"), "nf-core/workflows/fetchngs")
        self.assertIn("${outdir}/ngs/samplesheet/multiqc_config.yml", fetchngs_wy_text)
        self.assertNotIn("ngs/multiqc_config", fetchngs_wy_text)

        fetchngs_params = json.loads((FETCHNGS_DIR / "wrapper/params.json").read_text(encoding="utf-8"))
        self.assertIsNone(fetchngs_params["input"])
        self.assertIsNone(fetchngs_params["config_profile_name"])
        self.assertEqual(fetchngs_params["download_method"], "ftp")
        self.assertEqual(fetchngs_params["proteomics_file_categories"], "RAW")
        self.assertFalse(fetchngs_params["skip_download"])

        for req_asset in (
            FETCHNGS_DIR / "wrapper/main.nf",
            FETCHNGS_DIR / "wrapper/nextflow.config",
            FETCHNGS_DIR / "wrapper/nextflow_schema.json",
            FETCHNGS_DIR / "wrapper/dag.mmd",
            FETCHNGS_DIR / "wrapper/assets/schema_input.json",
            FETCHNGS_DIR / "wrapper/assets/schema_sample_names.json",
        ):
            self.assertTrue(req_asset.is_file(), f"Missing fetchngs wrapper asset: {req_asset}")
        self.assertEqual(list(FETCHNGS_DIR.rglob("*.nf.test*")), [])
        self.assertEqual(list(FETCHNGS_DIR.rglob("*.pyc")), [])

        for nf_cfg in (
            WRAPPER_DIR / "wrapper/nextflow.config",
            REPO_ROOT / "resources/wrappers/modules/local/reference_genome_fetch/wrapper/nextflow.config",
        ):
            cfg_text = nf_cfg.read_text(encoding="utf-8")
            self.assertIn(
                "-v ${projectDir}/..:${projectDir}/..:ro",
                cfg_text,
                f"Missing Docker moduleDir bind mount in {nf_cfg}",
            )

        self.assertIn("pride", summaries["fetchngs"].lower())
        self.assertIn("local/modules/sra-fastq-fetch", summaries["fetchngs"])
        self.assertIn("not for genome assemblies", summaries["sra_fastq_fetch"].lower())
        self.assertIn("nf-core/workflows/fetchngs", summaries["sra_fastq_fetch"])
        self.assertIn("metadata lookup only", summaries["pysradb"].lower())
        self.assertIn("local/modules/sra-fastq-fetch", summaries["pysradb"])
        self.assertIn("not for sequencing reads", summaries["reference_genome_fetch"].lower())
        self.assertNotIn("fastq", summaries["reference_genome_fetch"].lower())
        self.assertNotIn("sra", summaries["reference_genome_fetch"].lower())
        self.assertIn("dbgap", summaries["sratools_subworkflow"].lower())
        self.assertIn("local/modules/sra-fastq-fetch", summaries["sratools_subworkflow"])
        self.assertIn("single-accession", summaries["fastqdl"].lower())
        self.assertIn("local/modules/sra-fastq-fetch", summaries["fastqdl"])
        self.assertIn("pep", summaries["geofetch"].lower())
        self.assertIn("local/modules/sra-fastq-fetch", summaries["geofetch"])

    def test_09_10x_three_file_index_skip_pairing_and_single_pass_multimember_gzip(self):
        mod = _load_script_module()
        with tempfile.TemporaryDirectory() as tmp:
            outdir = Path(tmp)
            i1_bytes = gzip.compress(b"@read1\nACGTACGT\n+\nIIIIIIII\n")
            r1_bytes = gzip.compress(b"@read1\n" + (b"A" * 28) + b"\n+\n" + (b"I" * 28) + b"\n")
            r2_part1 = gzip.compress(b"@read1\n" + (b"C" * 91) + b"\n+\n" + (b"I" * 91) + b"\n")
            r2_part2 = gzip.compress(b"@read2\n" + (b"G" * 91) + b"\n+\n" + (b"I" * 91) + b"\n")
            r2_bytes = r2_part1 + r2_part2

            (outdir / "SRR900001_1.fastq.gz").write_bytes(i1_bytes)
            (outdir / "SRR900001_2.fastq.gz").write_bytes(r1_bytes)
            (outdir / "SRR900001_3.fastq.gz").write_bytes(r2_bytes)

            fq1, fq2 = mod.pair_fastq_for_samplesheet(
                ["SRR900001_1.fastq.gz", "SRR900001_2.fastq.gz", "SRR900001_3.fastq.gz"],
                outdir=outdir,
            )
            self.assertEqual(fq1, "SRR900001_2.fastq.gz")
            self.assertEqual(fq2, "SRR900001_3.fastq.gz")

            md5_val, gz_ok = mod.verify_file_md5_and_gzip(
                outdir / "SRR900001_3.fastq.gz", verify_gzip=True
            )
            self.assertTrue(gz_ok)
            self.assertEqual(md5_val, _md5_bytes(r2_bytes))

    def test_10_content_length_truncation_resume_without_expected_bytes(self):
        mod = _load_script_module()
        payload = gzip.compress((b"@r\nACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIII\n") * 200)
        split_at = len(payload) // 2

        class _TruncateOnceHandler(http.server.BaseHTTPRequestHandler):
            calls = 0

            def log_message(self, format: str, *args: object) -> None:
                return

            def do_GET(self) -> None:
                _TruncateOnceHandler.calls += 1
                rng = self.headers.get("Range")
                if not rng:
                    self.send_response(200)
                    self.send_header("Content-Length", str(len(payload)))
                    self.end_headers()
                    self.wfile.write(payload[:split_at])
                    self.wfile.flush()
                    return
                m = re.match(r"bytes=(\d+)-$", rng)
                assert m is not None
                start = int(m.group(1))
                rest = payload[start:]
                self.send_response(206)
                self.send_header("Content-Range", f"bytes {start}-{len(payload) - 1}/{len(payload)}")
                self.send_header("Content-Length", str(len(rest)))
                self.end_headers()
                self.wfile.write(rest)

        class _FastThreadingHTTPServer(http.server.ThreadingHTTPServer):
            def server_bind(self):
                socketserver.TCPServer.server_bind(self)
                self.server_name = "127.0.0.1"
                self.server_port = self.server_address[1]

        httpd = _FastThreadingHTTPServer(("127.0.0.1", 0), _TruncateOnceHandler)
        port = httpd.server_address[1]
        t = threading.Thread(target=httpd.serve_forever, daemon=True)
        t.start()
        try:
            with tempfile.TemporaryDirectory() as tmp:
                part_path = Path(tmp) / "test.sra.part"
                size, md5_val = mod.download_file_resumable(
                    f"http://127.0.0.1:{port}/sra/SRR999/SRR999",
                    part_path,
                    expected_bytes=0,
                    expected_md5="",
                    verify_gzip=True,
                    max_retries=3,
                    retry_base_delay=0.0,
                )
                self.assertEqual(size, len(payload))
                self.assertEqual(md5_val, _md5_bytes(payload))
                self.assertEqual(part_path.read_bytes(), payload)
                self.assertGreaterEqual(_TruncateOnceHandler.calls, 2)
        finally:
            httpd.shutdown()
            httpd.server_close()

    def test_11_target_pipeline_samplesheets_validate_against_nfcore_schemas_and_checkers(self):
        mod = _load_script_module()
        with tempfile.TemporaryDirectory() as tmp:
            tmp_root = Path(tmp)
            outdir = tmp_root / "fastq_out"
            outdir.mkdir(parents=True, exist_ok=True)

            r1 = _make_fastq_gz("r1/1", "ACGTACGTACGTACGTACGTACGT", "IIIIIIIIIIIIIIIIIIIIIIII")
            r2 = _make_fastq_gz("r1/2", "TGCATGCATGCATGCATGCATGCA", "IIIIIIIIIIIIIIIIIIIIIIII")
            long_fq = _make_fastq_gz("ont1", "ACGT" * 50, "IIII" * 50)
            for acc in ("SRR800001", "SRR800002", "SRR800003"):
                (outdir / f"{acc}_1.fastq.gz").write_bytes(r1)
                (outdir / f"{acc}_2.fastq.gz").write_bytes(r2)
            (outdir / "SRR800004.fastq.gz").write_bytes(long_fq)

            paired_results = [
                {
                    "run_accession": "SRR800001",
                    "experiment_accession": "SRX800001",
                    "study_accession": "SRP800001",
                    "sample_accession": "SRS800001",
                    "sample_name": "123-ctrl.rep#1",
                    "library_layout": "PAIRED",
                    "library_strategy": "RNA-Seq",
                    "instrument_platform": "ILLUMINA",
                    "status": "succeeded",
                    "source_used": "ena_https",
                    "fastq_files": ["SRR800001_1.fastq.gz", "SRR800001_2.fastq.gz"],
                    "files": [],
                    "total_bytes": len(r1) + len(r2),
                },
                {
                    "run_accession": "SRR800002",
                    "experiment_accession": "SRX800001",
                    "study_accession": "SRP800001",
                    "sample_accession": "SRS800001",
                    "sample_name": "123-ctrl.rep#1",
                    "library_layout": "PAIRED",
                    "library_strategy": "RNA-Seq",
                    "instrument_platform": "ILLUMINA",
                    "status": "succeeded",
                    "source_used": "ena_https",
                    "fastq_files": ["SRR800002_1.fastq.gz", "SRR800002_2.fastq.gz"],
                    "files": [],
                    "total_bytes": len(r1) + len(r2),
                },
                {
                    "run_accession": "SRR800003",
                    "experiment_accession": "SRX800002",
                    "study_accession": "SRP800001",
                    "sample_accession": "SRS800002",
                    "sample_name": "treat-rep2",
                    "library_layout": "PAIRED",
                    "library_strategy": "RNA-Seq",
                    "instrument_platform": "DNBSEQ",
                    "status": "succeeded",
                    "source_used": "ena_https",
                    "fastq_files": ["SRR800003_1.fastq.gz", "SRR800003_2.fastq.gz"],
                    "files": [],
                    "total_bytes": len(r1) + len(r2),
                },
            ]

            schema_map = {
                "rnaseq": REPO_ROOT / "resources/wrappers/workflows/nf-core/rna-seq/assets/schema_input.json",
                "rna-seq": REPO_ROOT / "resources/wrappers/workflows/nf-core/rna-seq/assets/schema_input.json",
                "rnafusion": REPO_ROOT / "resources/wrappers/workflows/nf-core/rnafusion/assets/schema_input.json",
                "scrnaseq": REPO_ROOT / "resources/wrappers/workflows/nf-core/scrnaseq/assets/schema_input.json",
                "sarek": REPO_ROOT / "resources/wrappers/workflows/nf-core/sarek/assets/schema_input.json",
                "atacseq": REPO_ROOT / "resources/wrappers/workflows/nf-core/atacseq/assets/schema_input.json",
                "chipseq": REPO_ROOT / "resources/wrappers/workflows/nf-core/chipseq/assets/schema_input.json",
                "methylseq": REPO_ROOT / "resources/wrappers/workflows/nf-core/methylseq/assets/schema_input.json",
                "ampliseq": REPO_ROOT / "resources/wrappers/workflows/nf-core/ampliseq/assets/schema_input.json",
                "taxprofiler": REPO_ROOT / "resources/wrappers/workflows/nf-core/taxprofiler/assets/schema_input.json",
            }

            for target, schema_path in schema_map.items():
                mod.write_outputs(
                    outdir,
                    paired_results,
                    source_priority="ena_first",
                    max_concurrent=2,
                    threads=2,
                    include_technical=True,
                    verify_gzip=True,
                    target_pipeline=target,
                    strandedness="auto",
                    sample_id_by="alias" if target == "ampliseq" else "sample",
                    path_mode="absolute",
                )
                validated = _validate_samplesheet_against_nfcore_schema(
                    outdir / "samplesheet.csv", schema_path
                )
                self.assertEqual(len(validated), 3)
                if target == "rnafusion":
                    self.assertTrue(all(r["strandedness"] == "unknown" for r in validated))
                    self.assertEqual(len({r["sample"] for r in validated}), 3)
                elif target in ("rnaseq", "rna-seq"):
                    self.assertEqual([r["sample"] for r in validated], ["SRS800001", "SRS800001", "SRS800002"])
                elif target == "ampliseq":
                    for r in validated:
                        self.assertRegex(r["sample"], r"^[a-zA-Z][a-zA-Z0-9_]+$")
                elif target in ("atacseq", "chipseq"):
                    # Execute the real vendored nf-core check_samplesheet.py runtime script
                    # using bare output filename in cwd (matching Nextflow INPUT_CHECK)
                    checker = REPO_ROOT / f"resources/wrappers/workflows/nf-core/{target}/bin/check_samplesheet.py"
                    checked_name = f"checked_{target}.csv"
                    chk_proc = subprocess.run(
                        [sys.executable, "-B", str(checker), str(outdir / "samplesheet.csv"), checked_name],
                        cwd=str(tmp_root),
                        capture_output=True,
                        text=True,
                        check=False,
                    )
                    self.assertEqual(
                        chk_proc.returncode,
                        0,
                        f"{target} check_samplesheet.py failed: {chk_proc.stdout} {chk_proc.stderr}",
                    )
                    self.assertTrue((tmp_root / checked_name).is_file())

            # Test nf-core/mag with mixed platforms (ILLUMINA + DNBSEQ + PACBIO_SMRT in SRP800001):
            # group must partition by platform so binning_map_mode='group' never crashes
            mag_results = paired_results + [
                {
                    "run_accession": "SRR800004",
                    "experiment_accession": "SRX800004",
                    "study_accession": "SRP800001",
                    "sample_accession": "SRS800001",
                    "sample_name": "ont_long",
                    "library_layout": "SINGLE",
                    "library_strategy": "WGS",
                    "instrument_platform": "PACBIO_SMRT",
                    "status": "succeeded",
                    "source_used": "ena_https",
                    "fastq_files": ["SRR800004.fastq.gz"],
                    "files": [],
                    "total_bytes": len(long_fq),
                }
            ]
            mod.write_outputs(
                outdir,
                mag_results,
                source_priority="ena_first",
                max_concurrent=2,
                threads=2,
                include_technical=True,
                verify_gzip=True,
                target_pipeline="mag",
            )
            mag_rows = _validate_samplesheet_against_nfcore_schema(
                outdir / "samplesheet.csv",
                REPO_ROOT / "resources/wrappers/workflows/nf-core/mag/assets/schema_input.json",
            )
            self.assertEqual(len(mag_rows), 4)
            self.assertEqual(mag_rows[0]["group"], "SRP800001_ILLUMINA")
            self.assertEqual(mag_rows[2]["group"], "SRP800001_DNBSEQ")
            self.assertEqual(mag_rows[3]["group"], "SRP800001_PACBIO_HIFI")
            self.assertEqual(mag_rows[3]["long_reads_platform"], "PACBIO_HIFI")
            self.assertNotIn("short_reads_1", mag_rows[3])

            # Uniform single-platform mag study preserves clean study_accession group
            mod.write_outputs(
                outdir,
                paired_results[:2],
                source_priority="ena_first",
                max_concurrent=2,
                threads=2,
                include_technical=True,
                verify_gzip=True,
                target_pipeline="mag",
            )
            uniform_mag = _validate_samplesheet_against_nfcore_schema(
                outdir / "samplesheet.csv",
                REPO_ROOT / "resources/wrappers/workflows/nf-core/mag/assets/schema_input.json",
            )
            self.assertTrue(all(r["group"] == "SRP800001" for r in uniform_mag))

            # Test taxprofiler
            mod.write_outputs(
                outdir,
                paired_results,
                source_priority="ena_first",
                max_concurrent=2,
                threads=2,
                include_technical=True,
                verify_gzip=True,
                target_pipeline="taxprofiler",
            )
            with (outdir / "samplesheet.csv").open("r", encoding="utf-8") as fh:
                tp_rows = list(csv.DictReader(fh))
            self.assertEqual(
                list(tp_rows[0].keys()),
                ["sample", "run_accession", "instrument_platform", "fastq_1", "fastq_2", "fasta"],
            )
            self.assertEqual(tp_rows[2]["instrument_platform"], "DNBSEQ")

    def test_12_edge_cases_mixed_endedness_sarek_patient_atomic_symlink_and_paired_cache(self):
        mod = _load_script_module()
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            work_dir = tmp_path / "work_stage"
            work_dir.mkdir()
            pub_dir = "/published/results/sra_fastq"

            # 1. Published dir & basename modes
            synthetic = [
                {
                    "run_accession": "SRR910001",
                    "experiment_accession": "SRX910001",
                    "study_accession": "SRP910001",
                    "sample_accession": "SRS910001",
                    "sample_name": "Tumor",
                    "instrument_platform": "ILLUMINA",
                    "status": "succeeded",
                    "fastq_files": ["SRR910001_1.fastq.gz", "SRR910001_2.fastq.gz"],
                }
            ]
            cols, rows, _ = mod.build_samplesheet_rows(
                synthetic,
                outdir=work_dir,
                target_pipeline="rnaseq",
                strandedness="reverse",
                sample_id_by="run",
                path_mode="absolute",
                samplesheet_fastq_dir=pub_dir,
            )
            self.assertEqual(cols, ["sample", "fastq_1", "fastq_2", "strandedness"])
            self.assertEqual(
                rows,
                [
                    {
                        "sample": "SRR910001",
                        "fastq_1": "/published/results/sra_fastq/SRR910001_1.fastq.gz",
                        "fastq_2": "/published/results/sra_fastq/SRR910001_2.fastq.gz",
                        "strandedness": "reverse",
                    }
                ],
            )

            # 2. Mixed single-end + paired-end runs under the same BioSample SRS910001
            mixed_se_pe = synthetic + [
                {
                    "run_accession": "SRR910002",
                    "experiment_accession": "SRX910002",
                    "study_accession": "SRP910001",
                    "sample_accession": "SRS910001",
                    "sample_name": "Tumor",
                    "instrument_platform": "ILLUMINA",
                    "status": "succeeded",
                    "fastq_files": ["SRR910002.fastq.gz"],
                }
            ]
            _, mixed_rows, _ = mod.build_samplesheet_rows(
                mixed_se_pe,
                outdir=work_dir,
                target_pipeline="rnaseq",
                sample_id_by="sample",
                path_mode="basename",
            )
            self.assertEqual([r["sample"] for r in mixed_rows], ["SRS910001_PE", "SRS910001_SE"])

            # 3. sarek multi-patient alias collision ("Tumor" shared by SRS910001 and SRS910002)
            sarek_collision = synthetic + [
                {
                    "run_accession": "SRR910003",
                    "experiment_accession": "SRX910003",
                    "study_accession": "SRP910001",
                    "sample_accession": "SRS910002",
                    "sample_name": "Tumor",
                    "instrument_platform": "ILLUMINA",
                    "status": "succeeded",
                    "fastq_files": ["SRR910003_1.fastq.gz", "SRR910003_2.fastq.gz"],
                }
            ]
            _, sarek_rows, _ = mod.build_samplesheet_rows(
                sarek_collision,
                outdir=work_dir,
                target_pipeline="sarek",
                sample_id_by="alias",
                path_mode="basename",
            )
            self.assertEqual(sarek_rows[0]["patient"], "SRS910001")
            self.assertEqual(sarek_rows[1]["patient"], "SRS910002")
            self.assertNotEqual(sarek_rows[0]["sample"], sarek_rows[1]["sample"])

            # 4. Atomic output write must replace symlink rather than mutating symlink target
            cached_work_csv = tmp_path / "old_work_samplesheet.csv"
            cached_work_csv.write_text("OLD_IMMUTABLE_WORK_CACHE\n", encoding="utf-8")
            (work_dir / "samplesheet.csv").symlink_to(cached_work_csv)
            mod.write_outputs(
                work_dir,
                synthetic,
                source_priority="ena_first",
                max_concurrent=1,
                threads=1,
                include_technical=True,
                verify_gzip=True,
                target_pipeline="generic",
                path_mode="basename",
            )
            self.assertFalse((work_dir / "samplesheet.csv").is_symlink())
            self.assertEqual(cached_work_csv.read_text(encoding="utf-8"), "OLD_IMMUTABLE_WORK_CACHE\n")

            # 5. Generic cache reuse rejects half-downloaded PAIRED run (only _1.fastq.gz present)
            half_dir = tmp_path / "half_cache"
            half_dir.mkdir()
            (half_dir / "SRR920001_1.fastq.gz").write_bytes(_make_fastq_gz("r1", "ACGT", "IIII"))
            half_run = mod.RunRecord(run_accession="SRR920001", library_layout="PAIRED")
            self.assertIsNone(
                mod.find_reusable_files(
                    half_run, outdir=work_dir, existing_dir=half_dir, verify_gzip=True
                )
            )
            (half_dir / "SRR920001_2.fastq.gz").write_bytes(_make_fastq_gz("r2", "TGCA", "IIII"))
            reused = mod.find_reusable_files(
                half_run, outdir=work_dir, existing_dir=half_dir, verify_gzip=True
            )
            self.assertIsNotNone(reused)
            self.assertEqual(len(reused[1]), 2)

    def test_13_gsm_accession_never_leaks_to_whole_bioproject_and_falls_back_to_elink(self):
        r1 = _make_fastq_gz("gsm_read1", "CCCCGGGG", "IIIIIIII")

        with _MockBioServer() as srv, tempfile.TemporaryDirectory() as tmp:
            outdir = Path(tmp) / "out_gsm"
            srv.routes_text["/eutils/esearch.fcgi"] = (
                200,
                json.dumps({"esearchresult": {"idlist": ["304432381"]}}),
                "application/json",
            )
            # GDS esummary for GSM lists parent bioproject PRJNA999999 without inline SRX
            srv.routes_text["/eutils/esummary.fcgi?db=gds&id=304432381&retmode=json"] = (
                200,
                json.dumps(
                    {
                        "result": {
                            "uids": ["304432381"],
                            "304432381": {
                                "accession": "GSM4432381",
                                "entrytype": "GSM",
                                "bioproject": "PRJNA999999",
                                "extrelations": [],
                            },
                        }
                    }
                ),
                "application/json",
            )
            srv.routes_text["/eutils/elink.fcgi"] = (
                200,
                json.dumps(
                    {
                        "linksets": [
                            {"linksetdbs": [{"links": ["990001"]}]}
                        ]
                    }
                ),
                "application/json",
            )
            srv.routes_text["/eutils/esummary.fcgi?db=sra&id=990001&retmode=json"] = (
                200,
                json.dumps(
                    {
                        "result": {
                            "uids": ["990001"],
                            "990001": {
                                "runs": '<Run acc="SRR990001" total_spots="1"/>',
                                "expxml": '<Experiment acc="SRX990001"/>',
                            },
                        }
                    }
                ),
                "application/json",
            )
            # If PRJNA999999 were queried on ENA, fail the test by returning 500
            srv.routes_text["/ena/filereport?accession=PRJNA999999&result=read_run&fields=" + urllib.parse.quote(_load_script_module().ENA_FILEREPORT_FIELDS) + "&format=tsv"] = (
                500,
                "MUST_NOT_QUERY_WHOLE_BIOPROJECT_FOR_SINGLE_GSM",
                "text/plain",
            )
            srv.routes_bytes["/vol1/fastq/SRR990001.fastq.gz"] = (200, r1, "application/gzip")
            srv.routes_text["/ena/filereport"] = (
                200,
                _ena_filereport_tsv(
                    [
                        {
                            "run_accession": "SRR990001",
                            "experiment_accession": "SRX990001",
                            "study_accession": "SRP999999",
                            "sample_accession": "SRS990001",
                            "library_layout": "SINGLE",
                            "fastq_ftp": f"{srv.base_url}/vol1/fastq/SRR990001.fastq.gz",
                            "fastq_bytes": str(len(r1)),
                            "fastq_md5": _md5_bytes(r1),
                        }
                    ]
                ),
                "text/tab-separated-values",
            )

            proc = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(SCRIPT_PATH),
                    "--accessions",
                    "GSM4432381",
                    "--outdir",
                    str(outdir),
                    "--ncbi_eutils_base",
                    f"{srv.base_url}/eutils",
                    "--ena_api_base",
                    f"{srv.base_url}/ena",
                    "--retry_base_delay",
                    "0",
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr)
            ena_queries = [
                r["query"] for r in srv.requests_log if r["path_only"] == "/ena/filereport"
            ]
            self.assertEqual(len(ena_queries), 1)
            self.assertIn("accession=SRR990001", ena_queries[0])
            self.assertNotIn("PRJNA999999", ena_queries[0])

    def test_14_nextflow_26_parser_cpu_bounds_and_fasterq_precheck(self):
        # RT-1: Nextflow 26.10 strict parser rejects inner `def sq = { s -> ... }` invoked via sq(...)
        main_nf = (WRAPPER_DIR / "main.nf").read_text(encoding="utf-8")
        self.assertIn("def sq(s)", main_nf)
        self.assertNotIn("def sq             = {", main_nf)
        self.assertNotRegex(main_nf, r"def\s+sq\s*=\s*\{")

        # RT-2: wrapper/nextflow.config must bound default CPUs to host availableProcessors()
        nf_cfg = (WRAPPER_DIR / "wrapper/nextflow.config").read_text(encoding="utf-8")
        self.assertIn("Runtime.runtime.availableProcessors()", nf_cfg)

        # RT-3: shared utils_nfcore_pipeline must decode versions.yml safely as UTF-8
        utils_nf = (
            REPO_ROOT
            / "resources/wrappers/subworkflows/nf-core/utils_nfcore_pipeline/main.nf"
        ).read_text(encoding="utf-8")
        self.assertIn("StandardCharsets.UTF_8", utils_nf)

        # RT-4: fetch_via_aws_s3 must fail fast BEFORE making any HTTP download of .sra when fasterq-dump is absent
        import unittest.mock

        mod = _load_script_module()
        with tempfile.TemporaryDirectory() as tmp:
            orig_path = os.environ.get("PATH", "")
            empty_bin = Path(tmp) / "empty_bin"
            empty_bin.mkdir()
            os.environ["PATH"] = str(empty_bin)
            try:
                with unittest.mock.patch(
                    "urllib.request.urlopen",
                    side_effect=AssertionError(
                        "aws_s3 must not open HTTP connection before checking fasterq-dump"
                    ),
                ):
                    with self.assertRaises(FileNotFoundError):
                        mod.fetch_via_aws_s3(
                            mod.RunRecord(run_accession="SRR999111"),
                            outdir=Path(tmp) / "out",
                            aws_s3_base=mod.DEFAULT_AWS_S3_BASE,
                            threads=1,
                            include_technical=True,
                            verify_gzip=True,
                            max_retries=1,
                            retry_base_delay=0.0,
                            timeout=5.0,
                        )
            finally:
                os.environ["PATH"] = orig_path


if __name__ == "__main__":
    unittest.main()
