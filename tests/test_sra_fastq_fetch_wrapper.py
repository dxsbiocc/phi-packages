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


REPO_ROOT = Path(__file__).resolve().parents[1]
WRAPPER_DIR = REPO_ROOT / "resources/wrappers/modules/local/sra_fastq_fetch"
SCRIPT_PATH = WRAPPER_DIR / "bin/fetch_sra_fastq.py"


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
            self.assertEqual((outdir / "SRR100001_1.fastq.gz").read_bytes(), r1)
            self.assertEqual((outdir / "SRR100001_2.fastq.gz").read_bytes(), r2)

            with (outdir / "samplesheet.csv").open("r", encoding="utf-8") as fh:
                ss_rows = list(csv.DictReader(fh))
            self.assertEqual(
                ss_rows,
                [
                    {
                        "sample": "SRR100001",
                        "fastq_1": "SRR100001_1.fastq.gz",
                        "fastq_2": "SRR100001_2.fastq.gz",
                    }
                ],
            )

            with (outdir / "run_metadata.tsv").open("r", encoding="utf-8") as fh:
                meta_rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(len(meta_rows), 1)
            self.assertEqual(meta_rows[0]["source_used"], "ena_https")
            self.assertEqual(meta_rows[0]["status"], "succeeded")
            self.assertEqual(
                meta_rows[0]["fastq_files"], "SRR100001_1.fastq.gz;SRR100001_2.fastq.gz"
            )
            self.assertEqual(int(meta_rows[0]["total_bytes"]), len(r1) + len(r2))

            manifest = json.loads((outdir / "download_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(manifest["schema_version"], 1)
            self.assertEqual(manifest["succeeded"], 1)
            self.assertEqual(manifest["reused"], 0)
            self.assertEqual(manifest["failed"], 0)
            self.assertEqual(manifest["runs"][0]["files"][0]["md5"], _md5_bytes(r1))
            self.assertTrue(manifest["runs"][0]["files"][0]["gzip_ok"])

    def test_02_http_range_resume_from_existing_part_file(self):
        # Larger gzipped read payload so we can split mid-stream
        big_fq = ("@r1\n" + ("ACGT" * 200) + "\n+\n" + ("I" * 800) + "\n") * 20
        r1 = gzip.compress(big_fq.encode("utf-8"))
        split_at = len(r1) // 2
        self.assertGreater(split_at, 10)

        with _MockBioServer() as srv, tempfile.TemporaryDirectory() as tmp:
            outdir = Path(tmp) / "out"
            part_dir = outdir / ".tmp" / "SRR200001"
            part_dir.mkdir(parents=True, exist_ok=True)
            # Pre-seed half-downloaded .part file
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

            # Verify server actually received HTTP Range header starting at split_at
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

            # Mock fasterq-dump producing 3 10x-style FASTQ files when --include-technical is set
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

            # ENA returns HTTP 503 for fastq file; AWS S3 ODP returns mock .sra bytes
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

            # Verify fasterq-dump flags
            recorded_args = json.loads(fasterq_args_log.read_text(encoding="utf-8"))
            self.assertIn("--split-files", recorded_args)
            self.assertIn("--include-technical", recorded_args)

            # Verify all 3 gzipped FASTQs exist and decompress cleanly
            for idx in (1, 2, 3):
                gz_path = outdir / f"SRR300001_{idx}.fastq.gz"
                self.assertTrue(gz_path.is_file(), f"Missing {gz_path}")
                with gzip.open(gz_path, "rt", encoding="utf-8") as fh:
                    self.assertTrue(fh.read().startswith(f"@r1/{idx}\n"))

            # Verify temporary .sra and uncompressed .fastq files were immediately deleted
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

            # ENA returns empty for SRR400001; AWS S3 returns 404 -> falls back to ncbi_prefetch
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

            # Even though FASTQ URLs would return 500 if fetched, reuse must skip all downloads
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

            # Assert zero HTTP requests hit the FASTQ download paths
            fq_hits = [r for r in srv.requests_log if "/vol1/fastq/" in r["path_only"]]
            self.assertEqual(fq_hits, [])

            manifest = json.loads((outdir / "download_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(manifest["succeeded"], 0)
            self.assertEqual(manifest["reused"], 1)
            self.assertEqual(manifest["failed"], 0)
            self.assertEqual(manifest["runs"][0]["status"], "reused")
            self.assertEqual(manifest["runs"][0]["source_used"], "existing_dir")

    def test_07_concurrency_clamping_lock_safety_and_accessions_file(self):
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
            parsed = mod.parse_accessions("SRR700001, ERR700003", str(csv_file))
            self.assertEqual(parsed, ["SRR700001", "ERR700003", "SRR700002"])

            # Verify per-run advisory file lock serializes concurrent writers cleanly
            locks_dir = tmp_path / ".locks"
            events: list[str] = []

            def worker(label: str):
                with mod.run_file_lock(locks_dir, "SRR700001"):
                    events.append(f"enter:{label}")
                    # Hold briefly so second thread blocks on flock
                    import time
                    time.sleep(0.05)
                    events.append(f"exit:{label}")

            t1 = threading.Thread(target=worker, args=("A",))
            t2 = threading.Thread(target=worker, args=("B",))
            t1.start()
            t2.start()
            t1.join()
            t2.join()
            # Must not interleave enter:A, enter:B before exit
            self.assertEqual(len(events), 4)
            self.assertEqual(events[0].split(":")[1], events[1].split(":")[1])
            self.assertEqual(events[2].split(":")[1], events[3].split(":")[1])

    def test_08_wrapper_contract_docker_mount_and_sibling_differentiation(self):
        # Executable bit on helper script
        self.assertTrue(os.access(SCRIPT_PATH, os.X_OK), "fetch_sra_fastq.py must be executable")

        allowed_keys = {"id", "name", "summary", "params", "outputs"}
        sibling_wrappers = {
            "sra_fastq_fetch": WRAPPER_DIR / "wrapper/wrapper.yaml",
            "pysradb": REPO_ROOT / "resources/wrappers/modules/local/pysradb/wrapper/wrapper.yaml",
            "reference_genome_fetch": REPO_ROOT / "resources/wrappers/modules/local/reference_genome_fetch/wrapper/wrapper.yaml",
            "sratools_subworkflow": REPO_ROOT / "resources/wrappers/subworkflows/nf-core/fastq_download_prefetch_fasterqdump_sratools/wrapper/wrapper.yaml",
            "fastqdl": REPO_ROOT / "resources/wrappers/modules/nf-core/fastqdl/wrapper/wrapper.yaml",
            "geofetch": REPO_ROOT / "resources/wrappers/modules/nf-core/geofetch/wrapper/wrapper.yaml",
        }

        summaries: dict[str, str] = {}
        names: dict[str, str] = {}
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
            names[label] = name
            summaries[label] = summary

        # Verify params.json validity for sra_fastq_fetch
        params_json = json.loads((WRAPPER_DIR / "wrapper/params.json").read_text(encoding="utf-8"))
        self.assertEqual(params_json["source_priority"], "ena_first")
        self.assertEqual(params_json["max_concurrent"], 2)
        self.assertTrue(params_json["include_technical"])
        self.assertEqual(params_json["publish_mode"], "symlink")

        # Verify Docker ${projectDir}/.. mount present in both sra_fastq_fetch and reference_genome_fetch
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

        # Differentiation sanity checks across all 6 wrappers
        self.assertIn("not for genome assemblies", summaries["sra_fastq_fetch"].lower())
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
            # Simulate 10x Chromium 3-file archive: _1 = 8bp I1 index, _2 = 28bp R1 barcode+UMI, _3 = 91bp R2 cDNA
            i1_bytes = gzip.compress(b"@read1\nACGTACGT\n+\nIIIIIIII\n")
            r1_bytes = gzip.compress(b"@read1\n" + (b"A" * 28) + b"\n+\n" + (b"I" * 28) + b"\n")
            # Concatenate two gzip members (like pigz / bgzip) to verify multi-member streaming MD5+gzip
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
                    # Advertise full Content-Length, send only half, then close connection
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

        httpd = http.server.ThreadingHTTPServer(("127.0.0.1", 0), _TruncateOnceHandler)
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


if __name__ == "__main__":
    unittest.main()
