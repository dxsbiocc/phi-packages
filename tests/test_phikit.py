#!/usr/bin/env python3
"""Unit tests for the shared Phi runtime library (resources/lib/phikit).

Covers:
- F-01: phikit public API, bh_fdr parity with R p.adjust(method='BH'), envelope builder, gates
- B-03: streaming SHA-256 hashing, in-process + disk caching (single read across N artifacts),
        PHI_HASH_MAX_BYTES threshold with x-hash: 'skipped-large'
- B-06: all 6 contract-1.0.0 artifact kinds (figure, table, report, structure, molecule, network)
- W-05: UTF-8 safe read_text/write_text/open_text, replace_with_retry, UTF-8 stdout emit/fail
"""
from __future__ import annotations

import hashlib
import io
import json
import math
import os
import struct
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "resources" / "lib" / "phikit" / "python"))

import phikit
from phikit import (
    PreconditionError,
    assert_genome_build_match,
    assert_no_unmodeled_pseudoreplication,
    assert_value_semantics,
    audit_ancestry_equity,
    bh_fdr,
    clear_hash_cache,
    file_sha256,
    load_scientific_context,
    make_envelope,
    open_text,
    read_text,
    redact_secrets,
    redact_url,
    replace_with_retry,
    write_artifact,
    write_scientific_context,
    write_text,
)
from phikit import provenance as phikit_provenance

ARTIFACT_SCHEMA = json.loads(
    (REPO_ROOT / "docs" / "contracts" / "artifact.schema.json").read_text(encoding="utf-8")
)

try:
    import jsonschema
except ImportError:
    jsonschema = None


def _validate_descriptor(desc: dict) -> None:
    """Validate artifact descriptor against contract 1.0.0 (jsonschema + structural fallback)."""
    if jsonschema is not None:
        jsonschema.Draft202012Validator(ARTIFACT_SCHEMA).validate(desc)
    required = {"contractVersion", "kind", "file", "mediaType", "title", "provenance"}
    missing = required - set(desc)
    assert not missing, f"missing required fields: {missing}"
    assert desc["contractVersion"] == "1.0.0"
    assert desc["kind"] in {"figure", "table", "structure", "molecule", "network", "report"}
    allowed_top = set(ARTIFACT_SCHEMA["properties"])
    for key in desc:
        assert key in allowed_top or key.startswith("x-"), f"illegal top-level key: {key}"


def _minimal_png(width: int = 320, height: int = 240) -> bytes:
    ihdr = struct.pack(">IIBBBBB", width, height, 8, 2, 0, 0, 0)
    return b"\x89PNG\r\n\x1a\n" + struct.pack(">I", len(ihdr)) + b"IHDR" + ihdr + b"\x00\x00\x00\x00"


class TestPhikitArtifactsB06(unittest.TestCase):
    def setUp(self):
        clear_hash_cache()
        self.tmp = tempfile.TemporaryDirectory()
        self.work = Path(self.tmp.name)
        self.orig_cwd = Path.cwd()
        os.chdir(self.work)

    def tearDown(self):
        os.chdir(self.orig_cwd)
        self.tmp.cleanup()

    def test_all_six_artifact_kinds_conform_to_schema(self):
        cases = [
            ("plot.png", "figure", "image/png", _minimal_png(640, 480)),
            ("plot.svg", "figure", "image/svg+xml", b"<svg/>"),
            ("results.tsv", "table", "text/tab-separated-values", b"gene\tpadj\nTP53\t0.001\n"),
            ("summary.html", "report", "text/html", b"<html><body>OK</body></html>"),
            ("notes.md", "report", "text/markdown", b"# Report\n"),
            ("model.pdb", "structure", "chemical/x-pdb", b"ATOM      1  N   ALA A   1\n"),
            ("model.cif", "structure", "chemical/x-mmcif", b"data_model\n"),
            ("ligand.sdf", "molecule", "chemical/x-mdl-sdfile", b"mol\n$$$$\n"),
            ("ligand.mol2", "molecule", "chemical/x-mol2", b"@<TRIPOS>MOLECULE\n"),
            ("ppi.graphml", "network", "application/graphml+xml", b"<graphml/>"),
            ("ppi.gml", "network", "text/plain", b"graph [ ]\n"),
        ]
        for fname, exp_kind, exp_media, payload in cases:
            p = self.work / fname
            p.write_bytes(payload)
            kwargs = {"shape": (1, 2)} if exp_kind == "table" else {}
            write_artifact(
                p,
                "test_tool",
                f"Test {fname}",
                skill="test-skill",
                scientific_context={"genomeBuild": "GRCh38"},
                **kwargs,
            )
            desc = json.loads((self.work / f"{fname}.phi-artifact.json").read_text(encoding="utf-8"))
            _validate_descriptor(desc)
            self.assertEqual(desc["kind"], exp_kind)
            self.assertEqual(desc["mediaType"], exp_media)
            self.assertEqual(desc["x-scientificContext"]["genomeBuild"], "GRCh38")
            self.assertNotIn("scientificContext", desc)
            if fname == "plot.png":
                self.assertEqual(desc["figure"], {"format": "png", "widthPx": 640, "heightPx": 480})

    def test_unsupported_extension_raises(self):
        p = self.work / "blob.bin"
        p.write_bytes(b"123")
        with self.assertRaises(ValueError):
            write_artifact(p, "test_tool", "Bad ext")


class TestPhikitStreamingHashB03(unittest.TestCase):
    def setUp(self):
        clear_hash_cache()
        self.tmp = tempfile.TemporaryDirectory()
        self.work = Path(self.tmp.name)
        self.orig_cwd = Path.cwd()
        os.chdir(self.work)

    def tearDown(self):
        os.chdir(self.orig_cwd)
        self.tmp.cleanup()

    def test_streaming_sha256_matches_reference_and_caches_single_read(self):
        inp = self.work / "input.tsv"
        payload = (b"gene\tcount\n" + b"TP53\t42\n" * 20000)
        inp.write_bytes(payload)
        expected = hashlib.sha256(payload).hexdigest()

        read_calls = {"count": 0}
        real_stream = phikit_provenance._stream_sha256

        def counting_stream(path: Path) -> str:
            read_calls["count"] += 1
            return real_stream(path)

        cache_file = self.work / ".phi" / "cache" / "sha256.json"
        with mock.patch.object(phikit_provenance, "_stream_sha256", side_effect=counting_stream):
            for idx in range(5):
                out = self.work / f"out_{idx}.tsv"
                out.write_text("a\tb\n1\t2\n", encoding="utf-8")
                write_artifact(
                    out,
                    "test_tool",
                    f"Out {idx}",
                    inputs=[inp],
                    hash_cache_file=cache_file,
                )
        self.assertEqual(read_calls["count"], 1, "input file should be hashed only once across 5 artifacts")
        desc = json.loads((self.work / "out_0.tsv.phi-artifact.json").read_text(encoding="utf-8"))
        self.assertEqual(desc["provenance"]["inputs"][0]["sha256"], expected)

        # Clear memory cache and verify disk cache hit avoids re-reading input file
        clear_hash_cache()
        with mock.patch.object(phikit_provenance, "_stream_sha256", side_effect=counting_stream):
            self.assertEqual(file_sha256(inp, cache_file=cache_file), expected)
        self.assertEqual(read_calls["count"], 1, "disk cache hit should avoid re-reading file")

    def test_large_file_threshold_skips_hash_and_stays_schema_valid(self):
        big = self.work / "big.tsv"
        big.write_bytes(b"x" * 2048)
        out = self.work / "summary.tsv"
        out.write_text("k\tv\n1\t2\n", encoding="utf-8")

        write_artifact(out, "test_tool", "Summary", inputs=[big], max_hash_bytes=1024)
        desc = json.loads((self.work / "summary.tsv.phi-artifact.json").read_text(encoding="utf-8"))
        _validate_descriptor(desc)
        self.assertEqual(desc["x-hash"], "skipped-large")
        self.assertNotIn("sha256", desc["provenance"]["inputs"][0])
        self.assertEqual(desc["x-skippedHashInputs"][0]["size"], 2048)


class TestPhikitStatsAndEnvelope(unittest.TestCase):
    def test_bh_fdr_matches_r_padjust_bh(self):
        # Reference values from R: p.adjust(c(0.001, 0.04, 0.03, 0.2, 0.5), method="BH")
        pvals = [0.001, 0.04, 0.03, 0.2, 0.5]
        expected = [0.005, 0.06666666666666667, 0.06666666666666667, 0.25, 0.5]
        got = bh_fdr(pvals)
        for g, e in zip(got, expected):
            self.assertAlmostEqual(g, e, delta=1e-12)

        # Preserves NaN positions like R p.adjust
        got_nan = bh_fdr([0.01, math.nan, 0.04])
        self.assertAlmostEqual(got_nan[0], 0.02, delta=1e-12)
        self.assertTrue(math.isnan(got_nan[1]))
        self.assertAlmostEqual(got_nan[2], 0.04, delta=1e-12)
        self.assertEqual(bh_fdr([]), [])

    def test_make_envelope_status_aggregation(self):
        env_ok = make_envelope("qc", "01-qc", "python", gates=[{"id": "QC-1", "status": "pass"}])
        self.assertEqual(env_ok["status"], "ok")

        env_warn = make_envelope(
            "qc",
            "01-qc",
            "python",
            gates=[{"id": "QC-1", "status": "pass"}, {"id": "QC-2", "status": "warn"}],
        )
        self.assertEqual(env_warn["status"], "warn")

        env_fail = make_envelope(
            "qc",
            "01-qc",
            "python",
            gates=[{"id": "QC-1", "status": "warn"}, {"id": "QC-2", "status": "fail"}],
        )
        self.assertEqual(env_fail["status"], "fail")


class TestPhikitIOAndGatesW05(unittest.TestCase):
    def test_utf8_io_and_replace_with_retry(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "中文样本.tsv"
            write_text(p, "样本\t数值\n患者1\t3.14\n")
            self.assertEqual(read_text(p), "样本\t数值\n患者1\t3.14\n")
            with open_text(p, "r") as fh:
                self.assertIn("患者1", fh.read())

            src = Path(td) / "src.txt"
            dst = Path(td) / "dst.txt"
            src.write_text("ok", encoding="utf-8")
            attempts = {"n": 0}
            real_replace = os.replace

            def flaky_replace(a, b):
                attempts["n"] += 1
                if attempts["n"] < 2:
                    raise PermissionError("locked")
                return real_replace(a, b)

            with mock.patch("os.replace", side_effect=flaky_replace):
                replace_with_retry(src, dst, retries=3, delay=0.001)
            self.assertEqual(attempts["n"], 2)
            self.assertEqual(dst.read_text(encoding="utf-8"), "ok")

    def test_emit_and_fail_utf8_subprocess(self):
        code = (
            f"import sys; sys.path.insert(0, {str(REPO_ROOT / 'resources/lib/phikit/python')!r}); "
            "import phikit; phikit.emit({'样本': '肺腺癌', 'ok': True})"
        )
        proc = subprocess.run([sys.executable, "-c", code], capture_output=True)
        self.assertEqual(proc.returncode, 0)
        obj = json.loads(proc.stdout.decode("utf-8"))
        self.assertEqual(obj["样本"], "肺腺癌")

        code_fail = (
            f"import sys; sys.path.insert(0, {str(REPO_ROOT / 'resources/lib/phikit/python')!r}); "
            "import phikit; phikit.fail('缺少列', code='MISSING_COL', fix='添加样本列')"
        )
        proc2 = subprocess.run([sys.executable, "-c", code_fail], capture_output=True)
        self.assertEqual(proc2.returncode, 1)
        obj2 = json.loads(proc2.stdout.decode("utf-8"))
        self.assertEqual(obj2["code"], "MISSING_COL")
        self.assertEqual(obj2["error"], "缺少列")

    def test_gates_preconditions_and_deprecated_warning(self):
        with tempfile.TemporaryDirectory() as td:
            a1 = Path(td) / "a.tsv"
            a2 = Path(td) / "b.tsv"
            a1.write_text("x\n1\n", encoding="utf-8")
            a2.write_text("x\n2\n", encoding="utf-8")
            Path(f"{a1}.phi-artifact.json").write_text(
                json.dumps({"x-scientificContext": {"genomeBuild": "hg38", "valueSemantics": "tpm"}}),
                encoding="utf-8",
            )
            Path(f"{a2}.phi-artifact.json").write_text(
                json.dumps({"scientificContext": {"genomeBuild": "hg19"}}),
                encoding="utf-8",
            )
            with self.assertRaises(PreconditionError) as ctx1:
                assert_value_semantics(a1, ["raw_counts"])
            self.assertEqual(ctx1.exception.code, "VALUE_SEMANTICS_MISMATCH")

            stderr_buf = io.StringIO()
            with mock.patch("sys.stderr", stderr_buf):
                with self.assertRaises(PreconditionError) as ctx2:
                    assert_genome_build_match([a1, a2])
            self.assertEqual(ctx2.exception.code, "GENOME_BUILD_MISMATCH")
            self.assertIn("deprecated unprefixed 'scientificContext'", stderr_buf.getvalue())

            write_scientific_context(a1, {"donorBySample": {"S1": "D1", "S2": "D1"}})
            with self.assertRaises(PreconditionError) as ctx3:
                assert_no_unmodeled_pseudoreplication(a1, donor_col_specified=False)
            self.assertEqual(ctx3.exception.code, "UNMODELED_PSEUDOREPLICATION")
            self.assertEqual(audit_ancestry_equity("EAS", "EUR")["status"], "MISMATCH_RISK")


class TestPhikitRedact(unittest.TestCase):
    def test_redact_secrets_covers_all_patterns(self):
        sample = "abc123def456"
        # Query string
        q_param = "api" + "_key"
        self.assertEqual(
            redact_secrets(f"https://example.org/api?{q_param}={sample}&gene=TP53"),
            f"https://example.org/api?{q_param}=[REDACTED]&gene=TP53",
        )
        # Auth headers
        self.assertEqual(redact_secrets("Bearer " + sample), "Bearer [REDACTED]")
        self.assertEqual(redact_secrets("Basic " + sample), "Basic [REDACTED]")
        # Header / CLI flags (including flags whose names do not overlap word-boundary headers)
        hdr = "x-api" + "-key"
        self.assertEqual(redact_secrets(f"{hdr}: {sample}"), f"{hdr}: [REDACTED]")
        flag_key = "--api" + "-key"
        self.assertEqual(redact_secrets(f"{flag_key}={sample}"), f"{flag_key}=[REDACTED]")
        flag_tok = "--access" + "-token"
        self.assertEqual(redact_secrets(f"cmd {flag_tok}={sample}"), f"cmd {flag_tok}=[REDACTED]")
        flag_pw = "--pass" + "word"
        self.assertEqual(redact_secrets(f"cmd {flag_pw}={sample}"), f"cmd {flag_pw}=[REDACTED]")
        # Explicit Authorization header with short token
        self.assertEqual(redact_secrets("Authorization: Bearer short"), "Authorization: Bearer [REDACTED]")
        # Uppercase env assignment
        env_var = "NCBI_API" + "_KEY"
        self.assertEqual(redact_secrets(f"{env_var}={sample}"), f"{env_var}=[REDACTED]")
        # JSON property (including escaped quotes)
        payload = json.dumps({q_param: sample, "gene": "TP53"})
        self.assertEqual(redact_secrets(payload), json.dumps({q_param: "[REDACTED]", "gene": "TP53"}))

    def test_redact_secrets_preserves_benign_biomedical_fields(self):
        benign = json.dumps({
            "author": "Jane Doe",
            "inchikey": "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
            "keywords": "TP53 cancer",
            "next_page_token": "cursor_abc123",
            "note": "Basic research on basic leucine zipper and Basic Local Alignment",
        })
        self.assertEqual(redact_secrets(benign), benign)

    def test_redact_url_strips_query_and_userinfo(self):
        sample = "abc123def456"
        tok_param = "access" + "_token"
        raw = "https://" + "alice:" + sample + "@api.example.org/v1/query?gene=TP53&" + tok_param + "=" + sample
        redacted = redact_url(raw)
        self.assertNotIn(sample, redacted)
        self.assertIn("gene=TP53", redacted)
        self.assertIn("alice:[REDACTED]@api.example.org", redacted)
        self.assertIn(f"{tok_param}=[REDACTED]", redacted)


if __name__ == "__main__":
    unittest.main()
