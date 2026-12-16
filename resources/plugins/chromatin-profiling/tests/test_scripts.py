#!/usr/bin/env python3
"""Per-plugin end-to-end script test suite for `chromatin-profiling`.

Runs both directly (`python3 tests/test_scripts.py [--python PATH] [--rscript PATH]`)
and under pytest (`pytest resources/plugins/chromatin-profiling/tests/test_scripts.py`).
"""

from __future__ import annotations

import argparse
import json
import math
import py_compile
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

TESTS_DIR = Path(__file__).resolve().parent
PLUGIN_DIR = TESTS_DIR.parent
FIXTURES = TESTS_DIR / "fixtures"


def _detect_rscript() -> str:
    found = shutil.which("Rscript")
    if found:
        return found
    for cand in (
        "/usr/local/bin/Rscript",
        "/opt/homebrew/bin/Rscript",
        "/Library/Frameworks/R.framework/Resources/bin/Rscript",
    ):
        if Path(cand).is_file():
            return cand
    return "Rscript"


def _missing_py_mods(py_bin: str, mods: list[str]) -> list[str]:
    if not mods:
        return []
    code = (
        "import importlib.util, json; "
        f"mods = {mods!r}; "
        "print(json.dumps([m for m in mods if importlib.util.find_spec(m) is None]))"
    )
    try:
        res = subprocess.run([py_bin, "-c", code], capture_output=True, text=True)
    except FileNotFoundError:
        return mods
    if res.returncode != 0:
        return mods
    return json.loads(res.stdout.strip())


def _missing_r_pkgs(r_bin: str, pkgs: list[str]) -> list[str]:
    if not pkgs:
        return []
    code = (
        f"pkgs <- c({', '.join(repr(p) for p in pkgs)}); "
        "ip <- rownames(installed.packages()); "
        "cat(paste(pkgs[!(pkgs %in% ip)], collapse=','))"
    )
    try:
        res = subprocess.run([r_bin, "-e", code], capture_output=True, text=True)
    except FileNotFoundError:
        return [f"Rscript({r_bin})"] + pkgs
    if res.returncode != 0:
        return pkgs
    out = res.stdout.strip()
    return [p for p in out.split(",") if p]


def _parse_last_json(stdout: str) -> dict:
    text = stdout.strip()
    if text:
        try:
            obj = json.loads(text)
            if isinstance(obj, dict):
                return obj
        except json.JSONDecodeError:
            pass
    decoder = json.JSONDecoder()
    for idx in range(len(text) - 1, -1, -1):
        if text[idx] == "{":
            try:
                obj, _ = decoder.raw_decode(text[idx:])
                if isinstance(obj, dict):
                    return obj
            except json.JSONDecodeError:
                continue
    raise AssertionError(f"No JSON object found in stdout:\n{stdout[:500]}")


def _ensure_fixtures() -> None:
    subprocess.run([sys.executable, str(TESTS_DIR / "generate_fixtures.py")], check=True, capture_output=True)


def _discover_plugin_scripts() -> list[str]:
    found = sorted(
        list(PLUGIN_DIR.rglob("scripts/*.py"))
        + list(PLUGIN_DIR.rglob("scripts/*.R"))
        + list(PLUGIN_DIR.rglob("scripts/*.sh"))
    )
    return [p.relative_to(PLUGIN_DIR).as_posix() for p in found]

def _make_bam_sheet(out_dir: Path) -> None:
    bam_dir = out_dir / "bams"
    bam_dir.mkdir(parents=True, exist_ok=True)
    r_code = (
        f"bd <- {str(bam_dir)!r}; fx <- {str(FIXTURES)!r}; "
        "samples <- data.frame("
        "  SampleID = c('ctrl_1','ctrl_2','treat_1','treat_2'), "
        "  Condition = c('Control','Control','Treated','Treated'), "
        "  Replicate = c(1L,2L,1L,2L), "
        "  mult = c(1L,1L,3L,3L), stringsAsFactors = FALSE); "
        "bams <- character(nrow(samples)); "
        "for (k in seq_len(nrow(samples))) { "
        "  set.seed(100L + k); sid <- samples$SampleID[k]; m <- samples$mult[k]; "
        "  sam <- file.path(bd, paste0(sid, '.sam')); "
        "  hdr <- c('@HD\tVN:1.6\tSO:coordinate', '@SQ\tSN:chr1\tLN:200000'); "
        "  reads <- unlist(lapply(0:24, function(i) { "
        "    base_n <- if (i < 10) 6L * m else 6L; "
        "    n_r <- max(2L, base_n + sample(-3L:6L, 1L) + (i %% 5L) * 2L); "
        "    pos <- 10100L + i * 5000L; "
        "    sprintf('r%s_%d_%d\t0\tchr1\t%d\t60\t50M\t*\t0\t0\t%s\t%s', sid, i, seq_len(n_r), pos + (seq_len(n_r)-1L)*5L, strrep('A',50), strrep('I',50)) "
        "  })); "
        "  writeLines(c(hdr, reads), sam); "
        "  bams[k] <- Rsamtools::asBam(sam, destination = file.path(bd, sid), overwrite = TRUE, indexDestination = TRUE); "
        "}; "
        "ss <- data.frame(SampleID = samples$SampleID, Condition = samples$Condition, Replicate = samples$Replicate, "
        "  bamReads = bams, Peaks = file.path(fx, paste0(samples$SampleID, '.narrowPeak')), PeakCaller = 'narrow', stringsAsFactors = FALSE); "
        "write.table(ss, file.path(bd, 'sample_sheet_bam.tsv'), sep = '\t', row.names = FALSE, quote = FALSE)"
    )
    subprocess.run([_detect_rscript(), "-e", r_code], check=True, capture_output=True)


SCRIPT_CASES = [
    {"script": "skills/chromatin-preprocess/scripts/chip_inspect.R", "deps": ["optparse", "GenomicRanges", "jsonlite", "data.table"],
     "args": lambda o: ["--input", str(FIXTURES / "peak_counts.tsv"), "--output", str(o / "inspect.json")]},
    {"script": "skills/chromatin-preprocess/scripts/chip_qc.R", "deps": ["optparse", "GenomicRanges", "Rsamtools", "ggplot2", "jsonlite", "data.table"],
     "prep": lambda py, o: _make_bam_sheet(o),
     "args": lambda o: ["--input", str(o / "bams"), "--sample_sheet", str(o / "bams/sample_sheet_bam.tsv"), "--output", str(o / "qc.tsv"), "--figures_dir", str(o)]},
    {"script": "skills/chromatin-preprocess/scripts/chip_consensus.R", "deps": ["optparse", "GenomicRanges", "ggplot2", "jsonlite", "data.table"],
     "args": lambda o: ["--input", str(FIXTURES), "--sample_sheet", str(FIXTURES / "sample_sheet.tsv"), "--output", str(o / "consensus.bed"), "--figures_dir", str(o)]},
    {"script": "skills/chromatin-preprocess/scripts/chip_count.R", "deps": ["optparse", "GenomicRanges", "Rsamtools", "ggplot2", "jsonlite", "data.table"],
     "prep": lambda py, o: _make_bam_sheet(o),
     "args": lambda o: ["--input", str(o / "bams"), "--sample_sheet", str(o / "bams/sample_sheet_bam.tsv"), "--peaks", str(FIXTURES / "ctrl_1.narrowPeak"), "--output", str(o / "counts.tsv"), "--figures_dir", str(o)]},
    {"script": "skills/chromatin-diff-annotation/scripts/chip_diff.R", "deps": ["optparse", "DiffBind", "edgeR", "ggplot2", "jsonlite", "data.table"],
     "prep": lambda py, o: _make_bam_sheet(o),
     "args": lambda o: ["--input", str(o / "bams"), "--sample_sheet", str(o / "bams/sample_sheet_bam.tsv"), "--method", "edger", "--output", str(o / "diff.tsv"), "--figures_dir", str(o)]},
    {"script": "skills/chromatin-diff-annotation/scripts/chip_spikein_diff.R", "deps": ["optparse", "edgeR", "ggplot2", "ggrepel", "patchwork", "jsonlite", "data.table"],
     "args": lambda o: ["--counts", str(FIXTURES / "peak_counts.tsv"), "--metadata", str(FIXTURES / "spikein_metadata.tsv"), "--sample_col", "sample_id", "--group_col", "group", "--case", "Treated", "--control", "Control", "--output_dir", str(o)]},
    {"script": "skills/chromatin-diff-annotation/scripts/chip_annotate.R", "deps": ["optparse", "GenomicRanges", "rtracklayer", "ggplot2", "jsonlite", "data.table"],
     "args": lambda o: ["--input", str(FIXTURES / "ctrl_1.narrowPeak"), "--gtf", str(FIXTURES / "genes.gtf"), "--output", str(o / "annotated.tsv"), "--figures_dir", str(o)]},
    {"script": "skills/chromatin-diff-annotation/scripts/chip_visualize.R", "deps": ["optparse", "Rsamtools", "ggplot2", "jsonlite", "data.table"],
     "prep": lambda py, o: _make_bam_sheet(o),
     "args": lambda o: ["--input", str(o / "bams"), "--sample_sheet", str(o / "bams/sample_sheet_bam.tsv"), "--output", str(o / "viz.json"), "--figures_dir", str(o)]},
    {"script": "skills/chromatin-regulatory/scripts/chip_motif.R", "deps": ["optparse", "Biostrings", "ggplot2", "jsonlite", "data.table"],
     "args": lambda o: ["--input", str(FIXTURES / "ctrl_1.narrowPeak"), "--fasta", str(FIXTURES / "ref_chr1.fa"), "--motif_output", str(o / "motifs.tsv"), "--figures_dir", str(o)]},
    {"script": "skills/chromatin-regulatory/scripts/chip_super_enhancer.R", "deps": ["optparse", "GenomicRanges", "ggplot2", "jsonlite", "data.table"],
     "args": lambda o: ["--input", str(FIXTURES / "ctrl_1.narrowPeak"), "--se_output", str(o / "se.tsv"), "--figures_dir", str(o)]},
]



def _check_inventory_and_syntax(r_bin: str) -> tuple[str, str]:
    actual = _discover_plugin_scripts()
    covered = sorted(c["script"] for c in SCRIPT_CASES)
    missing = sorted(set(actual) - set(covered))
    extra = sorted(set(covered) - set(actual))
    assert not missing and not extra, f"Script coverage mismatch: missing={missing}, extra={extra}"
    for rel in actual:
        fp = PLUGIN_DIR / rel
        if fp.suffix == ".py":
            py_compile.compile(str(fp), doraise=True)
        elif fp.suffix == ".R" and Path(r_bin).is_file():
            res = subprocess.run([r_bin, "-e", f"parse(file={str(fp)!r})"], capture_output=True, text=True)
            assert res.returncode == 0, f"R parse failed for {rel}: {res.stderr[:240]}"
    return "PASS", f"{len(actual)}/{len(actual)} scripts covered & syntax-valid"


def _run_case(case: dict, py_bin: str, r_bin: str, out_root: Path) -> tuple[str, str]:
    script_path = PLUGIN_DIR / case["script"]
    assert script_path.is_file(), f"Missing script: {script_path}"
    if case.get("requires_network"):
        return "SKIP", "requires live network API"
    if script_path.suffix == ".py":
        miss = _missing_py_mods(py_bin, case.get("deps", []))
        if miss:
            return "SKIP", f"missing python pkgs: {', '.join(miss)}"
        exe = py_bin
    else:
        miss = _missing_r_pkgs(r_bin, case.get("deps", []))
        if miss:
            return "SKIP", f"missing R pkgs: {', '.join(miss)}"
        exe = r_bin
    out_dir = out_root / script_path.stem
    out_dir.mkdir(parents=True, exist_ok=True)
    if "prep" in case:
        case["prep"](py_bin, out_dir)
    cmd = [exe, str(script_path)] + case["args"](out_dir)
    res = subprocess.run(cmd, cwd=str(PLUGIN_DIR), capture_output=True, text=True)
    if res.returncode != 0:
        err = (res.stderr or res.stdout).strip()
        if "Can't open SHM2 failed" in err:
            return "SKIP", "sandbox blocks OpenMP SHM2 (run outside sandbox)"
        return "FAIL", err[:300]
    if case.get("expect_json", True):
        payload = _parse_last_json(res.stdout)
        if "check" in case:
            case["check"](payload, out_dir)
    else:
        produced = [p for p in out_dir.rglob("*") if p.is_file() and p.stat().st_size > 0]
        assert produced, f"Script exited 0 but produced no non-empty output files in {out_dir}"
        if "check" in case:
            case["check"]({}, out_dir)
    return "PASS", "ok"


def test_inventory_and_syntax() -> None:
    status, detail = _check_inventory_and_syntax(_detect_rscript())
    assert status == "PASS", detail


def _pytest_run(script_stem: str, tmp_path: Path) -> None:
    import pytest
    _ensure_fixtures()
    case = next(c for c in SCRIPT_CASES if Path(c["script"]).stem == script_stem)
    status, detail = _run_case(case, sys.executable, _detect_rscript(), tmp_path)
    if status == "SKIP":
        pytest.skip(detail)
    assert status == "PASS", detail


for _c in SCRIPT_CASES:
    _stem = Path(_c["script"]).stem
    def _make_fn(s: str):
        def _fn(tmp_path: Path) -> None:
            _pytest_run(s, tmp_path)
        _fn.__name__ = f"test_{s}"
        return _fn
    globals()[f"test_{_stem}"] = _make_fn(_stem)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--python", dest="py_bin", default=sys.executable)
    ap.add_argument("--rscript", dest="r_bin", default=_detect_rscript())
    args = ap.parse_args()

    _ensure_fixtures()
    rows: list[tuple[str, str, str]] = []
    st, det = _check_inventory_and_syntax(args.r_bin)
    rows.append(("inventory+syntax", st, det))
    print(f"[{st:4s}] inventory+syntax: {det}")

    with tempfile.TemporaryDirectory(prefix="phi_plugin_test_") as td:
        out_root = Path(td)
        for case in SCRIPT_CASES:
            name = Path(case["script"]).name
            st, det = _run_case(case, args.py_bin, args.r_bin, out_root)
            rows.append((name, st, det))
            print(f"[{st:4s}] {name}: {det}")

    n_pass = sum(1 for _, s, _ in rows if s == "PASS")
    n_skip = sum(1 for _, s, _ in rows if s == "SKIP")
    n_fail = sum(1 for _, s, _ in rows if s == "FAIL")
    print(f"\nSummary ({PLUGIN_DIR.name}): {n_pass} PASS, {n_skip} SKIP, {n_fail} FAIL (total {len(rows)})")
    return 1 if n_fail > 0 else 0


if __name__ == "__main__":
    raise SystemExit(main())
