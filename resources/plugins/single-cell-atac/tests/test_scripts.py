#!/usr/bin/env python3
"""Per-plugin end-to-end script test suite for `single-cell-atac`.

Runs both directly (`python3 tests/test_scripts.py [--python PATH] [--rscript PATH]`)
and under pytest (`pytest resources/plugins/single-cell-atac/tests/test_scripts.py`).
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

def _make_atac_h5ad(py_bin: str, dest: Path, mode: str = "standard") -> None:
    if mode == "qc_nan":
        code = (
            "import anndata as ad, numpy as np, pandas as pd; "
            "obs = pd.DataFrame({'n_fragment': [5000, 6000, np.nan, 7000, 8000], 'tsse': [8.0, 9.0, 8.5, np.nan, 7.5], 'frac_mito': [0.02, 0.03, 0.02, 0.02, np.nan]}, index=[f'B{i}' for i in range(5)]); "
            f"ad.AnnData(X=np.ones((5, 4)), obs=obs, var=pd.DataFrame(index=['p1','p2','p3','p4'])).write_h5ad({str(dest)!r})"
        )
    elif mode == "gene":
        code = (
            "import anndata as ad, numpy as np, pandas as pd; rng = np.random.default_rng(42); "
            "genes = ['STAT1'] + [f'TG{i}' for i in range(1,9)] + [f'BG{i}' for i in range(1,15)]; "
            "z = rng.normal(0, 1, size=(50, 1)); X = rng.normal(2.0, 0.4, size=(50, len(genes))); X[:, 0:9] += 1.5 * z; "
            "obs = pd.DataFrame({'cell_type': ['Mono']*25 + ['Tcell']*25}, index=[f'A{i}' for i in range(50)]); "
            f"ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes)).write_h5ad({str(dest)!r})"
        )
    elif mode == "fragments":
        code = (
            "import gzip, snapatac2 as snap; from pathlib import Path; "
            f"dest = Path({str(dest)!r}); fg = dest.parent / 'frags.tsv.gz'; "
            "fh = gzip.open(fg, 'wt'); "
            "[fh.write(f'chr1\\t{10000+p*2000+(b%5)*10}\\t{10150+p*2000+(b%5)*10}\\tCELL_{b:02d}\\t1\\n') for b in range(20) for p in range(5)]; "
            "fh.close(); "
            "a = snap.pp.import_fragments(fg, chrom_sizes={'chr1': 200000}, file=dest, min_num_fragments=1, sorted_by_barcode=False); "
            "a.obs['cell_type'] = ['Mono']*10 + ['Tcell']*10; a.obs['leiden'] = ['0']*10 + ['1']*10; a.close()"
        )
    else:
        code = (
            "import anndata as ad, numpy as np, pandas as pd, scipy.sparse as sp; rng = np.random.default_rng(42); "
            "peaks = [f'chr1:{10000+i*2000}-{10500+i*2000}' for i in range(1, 21)]; "
            "X = sp.csr_matrix(rng.poisson(2, size=(50, 20)).astype(np.float32)); "
            "obs = pd.DataFrame({'cell_type': ['Mono']*25 + ['Tcell']*25, 'leiden': ['0']*25 + ['1']*25, 'batch': ['B1']*25 + ['B2']*25}, index=[f'A{i}' for i in range(50)]); "
            "adata = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=peaks)); "
            "adata.obsm['X_spectral'] = rng.normal(0, 1, size=(50, 8)); "
            f"adata.write_h5ad({str(dest)!r})"
        )
    subprocess.run([py_bin, "-c", code], check=True)

SCRIPT_CASES = [
    {"script": "skills/scatac-preprocess/scripts/scatac_inspect.py", "deps": ["click", "anndata", "snapatac2", "numpy", "pandas"],
     "prep": lambda py, o: _make_atac_h5ad(py, o / "in.h5ad"), "args": lambda o: ["--input", str(o / "in.h5ad"), "--output", str(o / "inspect.json")]},
    {"script": "skills/scatac-preprocess/scripts/scatac_qc.py", "deps": ["click", "anndata", "snapatac2", "numpy", "pandas", "matplotlib"],
     "prep": lambda py, o: _make_atac_h5ad(py, o / "qc.h5ad", mode="qc_nan"),
     "args": lambda o: ["--input", str(o / "qc.h5ad"), "--output", str(o / "qc_out.h5ad"), "--output_dir", str(o)],
     "check": lambda payload, o: _assert(payload.get("cells_after") == 2, f"Expected 2 cells after NaN QC rejection, got {payload}")},
    {"script": "skills/scatac-preprocess/scripts/scatac_preprocess.py", "deps": ["click", "anndata", "snapatac2", "numpy", "pandas", "matplotlib"],
     "prep": lambda py, o: _make_atac_h5ad(py, o / "in.h5ad"), "args": lambda o: ["--input", str(o / "in.h5ad"), "--output", str(o / "prep.h5ad"), "--output_dir", str(o)]},
    {"script": "skills/scatac-preprocess/scripts/scatac_integrate.py", "deps": ["click", "anndata", "snapatac2", "numpy", "pandas", "matplotlib"],
     "prep": lambda py, o: _make_atac_h5ad(py, o / "in.h5ad"), "args": lambda o: ["--input", str(o / "in.h5ad"), "--batch_key", "batch", "--output", str(o / "int.h5ad"), "--output_dir", str(o)]},
    {"script": "skills/scatac-peaks-annotation/scripts/scatac_peaks.py", "deps": ["click", "anndata", "snapatac2", "numpy", "pandas", "matplotlib"],
     "prep": lambda py, o: _make_atac_h5ad(py, o / "in.h5ad", mode="fragments"), "args": lambda o: ["--input", str(o / "in.h5ad"), "--output", str(o / "peaks.h5ad"), "--output_dir", str(o), "--chrom_sizes", str(FIXTURES / "chrom_sizes.tsv")]},
    {"script": "skills/scatac-peaks-annotation/scripts/scatac_markers.py", "deps": ["click", "anndata", "snapatac2", "numpy", "pandas", "matplotlib"],
     "prep": lambda py, o: _make_atac_h5ad(py, o / "in.h5ad"), "args": lambda o: ["--input", str(o / "in.h5ad"), "--group_by", "cell_type", "--output_dir", str(o)]},
    {"script": "skills/scatac-peaks-annotation/scripts/scatac_annotate.py", "deps": ["click", "anndata", "snapatac2", "numpy", "pandas", "matplotlib"],
     "prep": lambda py, o: _make_atac_h5ad(py, o / "in.h5ad", mode="fragments"), "args": lambda o: ["--input", str(o / "in.h5ad"), "--output", str(o / "ann.h5ad"), "--output_dir", str(o), "--group_by", "leiden"]},
    {"script": "skills/scatac-regulatory/scripts/scatac_egrn.py", "deps": ["click", "anndata", "numpy", "pandas", "scipy", "matplotlib"],
     "prep": lambda py, o: _make_atac_h5ad(py, o / "gene.h5ad", mode="gene"),
     "args": lambda o: ["--gene_matrix", str(o / "gene.h5ad"), "--peak2gene", str(FIXTURES / "peak2gene.tsv"), "--motif_matches", str(FIXTURES / "motif_matches.tsv"), "--min_targets", "5", "--output_dir", str(o)]},
    {"script": "skills/scatac-regulatory/scripts/scatac_motif.py", "deps": ["click", "snapatac2", "numpy", "pandas", "scipy", "matplotlib"],
     "args": lambda o: ["--markers", str(FIXTURES / "marker_peaks.tsv"), "--fasta", str(FIXTURES / "ref_chr1.fa"), "--output_dir", str(o)]},
    {"script": "skills/scatac-regulatory/scripts/scatac_peak2gene.py", "deps": ["click", "anndata", "numpy", "pandas", "scipy", "matplotlib"],
     "prep": lambda py, o: (_make_atac_h5ad(py, o / "peak.h5ad"), _make_atac_h5ad(py, o / "gene.h5ad", mode="gene")),
     "args": lambda o: ["--peak_matrix", str(o / "peak.h5ad"), "--gene_matrix", str(o / "gene.h5ad"), "--gene_tss", str(FIXTURES / "gene_tss.tsv"), "--output_dir", str(o)]},
    {"script": "skills/scatac-regulatory/scripts/scatac_tf_deviation.py", "deps": ["click", "anndata", "numpy", "pandas", "scipy", "matplotlib"],
     "prep": lambda py, o: _make_atac_h5ad(py, o / "peak.h5ad"),
     "args": lambda o: ["--input", str(o / "peak.h5ad"), "--motif_matches", str(FIXTURES / "motif_matches.tsv"), "--min_peaks", "3", "--n_bg", "10", "--output_dir", str(o)]},
]

def _assert(cond: bool, msg: str) -> None:
    assert cond, msg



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
    elif mode == "fragments":
        code = (
            "import gzip, snapatac2 as snap; from pathlib import Path; "
            f"dest = Path({str(dest)!r}); fg = dest.parent / 'frags.tsv.gz'; "
            "fh = gzip.open(fg, 'wt'); "
            "[fh.write(f'chr1\\t{10000+p*2000+(b%5)*10}\\t{10150+p*2000+(b%5)*10}\\tCELL_{b:02d}\\t1\\n') for b in range(20) for p in range(5)]; "
            "fh.close(); "
            "a = snap.pp.import_fragments(fg, chrom_sizes={'chr1': 200000}, file=dest, min_num_fragments=1, sorted_by_barcode=False); "
            "a.obs['cell_type'] = ['Mono']*10 + ['Tcell']*10; a.obs['leiden'] = ['0']*10 + ['1']*10; a.close()"
        )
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
