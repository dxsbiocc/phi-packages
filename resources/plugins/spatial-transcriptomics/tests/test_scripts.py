#!/usr/bin/env python3
"""Per-plugin end-to-end script test suite for `spatial-transcriptomics`.

Runs both directly (`python3 tests/test_scripts.py [--python PATH] [--rscript PATH]`)
and under pytest (`pytest resources/plugins/spatial-transcriptomics/tests/test_scripts.py`).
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

def _make_st_h5ad(py_bin: str, dest: Path) -> None:
    code = (
        "import anndata as ad, numpy as np, pandas as pd; rng = np.random.default_rng(42); "
        "genes = ['EPCAM','KRT8','MKI67','COL1A1','FN1','CD3D','IFNG','IFNGR1','CXCL12','CXCR4','MT-CO1'] + [f'G{i}' for i in range(25)]; "
        "X = rng.poisson(3, size=(64, len(genes))).astype(float); "
        "X[:32, :3] += 10; X[32:, 3:6] += 10; "
        "coords = np.array([[(i % 8)*50.0, (i // 8)*50.0] for i in range(64)]); "
        "obs = pd.DataFrame({'domain': ['Tumor']*32 + ['Stroma']*32, 'leiden': ['0']*32 + ['1']*32, "
        "'sample': ['S1']*16 + ['S2']*16 + ['S3']*16 + ['S4']*16, 'condition': ['Ctrl']*16 + ['Case']*16 + ['Ctrl']*16 + ['Case']*16}, "
        "index=[f'SP_{i:03d}' for i in range(64)]); "
        "adata = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes)); "
        "adata.obsm['spatial'] = coords; adata.obsm['X_pca'] = rng.normal(0, 1, size=(64, 8)); "
        f"adata.write_h5ad({str(dest)!r})"
    )
    subprocess.run([py_bin, "-c", code], check=True)

SCRIPT_CASES = [
    {"script": "skills/spatial-preprocess/scripts/st_inspect.py", "deps": ["click", "anndata", "numpy", "pandas"],
     "prep": lambda py, o: _make_st_h5ad(py, o / "st.h5ad"), "args": lambda o: ["--input", str(o / "st.h5ad"), "--output", str(o / "inspect.json")]},
    {"script": "skills/spatial-preprocess/scripts/st_qc.py", "deps": ["click", "anndata", "scanpy", "numpy", "pandas", "matplotlib"],
     "prep": lambda py, o: _make_st_h5ad(py, o / "st.h5ad"), "args": lambda o: ["--input", str(o / "st.h5ad"), "--output", str(o / "qc.h5ad"), "--output_dir", str(o), "--min_genes", "3"]},
    {"script": "skills/spatial-preprocess/scripts/st_preprocess.py", "deps": ["click", "anndata", "scanpy", "numpy", "pandas", "matplotlib"],
     "prep": lambda py, o: _make_st_h5ad(py, o / "st.h5ad"), "args": lambda o: ["--input", str(o / "st.h5ad"), "--output", str(o / "prep.h5ad"), "--output_dir", str(o), "--n_pcs", "8", "--n_top_genes", "20"]},
    {"script": "skills/spatial-domains-annotation/scripts/st_annotate.py", "deps": ["click", "anndata", "scanpy", "numpy", "pandas", "matplotlib"],
     "prep": lambda py, o: _make_st_h5ad(py, o / "st.h5ad"), "args": lambda o: ["--input", str(o / "st.h5ad"), "--group_by", "leiden", "--mapping", "0=Tumor,1=Stroma", "--output_dir", str(o)]},
    {"script": "skills/spatial-domains-annotation/scripts/st_deconvolve.py", "deps": ["click", "anndata", "numpy", "pandas", "scipy", "matplotlib"],
     "prep": lambda py, o: (_make_st_h5ad(py, o / "st.h5ad"), _make_st_h5ad(py, o / "ref.h5ad")),
     "args": lambda o: ["--input", str(o / "st.h5ad"), "--reference", str(o / "ref.h5ad"), "--ref_label_col", "domain", "--output_dir", str(o)]},
    {"script": "skills/spatial-domains-annotation/scripts/st_markers.py", "deps": ["click", "anndata", "scanpy", "numpy", "pandas", "matplotlib"],
     "prep": lambda py, o: _make_st_h5ad(py, o / "st.h5ad"), "args": lambda o: ["--input", str(o / "st.h5ad"), "--group_by", "domain", "--output_dir", str(o)]},
    {"script": "skills/spatial-downstream/scripts/st_communication.py", "deps": ["click", "anndata", "numpy", "pandas", "matplotlib"],
     "prep": lambda py, o: _make_st_h5ad(py, o / "st.h5ad"), "args": lambda o: ["--input", str(o / "st.h5ad"), "--group_by", "domain", "--interactions", str(FIXTURES / "lr_interactions.tsv"), "--n_perms", "50", "--output_dir", str(o)]},
    {"script": "skills/spatial-downstream/scripts/st_compare.py", "deps": ["click", "anndata", "numpy", "pandas", "scipy", "matplotlib"],
     "prep": lambda py, o: _make_st_h5ad(py, o / "st.h5ad"), "args": lambda o: ["--input", str(o / "st.h5ad"), "--sample_col", "sample", "--condition_col", "condition", "--case", "Case", "--control", "Ctrl", "--min_replicates", "2", "--output_dir", str(o)]},
    {"script": "skills/spatial-downstream/scripts/st_niche.py", "deps": ["click", "anndata", "numpy", "pandas", "scipy", "sklearn", "matplotlib"],
     "prep": lambda py, o: _make_st_h5ad(py, o / "st.h5ad"), "args": lambda o: ["--input", str(o / "st.h5ad"), "--group_by", "domain", "--n_niches", "2", "--output_dir", str(o)]},
    {"script": "skills/spatial-downstream/scripts/st_spatial.py", "deps": ["click", "anndata", "numpy", "pandas", "scipy", "matplotlib"],
     "prep": lambda py, o: _make_st_h5ad(py, o / "st.h5ad"), "args": lambda o: ["--input", str(o / "st.h5ad"), "--group_by", "domain", "--n_perms", "50", "--output_dir", str(o)]},
    {"script": "skills/spatial-downstream/scripts/st_trajectory.py", "deps": ["click", "anndata", "scanpy", "numpy", "pandas", "scipy", "matplotlib"],
     "prep": lambda py, o: (_make_st_h5ad(py, o / "st.h5ad"), subprocess.run([py, "-c", f"import scanpy as sc; a=sc.read_h5ad({str(o/'st.h5ad')!r}); sc.pp.neighbors(a, use_rep='X_pca', n_neighbors=8); a.write_h5ad({str(o/'st.h5ad')!r})"], check=True)),
     "args": lambda o: ["--input", str(o / "st.h5ad"), "--group_by", "domain", "--root_cluster", "Tumor", "--output_dir", str(o)]},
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


def test_read_loom_spatial(tmp_path: Path) -> None:
    import pytest

    missing = _missing_py_mods(sys.executable, ["anndata", "h5py", "numpy", "pandas", "scanpy", "scipy"])
    if missing:
        pytest.skip(f"missing python modules: {', '.join(missing)}")

    import h5py
    import numpy as np

    loom_path = tmp_path / "spatial_sample.loom"
    mat = np.array([[1, 0, 5], [2, 3, 0], [0, 4, 1], [6, 0, 2]], dtype=np.int32)
    with h5py.File(loom_path, "w") as f:
        f.create_dataset("matrix", data=mat)
        col = f.create_group("col_attrs")
        col.create_dataset("CellID", data=np.array([b"spot_1", b"spot_2", b"spot_3"]))
        col.create_dataset("x", data=np.array([10.0, 20.0, 30.0]))
        col.create_dataset("y", data=np.array([15.0, 25.0, 35.0]))
        row = f.create_group("row_attrs")
        row.create_dataset("Gene", data=np.array([b"GENE1", b"GENE2", b"GENE3", b"GENE4"]))

    lib_dir = str(PLUGIN_DIR / "lib")
    if lib_dir not in sys.path:
        sys.path.insert(0, lib_dir)
    from _common import load_spatial_adata

    adata, platform = load_spatial_adata(loom_path)
    assert platform == "loom"
    assert adata.shape == (3, 4)
    assert list(adata.obs_names) == ["spot_1", "spot_2", "spot_3"]
    assert list(adata.var_names) == ["GENE1", "GENE2", "GENE3", "GENE4"]
    assert adata.obsm["spatial"].shape == (3, 2)
    assert "counts" in adata.layers
    assert int(adata.X[0, 3]) == 6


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
