#!/usr/bin/env python3
"""Per-plugin end-to-end script test suite for `single-cell`.

Runs both directly (`python3 tests/test_scripts.py [--python PATH] [--rscript PATH]`)
and under pytest (`pytest resources/plugins/single-cell/tests/test_scripts.py`).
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

def _make_sc_h5ad(py_bin: str, dest: Path, mode: str = "standard") -> None:
    if mode == "cnv":
        code = (
            "import anndata as ad, numpy as np, pandas as pd; rng = np.random.default_rng(42); "
            "genes = [f'CHR7_G{i:02d}' for i in range(1,16)] + [f'CHR10_G{i:02d}' for i in range(1,16)]; "
            "X = rng.normal(3.0, 0.3, size=(40, 30)); X[20:, :15] += 1.5; X[20:, 15:] -= 1.2; "
            "obs = pd.DataFrame({'cell_type': ['T_cell']*20 + ['Tumor']*20}, index=[f'C{i}' for i in range(40)]); "
            f"ad.AnnData(X=np.clip(X, 0, None), obs=obs, var=pd.DataFrame(index=genes)).write_h5ad({str(dest)!r})"
        )
    else:
        code = (
            "import anndata as ad, numpy as np, pandas as pd; rng = np.random.default_rng(42); "
            "genes = ['CD3D','CD3E','NKG7','STAT1','ISG15','IFIT1','MX1','CD14','LYZ','S100A8','IFNG','IFNGR1','TNF','TNFRSF1A','MT-CO1'] + [f'G{i}' for i in range(25)]; "
            "X = rng.poisson(3, size=(80, len(genes))).astype(float); "
            "X[:40, :7] += 12; X[40:, 7:10] += 12; "
            "obs = pd.DataFrame({'cell_type': ['T_cell']*40 + ['Monocyte']*40, 'leiden': ['0']*40 + ['1']*40, "
            "'sample': ['S1']*10 + ['S2']*10 + ['S3']*10 + ['S4']*10 + ['S1']*10 + ['S2']*10 + ['S3']*10 + ['S4']*10, "
            "'condition': ['Ctrl']*20 + ['Case']*20 + ['Ctrl']*20 + ['Case']*20, "
            "'batch': ['B1']*40 + ['B2']*40, 'perturbation': ['NT']*40 + ['STAT1_KO']*40}, index=[f'CELL_{i:03d}' for i in range(80)]); "
            "adata = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes)); "
            "adata.obsm['X_pca'] = rng.normal(0, 1, size=(80, 10)); "
            "adata.obsm['X_umap'] = rng.normal(0, 1, size=(80, 2)); "
            f"adata.write_h5ad({str(dest)!r})"
        )
    subprocess.run([py_bin, "-c", code], check=True)

SCRIPT_CASES = [
    {"script": "skills/scrnaseq-preprocess/scripts/sc_inspect.py", "deps": ["click", "anndata", "numpy", "pandas"],
     "prep": lambda py, o: _make_sc_h5ad(py, o / "in.h5ad"), "args": lambda o: ["--input", str(o / "in.h5ad"), "--output", str(o / "inspect.json")]},
    {"script": "skills/scrnaseq-preprocess/scripts/sc_qc.py", "deps": ["click", "anndata", "scanpy", "numpy", "pandas", "matplotlib"],
     "prep": lambda py, o: _make_sc_h5ad(py, o / "in.h5ad"), "args": lambda o: ["--input", str(o / "in.h5ad"), "--output", str(o / "qc.h5ad"), "--output_dir", str(o), "--min_genes", "5"]},
    {"script": "skills/scrnaseq-preprocess/scripts/sc_dimred.py", "deps": ["click", "anndata", "scanpy", "numpy", "pandas", "matplotlib"],
     "prep": lambda py, o: _make_sc_h5ad(py, o / "in.h5ad"), "args": lambda o: ["--input", str(o / "in.h5ad"), "--output", str(o / "dimred.h5ad"), "--output_dir", str(o), "--n_pcs", "8", "--n_top_genes", "25"]},
    {"script": "skills/scrnaseq-preprocess/scripts/sc_cluster.py", "deps": ["click", "anndata", "scanpy", "numpy", "pandas", "matplotlib"],
     "prep": lambda py, o: _make_sc_h5ad(py, o / "in.h5ad"), "args": lambda o: ["--input", str(o / "in.h5ad"), "--output", str(o / "clust.h5ad"), "--output_dir", str(o), "--recompute_neighbors"]},
    {"script": "skills/scrnaseq-preprocess/scripts/sc_integrate.py", "deps": ["click", "anndata", "scanpy", "numpy", "pandas", "matplotlib"],
     "prep": lambda py, o: _make_sc_h5ad(py, o / "in.h5ad"), "args": lambda o: ["--input", str(o / "in.h5ad"), "--batch_key", "batch", "--output", str(o / "int.h5ad"), "--output_dir", str(o), "--n_pcs", "8"]},
    {"script": "skills/scrnaseq-annotation-dge/scripts/sc_celltype.py", "deps": ["click", "anndata", "scanpy", "numpy", "pandas", "matplotlib", "seaborn"],
     "prep": lambda py, o: _make_sc_h5ad(py, o / "in.h5ad"), "args": lambda o: ["--input", str(o / "in.h5ad"), "--group_by", "leiden", "--output_dir", str(o)]},
    {"script": "skills/scrnaseq-annotation-dge/scripts/sc_dge.py", "deps": ["click", "anndata", "scanpy", "numpy", "pandas", "matplotlib"],
     "prep": lambda py, o: _make_sc_h5ad(py, o / "in.h5ad"), "args": lambda o: ["--input", str(o / "in.h5ad"), "--group_by", "cell_type", "--output_dir", str(o)]},
    {"script": "skills/scrnaseq-annotation-dge/scripts/sc_fetch_genesets.py", "deps": ["click"], "requires_network": True,
     "args": lambda o: ["--output_dir", str(o), "--resource", "hallmark", "--species", "human"]},
    {"script": "skills/scrnaseq-annotation-dge/scripts/sc_geneset.py", "deps": ["click", "anndata", "scanpy", "numpy", "pandas", "scipy", "matplotlib", "seaborn"],
     "prep": lambda py, o: _make_sc_h5ad(py, o / "in.h5ad"), "args": lambda o: ["--input", str(o / "in.h5ad"), "--genesets", str(FIXTURES / "genesets.gmt"), "--group_by", "cell_type", "--min_genes", "3", "--output_dir", str(o)]},
    {"script": "skills/scrnaseq-downstream/scripts/sc_cnv.py", "deps": ["click", "anndata", "numpy", "pandas", "scipy", "matplotlib"],
     "prep": lambda py, o: _make_sc_h5ad(py, o / "cnv.h5ad", mode="cnv"),
     "args": lambda o: ["--input", str(o / "cnv.h5ad"), "--gene_order", str(FIXTURES / "gene_order.tsv"), "--ref_groups", "T_cell", "--window_size", "5", "--min_genes_per_chr", "10", "--output_dir", str(o)]},
    {"script": "skills/scrnaseq-downstream/scripts/sc_communication.py", "deps": ["click", "anndata", "numpy", "pandas", "matplotlib", "seaborn"],
     "prep": lambda py, o: _make_sc_h5ad(py, o / "in.h5ad"), "args": lambda o: ["--input", str(o / "in.h5ad"), "--group_by", "cell_type", "--interactions", str(FIXTURES / "lr_interactions.tsv"), "--n_perms", "50", "--output_dir", str(o)]},
    {"script": "skills/scrnaseq-downstream/scripts/sc_composition.py", "deps": ["click", "anndata", "numpy", "pandas", "scipy", "matplotlib"],
     "prep": lambda py, o: _make_sc_h5ad(py, o / "in.h5ad"), "args": lambda o: ["--input", str(o / "in.h5ad"), "--sample_col", "sample", "--condition_col", "condition", "--group_by", "cell_type", "--min_cells_per_sample", "2", "--output_dir", str(o)]},
    {"script": "skills/scrnaseq-downstream/scripts/sc_perturbation.py", "deps": ["click", "anndata", "numpy", "pandas", "scipy", "matplotlib"],
     "prep": lambda py, o: _make_sc_h5ad(py, o / "in.h5ad"), "args": lambda o: ["--input", str(o / "in.h5ad"), "--control", "NT", "--n_pcs", "5", "--n_perms", "50", "--output_dir", str(o)]},
    {"script": "skills/scrnaseq-downstream/scripts/sc_pseudobulk.py", "deps": ["click", "anndata", "numpy", "pandas"],
     "prep": lambda py, o: _make_sc_h5ad(py, o / "in.h5ad"), "args": lambda o: ["--input", str(o / "in.h5ad"), "--sample_col", "sample", "--condition_col", "condition", "--group_by", "cell_type", "--min_cells", "2", "--output_dir", str(o)]},
    {"script": "skills/scrnaseq-downstream/scripts/sc_regulon.py", "deps": ["click", "anndata", "numpy", "pandas", "scipy", "matplotlib", "seaborn"],
     "prep": lambda py, o: _make_sc_h5ad(py, o / "in.h5ad"), "args": lambda o: ["--input", str(o / "in.h5ad"), "--network", str(FIXTURES / "regulon_network.tsv"), "--group_by", "cell_type", "--min_targets", "3", "--output_dir", str(o)]},
    {"script": "skills/scrnaseq-downstream/scripts/sc_trajectory.py", "deps": ["click", "anndata", "scanpy", "numpy", "pandas", "scipy", "matplotlib"],
     "prep": lambda py, o: (_make_sc_h5ad(py, o / "in.h5ad"), subprocess.run([py, "-c", f"import scanpy as sc; a=sc.read_h5ad({str(o/'in.h5ad')!r}); sc.pp.neighbors(a, use_rep='X_pca', n_neighbors=8); a.write_h5ad({str(o/'in.h5ad')!r})"], check=True)),
     "args": lambda o: ["--input", str(o / "in.h5ad"), "--group_by", "cell_type", "--root_cluster", "T_cell", "--output_dir", str(o)]},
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


def test_read_loom_h5py(tmp_path: Path) -> None:
    import pytest

    missing = _missing_py_mods(sys.executable, ["anndata", "h5py", "numpy", "pandas", "scanpy", "scipy"])
    if missing:
        pytest.skip(f"missing python modules: {', '.join(missing)}")

    import h5py
    import numpy as np

    loom_path = tmp_path / "sample.loom"
    # Loom stores /matrix as (n_genes, n_cells)
    mat = np.array([[1, 0, 5], [2, 3, 0], [0, 4, 1], [6, 0, 2]], dtype=np.int32)
    with h5py.File(loom_path, "w") as f:
        f.create_dataset("matrix", data=mat)
        col = f.create_group("col_attrs")
        col.create_dataset("CellID", data=np.array([b"cell_1", b"cell_2", b"cell_3"]))
        col.create_dataset("batch", data=np.array([b"b1", b"b1", b"b2"]))
        col.create_dataset("X_pca", data=np.array([[0.1, 0.2], [0.3, 0.4], [0.5, 0.6]], dtype=np.float32))
        row = f.create_group("row_attrs")
        row.create_dataset("Gene", data=np.array([b"GENE1", b"GENE2", b"GENE3", b"GENE4"]))
        layers = f.create_group("layers")
        layers.create_dataset("spliced", data=mat)

    lib_dir = str(PLUGIN_DIR / "lib")
    if lib_dir not in sys.path:
        sys.path.insert(0, lib_dir)
    from _common import load_adata

    adata = load_adata(loom_path)
    assert adata.shape == (3, 4)
    assert list(adata.obs_names) == ["cell_1", "cell_2", "cell_3"]
    assert list(adata.var_names) == ["GENE1", "GENE2", "GENE3", "GENE4"]
    assert list(adata.obs["batch"]) == ["b1", "b1", "b2"]
    assert adata.obsm["X_pca"].shape == (3, 2)
    assert "spliced" in adata.layers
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
