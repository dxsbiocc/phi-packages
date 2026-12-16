#!/usr/bin/env python3
"""Per-plugin end-to-end script test suite for `computational-pathology`.

Runs both directly (`python3 tests/test_scripts.py [--python PATH] [--rscript PATH]`)
and under pytest (`pytest resources/plugins/computational-pathology/tests/test_scripts.py`).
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

SCRIPT_CASES = [
    {
        "script": "skills/pathology-cohort-mil/scripts/path_slide_pooling.py",
        "deps": ["click", "numpy", "pandas", "matplotlib"],
        "args": lambda o: ["--tiles", str(FIXTURES / "tile_features.tsv"), "--pooling", "summary_stats", "--output-dir", str(o)],
        "check": lambda payload, o: _assert_ddof1_slide_pooling(o),
    },
    {
        "script": "skills/pathology-cohort-mil/scripts/path_cohort_mil.py",
        "deps": ["click", "numpy", "pandas", "scipy", "matplotlib"],
        "prep": lambda py, o: subprocess.run([py, str(PLUGIN_DIR / "skills/pathology-cohort-mil/scripts/path_slide_pooling.py"),
                                              "--tiles", str(FIXTURES / "tile_features.tsv"), "--pooling", "summary_stats", "--output-dir", str(o / "pool")], check=True, capture_output=True),
        "args": lambda o: ["--labels", str(FIXTURES / "slide_labels.tsv"), "--target-col", "grade_high",
                           "--slide-features", str(o / "pool/slide_level_features.tsv"), "--mode", "pooled_linear",
                           "--n-splits", "5", "--output-dir", str(o)],
        "check": lambda payload, o: _assert(payload.get("patient_leakage_verified") is True, "patient leakage check failed"),
    },
    {
        "script": "skills/pathology-ingest-qc/scripts/path_tile_qc.py",
        "deps": ["click", "numpy", "pandas", "matplotlib"],
        "args": lambda o: ["--input", str(FIXTURES / "tile_qc.tsv"), "--output-dir", str(o)],
    },
    {
        "script": "skills/pathology-ingest-qc/scripts/path_inspect_slide.py",
        "deps": ["click", "PIL", "numpy", "tifffile"],
        "prep": lambda py, o: subprocess.run([py, "-c", f"import numpy as np, tifffile; tifffile.imwrite({str(o/'sample.tif')!r}, np.full((64,64,3), 200, dtype=np.uint8))"], check=True),
        "args": lambda o: ["--input", str(o / "sample.tif"), "--output", str(o / "slide_info.json")],
    },
    {
        "script": "skills/pathology-ingest-qc/scripts/path_idc_manifest.py",
        "deps": ["click", "pandas", "pydicom"],
        "prep": lambda py, o: subprocess.run([py, "-c",
            f"from pathlib import Path; import numpy as np, tifffile; "
            f"d=Path({str(o/'idc_cohort')!r}); d.mkdir(exist_ok=True); "
            f"tifffile.imwrite(d/'SL01.tif', np.full((64,64,3), 200, dtype=np.uint8))"
        ], check=True),
        "args": lambda o: ["--input-dir", str(o / "idc_cohort"), "--output", str(o / "idc_manifest.tsv")],
    },
    {
        "script": "skills/pathology-morphology-features/scripts/path_extract_tile_features.py",
        "deps": ["click", "PIL", "numpy", "pandas", "matplotlib"],
        "prep": lambda py, o: subprocess.run([py, "-c",
            f"from pathlib import Path; from PIL import Image; import numpy as np; "
            f"d=Path({str(o/'tiles')!r}); d.mkdir(exist_ok=True); "
            f"[Image.fromarray(np.full((64,64,3), 180+i*5, dtype=np.uint8)).save(d/f'SL01_t{{i}}.png') for i in range(4)]; "
            f"(d/'tiles_index.tsv').write_text('tile_id\\tslide_id\\ttile_path\\n' + '\\n'.join(f'T{{i}}\\tSL01\\t{{d}}/SL01_t{{i}}.png' for i in range(4)) + '\\n')"
        ], check=True),
        "args": lambda o: ["--tiles", str(o / "tiles/tiles_index.tsv"), "--output-dir", str(o)],
    },
    {
        "script": "skills/pathology-morphology-features/scripts/path_spatial_corr.py",
        "deps": ["click", "numpy", "pandas", "scipy", "matplotlib"],
        "args": lambda o: ["--expression", str(FIXTURES / "spot_expression.tsv"), "--pathology", str(FIXTURES / "spot_pathology.tsv"), "--output-dir", str(o)],
    },
    {
        "script": "skills/pathology-spatial-bridge/scripts/path_register_coords.py",
        "deps": ["click", "numpy", "pandas", "matplotlib"],
        "args": lambda o: ["--landmarks", str(FIXTURES / "landmarks.tsv"), "--coords-table", str(FIXTURES / "coords_table.tsv"), "--mode", "affine", "--output-dir", str(o)],
    },
    {
        "script": "skills/pathology-spatial-bridge/scripts/path_tile_aggregate.py",
        "deps": ["click", "numpy", "pandas", "scipy", "anndata"],
        "args": lambda o: ["--tiles", str(FIXTURES / "tile_features.tsv"), "--spots", str(FIXTURES / "spots.tsv"), "--output", str(o / "agg.h5ad")],
    },
    {
        "script": "skills/pathology-spatial-bridge/scripts/path_to_anndata.py",
        "deps": ["click", "numpy", "pandas", "anndata"],
        "args": lambda o: ["--features", str(FIXTURES / "tile_features.tsv"), "--level", "0", "--output", str(o / "tiles.h5ad")],
    },
]

def _assert(cond: bool, msg: str) -> None:
    assert cond, msg

def _assert_ddof1_slide_pooling(out_dir: Path) -> None:
    lines = [ln for ln in (FIXTURES / "tile_features.tsv").read_text(encoding="utf-8").splitlines() if ln.strip()]
    hdr = lines[0].split("\t")
    vals = [float(dict(zip(hdr, ln.split("\t")))["hema_od_mean"]) for ln in lines[1:] if ln.split("\t")[1] == "SL01"]
    mu = sum(vals) / len(vals)
    exp = math.sqrt(sum((x - mu) ** 2 for x in vals) / (len(vals) - 1))
    slines = [ln for ln in (out_dir / "slide_level_features.tsv").read_text(encoding="utf-8").splitlines() if ln.strip()]
    shdr = slines[0].split("\t")
    got = float([dict(zip(shdr, ln.split("\t"))) for ln in slines[1:] if ln.split("\t")[0] == "SL01"][0]["hema_od_mean__std"])
    assert abs(got - round(exp, 6)) < 1e-5, f"ddof=1 mismatch: got {got}, exp {exp}"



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
