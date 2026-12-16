#!/usr/bin/env python3
"""Per-plugin end-to-end script test suite for `metagenomics`.

Runs both directly (`python3 tests/test_scripts.py [--python PATH] [--rscript PATH]`)
and under pytest (`pytest resources/plugins/metagenomics/tests/test_scripts.py`).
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
        "script": "skills/metagenomics-profiling/scripts/mg_inspect.R",
        "deps": ["optparse", "jsonlite"],
        "args": lambda out: ["--input_dir", str(FIXTURES / "bracken_reports")],
    },
    {
        "script": "skills/metagenomics-profiling/scripts/mg_merge.R",
        "deps": ["optparse", "jsonlite", "data.table"],
        "args": lambda out: [
            "--input_dir", str(FIXTURES / "bracken_reports"),
            "--format", "bracken", "--output_dir", str(out),
        ],
    },
    {
        "script": "skills/metagenomics-profiling/scripts/mg_decontam.R",
        "deps": ["optparse", "jsonlite", "data.table", "decontam", "ggplot2"],
        "args": lambda out: [
            "--input", str(FIXTURES / "taxa_counts.tsv"),
            "--metadata", str(FIXTURES / "sample_metadata.tsv"),
            "--sample_col", "sample_id", "--neg_col", "is_neg",
            "--conc_col", "dna_conc", "--method", "prevalence", "--output_dir", str(out),
        ],
    },
    {
        "script": "skills/metagenomics-profiling/scripts/mg_diversity.R",
        "deps": ["optparse", "jsonlite", "data.table", "vegan", "ggplot2", "patchwork"],
        "args": lambda out: [
            "--input", str(FIXTURES / "taxa_counts.tsv"),
            "--metadata", str(FIXTURES / "sample_metadata.tsv"),
            "--sample_col", "sample_id", "--group_col", "group",
            "--permutations", "99", "--output_dir", str(out),
        ],
    },
    {
        "script": "skills/metagenomics-profiling/scripts/mg_differential.R",
        "deps": ["optparse", "jsonlite", "data.table", "ggplot2", "ggrepel"],
        "args": lambda out: [
            "--input", str(FIXTURES / "taxa_counts.tsv"),
            "--metadata", str(FIXTURES / "sample_metadata.tsv"),
            "--sample_col", "sample_id", "--group_col", "group",
            "--reference_level", "Control", "--method", "wilcox_clr",
            "--output_dir", str(out),
        ],
    },
    {
        "script": "skills/metagenomics-profiling/scripts/mg_hurdle_da.R",
        "deps": ["optparse", "jsonlite", "data.table", "ggplot2", "ggrepel"],
        "args": lambda out: [
            "--input", str(FIXTURES / "taxa_counts.tsv"),
            "--metadata", str(FIXTURES / "sample_metadata.tsv"),
            "--sample_col", "sample_id", "--group_col", "group",
            "--case", "Case", "--control", "Control", "--output_dir", str(out),
        ],
    },
    {
        "script": "skills/metagenomics-profiling/scripts/mg_classify.R",
        "deps": ["optparse", "jsonlite", "data.table", "ranger", "pROC", "ggplot2", "patchwork"],
        "prep": lambda py, out: (out / "binary_meta.tsv").write_text(
            "\n".join(
                ln for ln in (FIXTURES / "sample_metadata.tsv").read_text(encoding="utf-8").splitlines()
                if not ln.startswith("NEG_")
            ) + "\n",
            encoding="utf-8",
        ),
        "args": lambda out: [
            "--input", str(FIXTURES / "taxa_counts.tsv"),
            "--metadata", str(out / "binary_meta.tsv"),
            "--sample_col", "sample_id", "--group_col", "group",
            "--positive_class", "Case", "--folds", "3", "--num_trees", "50",
            "--output_dir", str(out),
        ],
    },
    {
        "script": "skills/metagenomics-profiling/scripts/mg_function.R",
        "deps": ["optparse", "jsonlite", "data.table"],
        "args": lambda out: [
            "--input", str(FIXTURES / "humann_pathways.tsv"),
            "--norm", "relab", "--output_dir", str(out),
        ],
    },
    {
        "script": "skills/metagenomics-profiling/scripts/mg_network.R",
        "deps": ["optparse", "jsonlite", "data.table", "igraph", "ggplot2"],
        "args": lambda out: [
            "--input", str(FIXTURES / "taxa_counts.tsv"),
            "--min_prevalence", "0.2", "--min_abs_r", "0.3",
            "--output_dir", str(out),
        ],
    },
    {
        "script": "skills/metagenomics-profiling/scripts/mg_plot.R",
        "deps": ["optparse", "jsonlite", "data.table", "ggplot2", "pheatmap", "RColorBrewer"],
        "args": lambda out: [
            "--input", str(FIXTURES / "taxa_counts.tsv"),
            "--metadata", str(FIXTURES / "sample_metadata.tsv"),
            "--sample_col", "sample_id", "--group_col", "group",
            "--top_n", "10", "--heatmap_n", "10", "--output_dir", str(out),
        ],
    },
    {
        "script": "skills/metagenomics-amplicon/scripts/mg_unifrac.R",
        "deps": ["optparse", "jsonlite", "data.table", "ape", "GUniFrac", "vegan", "ggplot2"],
        "args": lambda out: [
            "--asv_table", str(FIXTURES / "taxa_counts.tsv"),
            "--tree", str(FIXTURES / "asv_tree.nwk"),
            "--metadata", str(FIXTURES / "sample_metadata.tsv"),
            "--sample_col", "sample_id", "--group_col", "group",
            "--permutations", "99", "--output_dir", str(out),
        ],
    },
    {
        "script": "skills/metagenomics-mag/scripts/mg_mag_qc.R",
        "deps": ["optparse", "jsonlite", "data.table", "ggplot2"],
        "args": lambda out: [
            "--checkm", str(FIXTURES / "checkm_summary.tsv"),
            "--quast", str(FIXTURES / "quast_summary.tsv"),
            "--output_dir", str(out),
        ],
    },
    {
        "script": "skills/metagenomics-mag/scripts/mg_mag_table.R",
        "deps": ["optparse", "jsonlite", "data.table", "ggplot2"],
        "args": lambda out: [
            "--qc_table", str(FIXTURES / "mag_qc_table.tsv"),
            "--gtdb", str(FIXTURES / "gtdbtk_summary.tsv"),
            "--coverm", str(FIXTURES / "coverm_abundance.tsv"),
            "--drep", str(FIXTURES / "drep_cdb.csv"),
            "--output_dir", str(out),
        ],
    },
    {
        "script": "skills/metagenomics-mag/scripts/mg_mag_function.R",
        "deps": ["optparse", "jsonlite", "data.table"],
        "args": lambda out: [
            "--eggnog_dir", str(FIXTURES / "eggnog_dir"),
            "--output_dir", str(out),
        ],
    },
    {
        "script": "skills/metagenomics-mag/scripts/mg_mag_traits.R",
        "deps": ["optparse", "jsonlite", "data.table", "pheatmap"],
        "args": lambda out: [
            "--ko_matrix", str(FIXTURES / "ko_matrix.tsv"),
            "--amr_table", str(FIXTURES / "amr_table.tsv"),
            "--output_dir", str(out),
        ],
    },
    {
        "script": "skills/metagenomics-mag/scripts/mg_mag_tree.R",
        "deps": ["optparse", "jsonlite", "ape", "ggtree", "ggplot2"],
        "args": lambda out: [
            "--tree", str(FIXTURES / "mag_tree.nwk"),
            "--output_dir", str(out),
        ],
    },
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
