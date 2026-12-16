#!/usr/bin/env python3
"""Per-plugin end-to-end script test suite for `bulk-rna-seq`.

Runs both directly (`python3 tests/test_scripts.py [--python PATH] [--rscript PATH]`)
and under pytest (`pytest resources/plugins/bulk-rna-seq/tests/test_scripts.py`).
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
        "script": "skills/rnaseq-preprocess/scripts/rna_inspect.R",
        "deps": ["jsonlite", "data.table"],
        "args": lambda out: [
            "--matrix", str(FIXTURES / "counts_matrix.tsv"),
            "--metadata", str(FIXTURES / "sample_metadata.tsv"),
            "--sample_col", "sample_id", "--group_col", "group",
        ],
    },
    {
        "script": "skills/rnaseq-preprocess/scripts/rna_qc.R",
        "deps": ["jsonlite", "data.table", "edgeR", "ggplot2", "patchwork"],
        "args": lambda out: [
            "--input", str(FIXTURES / "counts_matrix.tsv"),
            "--metadata", str(FIXTURES / "sample_metadata.tsv"),
            "--sample_col", "sample_id", "--group_col", "group", "--output_dir", str(out),
        ],
    },
    {
        "script": "skills/rnaseq-preprocess/scripts/rna_batch_correct.R",
        "deps": ["jsonlite", "data.table", "limma", "ggplot2", "patchwork"],
        "args": lambda out: [
            "--input", str(FIXTURES / "expr_matrix.tsv"),
            "--metadata", str(FIXTURES / "sample_metadata.tsv"),
            "--sample_col", "sample_id", "--batch_col", "batch",
            "--group_col", "group", "--method", "limma", "--input_scale", "log2",
            "--output_dir", str(out),
        ],
    },
    {
        "script": "skills/rnaseq-preprocess/scripts/rna_id_map.R",
        "deps": ["jsonlite", "data.table"],
        "args": lambda out: [
            "--input", str(FIXTURES / "ensembl_counts.tsv"),
            "--mapping_table", str(FIXTURES / "id_mapping.tsv"),
            "--from_col", "ensembl_id", "--to_col", "symbol",
            "--output", str(out / "mapped.tsv"),
        ],
    },
    {
        "script": "skills/rnaseq-preprocess/scripts/rna_tximport.R",
        "deps": ["jsonlite", "data.table", "tximport"],
        "args": lambda out: [
            "--quant_dir", str(FIXTURES / "quant_dir"),
            "--tx2gene", str(FIXTURES / "tx2gene.tsv"),
            "--output_dir", str(out),
        ],
    },
    {
        "script": "skills/rnaseq-preprocess/scripts/rna_geo_import.R",
        "deps": ["jsonlite", "data.table", "limma"],
        "args": lambda out: [
            "--series_matrix", str(FIXTURES / "geo_series_matrix.txt"),
            "--platform_table", str(FIXTURES / "geo_platform.tsv"),
            "--probe_col", "ID", "--gene_col", "Gene Symbol", "--output_dir", str(out),
        ],
    },
    {
        "script": "skills/rnaseq-de-enrichment/scripts/rna_de.R",
        "deps": ["jsonlite", "data.table", "edgeR", "ggplot2", "ggrepel"],
        "args": lambda out: [
            "--counts", str(FIXTURES / "counts_matrix.tsv"),
            "--metadata", str(FIXTURES / "sample_metadata.tsv"),
            "--sample_col", "sample_id", "--group_col", "group",
            "--case", "Case", "--control", "Control",
            "--method", "edger", "--output_dir", str(out),
        ],
    },
    {
        "script": "skills/rnaseq-de-enrichment/scripts/rna_compare.R",
        "deps": ["jsonlite", "data.table", "ggplot2"],
        "args": lambda out: [
            "--inputs", f"A={FIXTURES / 'de_table.tsv'},B={FIXTURES / 'de_table_other.tsv'}",
            "--output_dir", str(out),
        ],
    },
    {
        "script": "skills/rnaseq-de-enrichment/scripts/rna_ora.R",
        "deps": ["jsonlite", "data.table", "clusterProfiler", "ggplot2"],
        "args": lambda out: [
            "--de_table", str(FIXTURES / "de_table.tsv"),
            "--gmt", str(FIXTURES / "pathways.gmt"),
            "--min_set_size", "3", "--output_dir", str(out),
        ],
    },
    {
        "script": "skills/rnaseq-de-enrichment/scripts/rna_gsea.R",
        "deps": ["jsonlite", "data.table", "fgsea", "ggplot2"],
        "args": lambda out: [
            "--de_table", str(FIXTURES / "de_table.tsv"),
            "--gmt", str(FIXTURES / "pathways.gmt"),
            "--min_set_size", "3", "--output_dir", str(out),
        ],
    },
    {
        "script": "skills/rnaseq-de-enrichment/scripts/rna_pathway_score.R",
        "deps": ["jsonlite", "data.table", "GSVA", "limma", "pheatmap"],
        "args": lambda out: [
            "--input", str(FIXTURES / "expr_matrix.tsv"),
            "--metadata", str(FIXTURES / "sample_metadata.tsv"),
            "--gmt", str(FIXTURES / "pathways.gmt"),
            "--sample_col", "sample_id", "--group_col", "group",
            "--method", "ssgsea", "--min_set_size", "3", "--output_dir", str(out),
        ],
    },
    {
        "script": "skills/rnaseq-de-enrichment/scripts/rna_timecourse.R",
        "deps": ["jsonlite", "data.table", "edgeR", "limma", "splines", "ggplot2"],
        "args": lambda out: [
            "--counts", str(FIXTURES / "counts_matrix.tsv"),
            "--metadata", str(FIXTURES / "sample_metadata.tsv"),
            "--sample_col", "sample_id", "--group_col", "group",
            "--time_col", "time", "--spline_df", "2", "--output_dir", str(out),
        ],
    },
    {
        "script": "skills/rnaseq-de-enrichment/scripts/rna_fetch_genesets.R",
        "deps": ["jsonlite", "msigdbr"],
        "args": lambda out: ["--species", "human", "--collection", "H", "--output_dir", str(out)],
        "requires_network": True,
    },
    {
        "script": "skills/rnaseq-downstream/scripts/rna_coexpression.R",
        "deps": ["jsonlite", "data.table", "impute", "WGCNA", "ggplot2", "pheatmap"],
        "args": lambda out: [
            "--input", str(FIXTURES / "expr_matrix.tsv"),
            "--metadata", str(FIXTURES / "sample_metadata.tsv"),
            "--sample_col", "sample_id", "--min_module_size", "5",
            "--power", "6", "--output_dir", str(out),
        ],
    },
    {
        "script": "skills/rnaseq-downstream/scripts/rna_nine_quadrant.R",
        "deps": ["jsonlite", "data.table", "ggplot2", "ggrepel"],
        "args": lambda out: [
            "--rna_de", str(FIXTURES / "de_table.tsv"),
            "--other_de", str(FIXTURES / "de_table_other.tsv"),
            "--other_label", "ATAC", "--output_dir", str(out),
        ],
    },
    {
        "script": "skills/rnaseq-downstream/scripts/rna_regulon.R",
        "deps": ["jsonlite", "data.table", "decoupleR", "ggplot2"],
        "args": lambda out: [
            "--input", str(FIXTURES / "de_table.tsv"),
            "--network", str(FIXTURES / "tf_network.tsv"),
            "--stat_col", "stat", "--min_targets", "5", "--output_dir", str(out),
        ],
    },
    {
        "script": "skills/rnaseq-downstream/scripts/rna_splicing.R",
        "deps": ["jsonlite", "data.table", "ggplot2"],
        "args": lambda out: [
            "--splicing_inputs", str(FIXTURES / "rmats_se.tsv"),
            "--output_dir", str(out),
        ],
    },
    {
        "script": "skills/rnaseq-downstream/scripts/rna_stemness.R",
        "deps": ["jsonlite", "data.table", "ggplot2"],
        "args": lambda out: [
            "--input", str(FIXTURES / "expr_matrix.tsv"),
            "--metadata", str(FIXTURES / "sample_metadata.tsv"),
            "--sample_col", "sample_id", "--group_col", "group",
            "--weights", str(FIXTURES / "stemness_weights.tsv"),
            "--output_dir", str(out),
        ],
    },
    {
        "script": "skills/rnaseq-downstream/scripts/rna_tme_deconv.R",
        "deps": ["jsonlite", "data.table", "nnls", "ggplot2"],
        "args": lambda out: [
            "--input", str(FIXTURES / "expr_matrix.tsv"),
            "--metadata", str(FIXTURES / "sample_metadata.tsv"),
            "--sample_col", "sample_id", "--group_col", "group",
            "--signature_matrix", str(FIXTURES / "tme_signatures.tsv"),
            "--method", "nnls", "--output_dir", str(out),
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
