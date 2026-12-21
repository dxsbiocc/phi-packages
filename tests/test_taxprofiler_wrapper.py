#!/usr/bin/env python3
"""Contract, schema-alignment, and Stage 0 -> Stage 1 -> Stage 2 integration tests
for the vendored nf-core/taxprofiler v2.0.1 wrapper (id: nf-core/workflows/taxprofiler).
"""
from __future__ import annotations

import csv
import gzip
import importlib.util
import json
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from typing import Any


REPO_ROOT = Path(__file__).resolve().parents[1]
TAXPROFILER_DIR = REPO_ROOT / "resources/wrappers/workflows/nf-core/taxprofiler"
SRA_SCRIPT = REPO_ROOT / "resources/wrappers/modules/local/sra_fastq_fetch/bin/fetch_sra_fastq.py"
MG_DIR = REPO_ROOT / "resources/plugins/metagenomics"


def _load_sra_module():
    spec = importlib.util.spec_from_file_location("fetch_sra_fastq", SRA_SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def _top_yaml_keys(yaml_text: str) -> list[str]:
    return re.findall(r"^([A-Za-z_][A-Za-z0-9_-]*):", yaml_text, flags=re.M)


def _yaml_scalar(yaml_text: str, key: str) -> str:
    m = re.search(rf"^{re.escape(key)}:\s*(.*)$", yaml_text, flags=re.M)
    assert m is not None, f"Missing YAML key {key!r}"
    return m.group(1).strip().strip("'\"")


def _find_rscript_with_metagenomics_deps() -> str | None:
    candidates = [
        shutil.which("Rscript"),
        "/opt/homebrew/bin/Rscript",
        "/Library/Frameworks/R.framework/Resources/bin/Rscript",
        "/usr/local/bin/Rscript",
    ]
    for cand in candidates:
        if not cand or not Path(cand).is_file():
            continue
        chk = subprocess.run(
            [
                cand,
                "-e",
                "stopifnot(requireNamespace('data.table', quietly=TRUE), "
                "requireNamespace('jsonlite', quietly=TRUE), "
                "requireNamespace('optparse', quietly=TRUE))",
            ],
            capture_output=True,
            text=True,
            check=False,
        )
        if chk.returncode == 0:
            return cand
    return None


class TestTaxprofilerWrapper(unittest.TestCase):
    def test_01_wrapper_contract_params_parity_and_database_schema_patch(self) -> None:
        wy_path = TAXPROFILER_DIR / "wrapper/wrapper.yaml"
        pj_path = TAXPROFILER_DIR / "wrapper/params.json"
        self.assertTrue(wy_path.is_file())
        self.assertTrue(pj_path.is_file())

        wy_text = wy_path.read_text(encoding="utf-8")
        self.assertEqual(
            set(_top_yaml_keys(wy_text)),
            {"id", "name", "summary", "params", "outputs"},
        )
        self.assertEqual(_yaml_scalar(wy_text, "id"), "nf-core/workflows/taxprofiler")
        name = _yaml_scalar(wy_text, "name")
        summary = _yaml_scalar(wy_text, "summary")
        self.assertTrue(1 <= len(name) <= 80)
        self.assertTrue(1 <= len(summary) <= 300)
        self.assertIn("taxpasta", summary.lower())
        self.assertIn("kraken2", summary.lower())

        params_json = json.loads(pj_path.read_text(encoding="utf-8"))
        self.assertIsNone(params_json["input"])
        self.assertIsNone(params_json["databases"])
        self.assertEqual(params_json["outdir"], "results/taxprofiler")
        self.assertNotIn("config_profile_name", params_json)

        # Verify all 14 profilers from schema_database.json are controllable via wrapper params
        db_schema = json.loads(
            (TAXPROFILER_DIR / "assets/schema_database.json").read_text(encoding="utf-8")
        )
        supported_tools = db_schema["items"]["properties"]["tool"]["enum"]
        self.assertEqual(len(supported_tools), 14)
        for tool in supported_tools:
            flag = f"run_{tool}"
            self.assertIn(f"  {flag}:", wy_text, f"Missing profiler toggle {flag} in wrapper.yaml")
            self.assertIn(flag, params_json, f"Missing default for {flag} in params.json")
            self.assertIs(params_json[flag], False)

        # Verify every key in params.json is declared under wrapper.yaml params:
        out_split = wy_text.split("\noutputs:\n", 1)[0]
        declared_params = set(re.findall(r"^  ([a-z][a-z0-9_]*):$", out_split, flags=re.M))
        self.assertEqual(set(params_json.keys()), declared_params)

        # Verify declared output directories match conf/modules.config publishDir paths
        modules_cfg = (TAXPROFILER_DIR / "conf/modules.config").read_text(encoding="utf-8")
        self.assertIn('${params.outdir}/taxpasta/', modules_cfg)
        self.assertIn('${params.outdir}/multiqc', modules_cfg)

        # Verify schema_database.json relative path bug is patched to ${projectDir}/../assets/
        init_nf = (
            TAXPROFILER_DIR
            / "subworkflows/local/utils_nfcore_taxprofiler_pipeline/main.nf"
        ).read_text(encoding="utf-8")
        self.assertIn(
            'samplesheetToList(databases, "${projectDir}/../assets/schema_database.json")',
            init_nf,
        )
        self.assertNotIn('samplesheetToList(databases, "assets/schema_database.json")', init_nf)

        # Byte parity of mirrored wrapper schema assets & zero test/pyc bloat
        for rel in (
            "nextflow_schema.json",
            "assets/schema_input.json",
            "assets/schema_database.json",
            "assets/multiqc_config.yml",
            "assets/methods_description_template.yml",
        ):
            src = TAXPROFILER_DIR / rel
            dst = TAXPROFILER_DIR / "wrapper" / rel
            self.assertTrue(src.is_file(), f"Missing {src}")
            self.assertTrue(dst.is_file(), f"Missing {dst}")
            self.assertEqual(src.read_bytes(), dst.read_bytes(), f"Drift in {rel}")

        self.assertTrue((TAXPROFILER_DIR / "wrapper/dag.mmd").is_file())
        self.assertEqual(list(TAXPROFILER_DIR.rglob("*.nf.test*")), [])
        self.assertEqual(list(TAXPROFILER_DIR.rglob("*.pyc")), [])

    def test_02_sra_fastq_fetch_emits_taxprofiler_v2_schema_and_runtime_valid_samplesheet(self) -> None:
        mod = _load_sra_module()
        schema = json.loads(
            (TAXPROFILER_DIR / "assets/schema_input.json").read_text(encoding="utf-8")
        )
        allowed_platforms = set(
            schema["items"]["properties"]["instrument_platform"]["enum"]
        )

        with tempfile.TemporaryDirectory() as tmp:
            outdir = Path(tmp) / "fastq"
            outdir.mkdir()
            fq_bytes = gzip.compress(b"@r1\nACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIII\n")
            for fn in (
                "SRR101_1.fastq.gz",
                "SRR101_2.fastq.gz",
                "SRR102.fastq.gz",
                "SRR103_1.fastq.gz",
                "SRR103_2.fastq.gz",
                "SRR104_1.fastq.gz",
                "SRR104_2.fastq.gz",
                "SRR105.fastq.gz",
                "SRR106.fastq.gz",
                "SRR107_1.fastq.gz",
                "SRR107_2.fastq.gz",
                "SRR108.fastq.gz",
                "SRR109_1.fastq.gz",
                "SRR109_2.fastq.gz",
                "SRR110_1.fastq.gz",
                "SRR110_2.fastq.gz",
            ):
                (outdir / fn).write_bytes(fq_bytes)

            # Covers:
            # 1) Multi-platform under SRS_MIX (Illumina PE + DNBSEQ SE) -> SRS_MIX_ILLUMINA / SRS_MIX_DNBSEQ
            # 2) Split long-read ONT & PACBIO_HIFI -> fastq_2 forced to ""
            # 3) Hybrid Illumina SE + Nanopore single-file under SRS_HYB -> SRS_HYB_ILLUMINA / SRS_HYB_OXFORD_NANOPORE
            # 4) Same-platform mixed PE + SE under SRS_END -> SRS_END_PE / SRS_END_SE
            # 5) Same-platform technical replicates under SRS_REP -> preserved as SRS_REP for perform_runmerging
            results: list[dict[str, Any]] = [
                {
                    "run_accession": "SRR101",
                    "sample_accession": "SRS_MIX",
                    "instrument_platform": "Illumina NovaSeq 6000",
                    "status": "succeeded",
                    "fastq_files": ["SRR101_1.fastq.gz", "SRR101_2.fastq.gz"],
                },
                {
                    "run_accession": "SRR102",
                    "sample_accession": "SRS_MIX",
                    "instrument_platform": "DNBSEQ-G400",
                    "status": "succeeded",
                    "fastq_files": ["SRR102.fastq.gz"],
                },
                {
                    "run_accession": "SRR103",
                    "sample_accession": "SRS_ONT",
                    "instrument_platform": "ONT",
                    "status": "succeeded",
                    "fastq_files": ["SRR103_1.fastq.gz", "SRR103_2.fastq.gz"],
                },
                {
                    "run_accession": "SRR104",
                    "sample_accession": "SRS_PB",
                    "instrument_platform": "PACBIO_HIFI",
                    "status": "succeeded",
                    "fastq_files": ["SRR104_1.fastq.gz", "SRR104_2.fastq.gz"],
                },
                {
                    "run_accession": "SRR105",
                    "sample_accession": "SRS_HYB",
                    "instrument_platform": "ILLUMINA",
                    "status": "succeeded",
                    "fastq_files": ["SRR105.fastq.gz"],
                },
                {
                    "run_accession": "SRR106",
                    "sample_accession": "SRS_HYB",
                    "instrument_platform": "OXFORD_NANOPORE",
                    "status": "succeeded",
                    "fastq_files": ["SRR106.fastq.gz"],
                },
                {
                    "run_accession": "SRR107",
                    "sample_accession": "SRS_END",
                    "instrument_platform": "ILLUMINA",
                    "status": "succeeded",
                    "fastq_files": ["SRR107_1.fastq.gz", "SRR107_2.fastq.gz"],
                },
                {
                    "run_accession": "SRR108",
                    "sample_accession": "SRS_END",
                    "instrument_platform": "ILLUMINA",
                    "status": "succeeded",
                    "fastq_files": ["SRR108.fastq.gz"],
                },
                {
                    "run_accession": "SRR109",
                    "sample_accession": "SRS_REP",
                    "instrument_platform": "ILLUMINA",
                    "status": "succeeded",
                    "fastq_files": ["SRR109_1.fastq.gz", "SRR109_2.fastq.gz"],
                },
                {
                    "run_accession": "SRR110",
                    "sample_accession": "SRS_REP",
                    "instrument_platform": "ILLUMINA",
                    "status": "succeeded",
                    "fastq_files": ["SRR110_1.fastq.gz", "SRR110_2.fastq.gz"],
                },
            ]

            mod.write_outputs(
                outdir,
                results,
                source_priority="ena_first",
                max_concurrent=2,
                threads=2,
                include_technical=True,
                verify_gzip=True,
                target_pipeline="taxprofiler",
                sample_id_by="sample",
                path_mode="absolute",
            )

            with (outdir / "samplesheet.csv").open("r", encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh))
            self.assertEqual(len(rows), 10)

            seen_fq1: set[str] = set()
            seen_fq2: set[str] = set()
            seen_sample_run: set[tuple[str, str]] = set()
            endedness_by_sample: dict[str, set[bool]] = {}
            platforms_by_sample: dict[str, set[str]] = {}

            for r in rows:
                self.assertIn(r["instrument_platform"], allowed_platforms)
                self.assertRegex(r["sample"], r"^[^\s]+$")
                self.assertRegex(r["run_accession"], r"^[^\s]+$")
                self.assertTrue(Path(r["fastq_1"]).is_file())
                self.assertNotIn(r["fastq_1"], seen_fq1)
                seen_fq1.add(r["fastq_1"])

                if r["fastq_2"]:
                    self.assertTrue(Path(r["fastq_2"]).is_file())
                    self.assertNotIn(r["fastq_2"], seen_fq2)
                    seen_fq2.add(r["fastq_2"])

                sr_key = (r["sample"], r["run_accession"])
                self.assertNotIn(sr_key, seen_sample_run)
                seen_sample_run.add(sr_key)

                # Runtime Groovy rule: ONT and PACBIO_SMRT MUST have empty fastq_2
                if r["instrument_platform"] in ("OXFORD_NANOPORE", "PACBIO_SMRT"):
                    self.assertEqual(r["fastq_2"], "")

                # Runtime Groovy rule: runs sharing a sample must share single_end AND platform
                single_end = bool(
                    r["fastq_1"]
                    and not r["fastq_2"]
                    and r["instrument_platform"] not in ("OXFORD_NANOPORE", "PACBIO_SMRT")
                )
                endedness_by_sample.setdefault(r["sample"], set()).add(single_end)
                platforms_by_sample.setdefault(r["sample"], set()).add(r["instrument_platform"])

            for smp, ends in endedness_by_sample.items():
                self.assertEqual(len(ends), 1, f"Mixed single_end within sample {smp}: {ends}")
            for smp, plats in platforms_by_sample.items():
                self.assertEqual(len(plats), 1, f"Mixed platforms within sample {smp}: {plats}")

            by_run = {r["run_accession"]: r for r in rows}
            self.assertEqual(by_run["SRR101"]["sample"], "SRS_MIX_ILLUMINA")
            self.assertEqual(by_run["SRR102"]["sample"], "SRS_MIX_DNBSEQ")
            self.assertEqual(by_run["SRR103"]["instrument_platform"], "OXFORD_NANOPORE")
            self.assertEqual(by_run["SRR104"]["instrument_platform"], "PACBIO_SMRT")
            self.assertEqual(by_run["SRR105"]["sample"], "SRS_HYB_ILLUMINA")
            self.assertEqual(by_run["SRR106"]["sample"], "SRS_HYB_OXFORD_NANOPORE")
            self.assertEqual(by_run["SRR107"]["sample"], "SRS_END_PE")
            self.assertEqual(by_run["SRR108"]["sample"], "SRS_END_SE")
            self.assertEqual(by_run["SRR109"]["sample"], "SRS_REP")
            self.assertEqual(by_run["SRR110"]["sample"], "SRS_REP")

    def test_03_downstream_metagenomics_profiling_ingests_taxpasta_and_bracken(self) -> None:
        rscript = _find_rscript_with_metagenomics_deps()
        if not rscript:
            self.skipTest("Rscript with data.table/jsonlite/optparse not installed on this host")

        inspect_r = MG_DIR / "skills/metagenomics-profiling/scripts/mg_inspect.R"
        merge_r = MG_DIR / "skills/metagenomics-profiling/scripts/mg_merge.R"
        common_r = MG_DIR / "lib/_common.R"

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "results/taxprofiler"
            tp_dir = root / "taxpasta"
            br_dir = root / "bracken/db1"
            tp_dir.mkdir(parents=True)
            br_dir.mkdir(parents=True)

            # Annotated multi-rank TaxPasta output (--taxpasta_add_name --taxpasta_add_rank --taxpasta_add_lineage)
            (tp_dir / "kraken2_db1.tsv").write_text(
                "taxonomy_id\tname\trank\tlineage\tS1_db1.kraken2.report\tS2_db1.kraken2.report\n"
                "0\tunclassified\tno rank\t\t50\t30\n"
                "2\tBacteria\tsuperkingdom\tcellular organisms;Bacteria\t1500\t1600\n"
                "562\tEscherichia coli\tspecies\tcellular organisms;Bacteria;Escherichia coli\t900\t400\n"
                "817\tBacteroides fragilis\tspecies\tcellular organisms;Bacteria;Bacteroides fragilis\t600\t1200\n",
                encoding="utf-8",
            )

            # Per-sample Bracken TSVs to verify --format auto detection of Bracken headers
            header = "name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads\n"
            (br_dir / "S1.bracken.tsv").write_text(
                header + "Escherichia coli\t562\tS\t800\t100\t900\t0.60\n"
                "Bacteroides fragilis\t817\tS\t550\t50\t600\t0.40\n",
                encoding="utf-8",
            )
            (br_dir / "S2.bracken.tsv").write_text(
                header + "Escherichia coli\t562\tS\t350\t50\t400\t0.25\n"
                "Bacteroides fragilis\t817\tS\t1100\t100\t1200\t0.75\n",
                encoding="utf-8",
            )

            # 1. mg_inspect.R classifies taxpasta separately from raw kraken_bracken
            insp = subprocess.run(
                [rscript, str(inspect_r), "--input_dir", str(root), "--max_depth", "4"],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(insp.returncode, 0, insp.stderr)
            insp_json = json.loads(insp.stdout.strip().splitlines()[-1])
            self.assertEqual(insp_json["detected_counts"]["taxpasta"], 1)
            self.assertEqual(insp_json["detected_counts"]["kraken_bracken"], 2)
            self.assertIn("metagenomics-profiling", insp_json["recommended_routes"])

            # 2. mg_merge.R --format auto on taxpasta extracts only species rows & strips profiler suffixes
            out_tp = Path(tmp) / "merged_tp"
            m_tp = subprocess.run(
                [
                    rscript,
                    str(merge_r),
                    "--input_dir",
                    str(tp_dir),
                    "--format",
                    "auto",
                    "--rank",
                    "S",
                    "--output_dir",
                    str(out_tp),
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(m_tp.returncode, 0, m_tp.stderr)
            m_tp_json = json.loads(m_tp.stdout.strip().splitlines()[-1])
            self.assertEqual(m_tp_json["format"], "taxpasta")
            self.assertEqual(m_tp_json["n_taxa"], 2)
            self.assertEqual(m_tp_json["n_samples"], 2)
            self.assertEqual(m_tp_json["value_kind"], "counts")

            with (out_tp / "merged_taxpasta_S.tsv").open("r", encoding="utf-8") as fh:
                tp_merged = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(
                tp_merged,
                [
                    {"taxon": "Escherichia coli", "S1_db1": "900", "S2_db1": "400"},
                    {"taxon": "Bacteroides fragilis", "S1_db1": "600", "S2_db1": "1200"},
                ],
            )

            # 3. Direct read_abundance_matrix() on single-rank annotated TaxPasta strips metadata cols
            single_rank_tp = Path(tmp) / "bracken_taxpasta.tsv"
            single_rank_tp.write_text(
                "taxonomy_id\tname\trank\tS1\tS2\n"
                "562\tEscherichia coli\tspecies\t900\t400\n"
                "817\tBacteroides fragilis\tspecies\t600\t1200\n",
                encoding="utf-8",
            )
            r_check = subprocess.run(
                [
                    rscript,
                    "-e",
                    f"source({str(common_r)!r}); "
                    f"m <- read_abundance_matrix({str(single_rank_tp)!r}); "
                    "stopifnot(identical(colnames(m), c('S1', 'S2'))); "
                    "stopifnot(identical(rownames(m), c('Escherichia coli', 'Bacteroides fragilis'))); "
                    "stopifnot(m['Escherichia coli', 'S1'] == 900)",
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(r_check.returncode, 0, r_check.stderr)

            # 4. mg_merge.R --format auto on Bracken folder detects Bracken instead of headerless Kraken2
            out_br = Path(tmp) / "merged_br"
            m_br = subprocess.run(
                [
                    rscript,
                    str(merge_r),
                    "--input_dir",
                    str(br_dir),
                    "--format",
                    "auto",
                    "--rank",
                    "S",
                    "--output_dir",
                    str(out_br),
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(m_br.returncode, 0, m_br.stderr)
            m_br_json = json.loads(m_br.stdout.strip().splitlines()[-1])
            self.assertEqual(m_br_json["format"], "bracken")
            self.assertEqual(m_br_json["n_taxa"], 2)
            self.assertEqual(m_br_json["n_samples"], 2)


if __name__ == "__main__":
    unittest.main()
