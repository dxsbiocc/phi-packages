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

        # RT-3b: Verify no taxprofiler module collapses multiline `samtools --version` via `echo $(samtools --version 2>&1)`
        for nf_file in (TAXPROFILER_DIR / "modules").rglob("main.nf"):
            nf_txt = nf_file.read_text(encoding="utf-8")
            self.assertNotIn(
                "echo \\$(samtools --version",
                nf_txt,
                f"Unsafe multiline samtools --version capture in {nf_file}",
            )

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

                if r["instrument_platform"] in ("OXFORD_NANOPORE", "PACBIO_SMRT"):
                    self.assertEqual(r["fastq_2"], "")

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

    def test_03_downstream_metagenomics_profiling_ingests_real_taxprofiler_outputs(self) -> None:
        rscript = _find_rscript_with_metagenomics_deps()
        if not rscript:
            self.skipTest("Rscript with data.table/jsonlite/optparse not installed on this host")

        inspect_r = MG_DIR / "skills/metagenomics-profiling/scripts/mg_inspect.R"
        merge_r = MG_DIR / "skills/metagenomics-profiling/scripts/mg_merge.R"
        common_r = MG_DIR / "lib/_common.R"

        # RT-9 static check: no bare dev.off() in metagenomics R scripts
        for r_file in MG_DIR.rglob("*.R"):
            for ln in r_file.read_text(encoding="utf-8").splitlines():
                if "dev.off()" in ln:
                    self.assertIn("invisible(dev.off())", ln, f"Bare dev.off() in {r_file}: {ln}")

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "results/taxprofiler"
            tp_dir = root / "taxpasta"
            br_dir = root / "bracken/gut8_br"
            tp_dir.mkdir(parents=True)
            br_dir.mkdir(parents=True)

            # Real nf-core/taxprofiler v2.0.1 TaxPasta outputs:
            # 1) bracken_gut8_br.tsv (species-only, sample columns `<sample>_<db>.bracken`)
            (tp_dir / "bracken_gut8_br.tsv").write_text(
                "taxonomy_id\tname\trank\tlineage\tS1_gut8_br.bracken\tS2_gut8_br.bracken\n"
                "817\tBacteroides fragilis\tspecies\tcellular organisms;Bacteria;Bacteroidota;Bacteroidia;Bacteroidales;Bacteroidaceae;Bacteroides;Bacteroides fragilis\t110\t230\n"
                "818\tBacteroides thetaiotaomicron\tspecies\tcellular organisms;Bacteria;Bacteroidota;Bacteroidia;Bacteroidales;Bacteroidaceae;Bacteroides;Bacteroides thetaiotaomicron\t390\t170\n"
                "562\tEscherichia coli\tspecies\tcellular organisms;Bacteria;Pseudomonadota;Gammaproteobacteria;Enterobacterales;Enterobacteriaceae;Escherichia;Escherichia coli\t900\t400\n",
                encoding="utf-8",
            )
            # 2) kraken2_gut8_k2.tsv (non-cumulative direct counts: 0 on genus/phylum rows, counts on species rows!)
            (tp_dir / "kraken2_gut8_k2.tsv").write_text(
                "taxonomy_id\tname\trank\tlineage\tS1_gut8_k2.kraken2.kraken2.report\tS2_gut8_k2.kraken2.kraken2.report\n"
                "0\t\t\t\t15000\t22000\n"
                "1\troot\tno rank\t\t0\t0\n"
                "2\tBacteria\tsuperkingdom\tcellular organisms;Bacteria\t5\t10\n"
                "976\tBacteroidota\tphylum\tcellular organisms;Bacteria;Bacteroidota\t0\t0\n"
                "816\tBacteroides\tgenus\tcellular organisms;Bacteria;Bacteroidota;Bacteroidia;Bacteroidales;Bacteroidaceae;Bacteroides\t0\t0\n"
                "817\tBacteroides fragilis\tspecies\tcellular organisms;Bacteria;Bacteroidota;Bacteroidia;Bacteroidales;Bacteroidaceae;Bacteroides;Bacteroides fragilis\t110\t230\n"
                "818\tBacteroides thetaiotaomicron\tspecies\tcellular organisms;Bacteria;Bacteroidota;Bacteroidia;Bacteroidales;Bacteroidaceae;Bacteroides;Bacteroides thetaiotaomicron\t390\t170\n"
                "1224\tPseudomonadota\tphylum\tcellular organisms;Bacteria;Pseudomonadota\t0\t0\n"
                "561\tEscherichia\tgenus\tcellular organisms;Bacteria;Pseudomonadota;Gammaproteobacteria;Enterobacterales;Enterobacteriaceae;Escherichia\t0\t0\n"
                "562\tEscherichia coli\tspecies\tcellular organisms;Bacteria;Pseudomonadota;Gammaproteobacteria;Enterobacterales;Enterobacteriaceae;Escherichia;Escherichia coli\t900\t400\n",
                encoding="utf-8",
            )

            # Real nf-core/taxprofiler Bracken output folder (coexisting .bracken.tsv + .kraken2.report_bracken.txt)
            header = "name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads\n"
            (br_dir / "S1_gut8_br.bracken.tsv").write_text(
                header
                + "Escherichia coli\t562\tS\t800\t100\t900\t0.64\n"
                + "Bacteroides fragilis\t817\tS\t450\t50\t500\t0.36\n",
                encoding="utf-8",
            )
            (br_dir / "S2_gut8_br.bracken.tsv").write_text(
                header
                + "Escherichia coli\t562\tS\t350\t50\t400\t0.50\n"
                + "Bacteroides fragilis\t817\tS\t350\t50\t400\t0.50\n",
                encoding="utf-8",
            )
            (br_dir / "S1_gut8_br.bracken.kraken2.report_bracken.txt").write_text(
                " 64.29\t900\t0\tG\t561\tEscherichia\n"
                " 64.29\t900\t900\tS\t562\t  Escherichia coli\n"
                " 35.71\t500\t0\tG\t816\tBacteroides\n"
                " 35.71\t500\t500\tS\t817\t  Bacteroides fragilis\n",
                encoding="utf-8",
            )
            (br_dir / "S2_gut8_br.bracken.kraken2.report_bracken.txt").write_text(
                " 50.00\t400\t0\tG\t561\tEscherichia\n"
                " 50.00\t400\t400\tS\t562\t  Escherichia coli\n"
                " 50.00\t400\t0\tG\t816\tBacteroides\n"
                " 50.00\t400\t400\tS\t817\t  Bacteroides fragilis\n",
                encoding="utf-8",
            )

            # RT-5: mg_inspect.R detects TaxPasta both from parent results/ AND directly inside results/taxpasta
            for scan_dir, exp_kr in ((root, 4), (tp_dir, 0)):
                insp = subprocess.run(
                    [rscript, str(inspect_r), "--input_dir", str(scan_dir), "--max_depth", "4"],
                    capture_output=True,
                    text=True,
                    check=False,
                )
                self.assertEqual(insp.returncode, 0, insp.stderr)
                insp_json = json.loads(insp.stdout)
                self.assertEqual(insp_json["detected_counts"]["taxpasta"], 2)
                self.assertEqual(insp_json["detected_counts"]["kraken_bracken"], exp_kr)

            # RT-6 & RT-8: mg_merge.R on results/taxpasta at Rank S picks bracken_gut8_br.tsv & strips _gut8_br.bracken -> S1, S2
            out_tp_s = Path(tmp) / "merged_tp_S"
            m_tp_s = subprocess.run(
                [rscript, str(merge_r), "--input_dir", str(tp_dir), "--rank", "S", "--output_dir", str(out_tp_s)],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(m_tp_s.returncode, 0, m_tp_s.stderr)
            m_tp_s_json = json.loads(m_tp_s.stdout)
            self.assertEqual(m_tp_s_json["source_table"], "bracken_gut8_br.tsv")
            with (out_tp_s / "merged_taxpasta_S.tsv").open("r", encoding="utf-8") as fh:
                rows_s = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(
                rows_s,
                [
                    {"taxon": "Bacteroides fragilis", "S1": "110", "S2": "230"},
                    {"taxon": "Bacteroides thetaiotaomicron", "S1": "390", "S2": "170"},
                    {"taxon": "Escherichia coli", "S1": "900", "S2": "400"},
                ],
            )

            # RT-7 & RT-8: mg_merge.R on results/taxpasta at Rank P auto-switches to kraken2_gut8_k2.tsv and rolls up species -> phylum!
            out_tp_p = Path(tmp) / "merged_tp_P"
            m_tp_p = subprocess.run(
                [rscript, str(merge_r), "--input_dir", str(tp_dir), "--rank", "P", "--output_dir", str(out_tp_p)],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(m_tp_p.returncode, 0, m_tp_p.stderr)
            m_tp_p_json = json.loads(m_tp_p.stdout)
            self.assertEqual(m_tp_p_json["source_table"], "kraken2_gut8_k2.tsv")
            with (out_tp_p / "merged_taxpasta_P.tsv").open("r", encoding="utf-8") as fh:
                rows_p = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(
                rows_p,
                [
                    {"taxon": "Bacteroidota", "S1": "500", "S2": "400"},
                    {"taxon": "Pseudomonadota", "S1": "900", "S2": "400"},
                ],
            )

            # RT-6: Direct read_abundance_matrix() on bracken_gut8_br.tsv & kraken2_gut8_k2.tsv strips _<db> and drops taxid 0
            r_check = subprocess.run(
                [
                    rscript,
                    "-e",
                    f"source({str(common_r)!r}); "
                    f"m1 <- read_abundance_matrix({str(tp_dir / 'bracken_gut8_br.tsv')!r}); "
                    "stopifnot(identical(colnames(m1), c('S1', 'S2'))); "
                    "stopifnot(nrow(m1) == 3L); "
                    f"m2 <- read_abundance_matrix({str(tp_dir / 'kraken2_gut8_k2.tsv')!r}); "
                    "stopifnot(identical(colnames(m2), c('S1', 'S2'))); "
                    "stopifnot(!('0' %in% rownames(m2)))",
                ],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(r_check.returncode, 0, r_check.stderr)

            # RT-8: mg_merge.R on results/bracken/gut8_br handles coexisting .bracken.tsv (Rank S) and .report_bracken.txt (Rank G)
            out_br_s = Path(tmp) / "merged_br_S"
            m_br_s = subprocess.run(
                [rscript, str(merge_r), "--input_dir", str(br_dir), "--rank", "S", "--output_dir", str(out_br_s)],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(m_br_s.returncode, 0, m_br_s.stderr)
            m_br_s_json = json.loads(m_br_s.stdout)
            self.assertEqual(m_br_s_json["format"], "bracken")
            self.assertEqual(m_br_s_json["n_samples"], 2)
            with (out_br_s / "merged_bracken_S.tsv").open("r", encoding="utf-8") as fh:
                br_rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertIn("S1", br_rows[0])
            self.assertIn("S2", br_rows[0])

            out_br_g = Path(tmp) / "merged_br_G"
            m_br_g = subprocess.run(
                [rscript, str(merge_r), "--input_dir", str(br_dir), "--rank", "G", "--output_dir", str(out_br_g)],
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertEqual(m_br_g.returncode, 0, m_br_g.stderr)
            m_br_g_json = json.loads(m_br_g.stdout)
            self.assertEqual(m_br_g_json["format"], "kraken2")
            self.assertEqual(m_br_g_json["n_samples"], 2)


if __name__ == "__main__":
    unittest.main()
