#!/usr/bin/env python3
"""Repo-level structural and end-to-end R tests for the metabolomics plugin (v1.0.0).

Run:  python3 -m unittest tests/test_metabolomics_plugin.py -v
"""
from __future__ import annotations

import json
import math
import re
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

try:
    import yaml
except ImportError:  # pragma: no cover
    yaml = None

ROOT = Path(__file__).resolve().parents[1]
PLUGIN = ROOT / "resources/plugins/metabolomics"
RSCRIPT = shutil.which("Rscript")

EXPECTED_SKILLS = [
    "metabolomics-workflow",
    "metabolomics-preprocess",
    "metabolomics-stats",
    "metabolomics-annotation-pathway",
]

STAGE_SKILLS = [
    "metabolomics-preprocess",
    "metabolomics-stats",
    "metabolomics-annotation-pathway",
]


def frontmatter(path: Path):
    text = path.read_text(encoding="utf-8")
    assert text.startswith("---\n"), f"{path} needs frontmatter"
    head, body = text.split("\n---\n", 1)
    return yaml.safe_load(head[4:]), body


def has_r_packages(pkgs: list[str]) -> bool:
    if not RSCRIPT:
        return False
    expr = "cat(all(sapply(c(" + ",".join(f'"{p}"' for p in pkgs) + "), requireNamespace, quietly=TRUE)))"
    r = subprocess.run([RSCRIPT, "-e", expr], capture_output=True, text=True)
    return r.returncode == 0 and r.stdout.strip() == "TRUE"


HAS_CORE_R = has_r_packages(["jsonlite", "data.table", "ggplot2"])
HAS_ROPLS = has_r_packages(["ropls"])
HAS_LIMMA = has_r_packages(["limma"])
HAS_PHEATMAP = has_r_packages(["pheatmap"])


class MetabolomicsStructureTests(unittest.TestCase):
    @unittest.skipIf(yaml is None, "pyyaml not installed")
    def test_manifest_and_components(self):
        m = yaml.safe_load((PLUGIN / "phi-package.yaml").read_text(encoding="utf-8"))
        self.assertEqual(m["schemaVersion"], 1)
        self.assertEqual(m["id"], "metabolomics")
        self.assertEqual(m["type"], "plugin")
        self.assertEqual(m["toolPrefix"], "mb")
        self.assertTrue(1 <= len(m["summary"].strip()) <= 300)
        self.assertEqual(m["components"]["agents"], ["agents/Metabolomics.md"])
        self.assertEqual(m["components"]["skills"], [f"skills/{s}" for s in EXPECTED_SKILLS])

        env = m["environments"]["metabolomics"]
        self.assertEqual(env["spec"], "environments/environment.yml")
        self.assertEqual(env["r"], "environments/r.yaml")
        self.assertTrue((PLUGIN / env["spec"]).exists())
        self.assertTrue((PLUGIN / env["r"]).exists())
        self.assertTrue((PLUGIN / "lib/_common.R").exists())
        self.assertFalse((PLUGIN / "environments/pyproject.toml").exists())

    @unittest.skipIf(yaml is None, "pyyaml not installed")
    def test_agent_and_skills_alignment(self):
        agent_fm, _ = frontmatter(PLUGIN / "agents/Metabolomics.md")
        self.assertEqual(agent_fm["name"], "Metabolomics")
        self.assertEqual(agent_fm["environment"], "plugin:metabolomics")
        self.assertEqual(agent_fm["skills"], EXPECTED_SKILLS)

        wf_fm, _ = frontmatter(PLUGIN / "skills/metabolomics-workflow/SKILL.md")
        self.assertEqual(wf_fm["name"], "metabolomics-workflow")
        self.assertNotIn("environment", wf_fm.get("phi", {}))
        self.assertFalse((PLUGIN / "skills/metabolomics-workflow/tools.yaml").exists())

        for sk in STAGE_SKILLS:
            sk_dir = PLUGIN / "skills" / sk
            fm, body = frontmatter(sk_dir / "SKILL.md")
            self.assertEqual(fm["name"], sk)
            self.assertEqual(fm["phi"]["environment"], "plugin:metabolomics")
            self.assertEqual(fm["phi"]["tools"], "./tools.yaml")
            self.assertIn("Workspace rule", body)

            tools_cfg = yaml.safe_load((sk_dir / "tools.yaml").read_text(encoding="utf-8"))
            self.assertEqual(tools_cfg["skill"], sk)
            self.assertEqual(tools_cfg["environment"], "plugin:metabolomics")
            for t in tools_cfg["tools"]:
                script_path = sk_dir / t["script"]
                self.assertTrue(script_path.exists(), f"Missing script {script_path}")
                self.assertEqual(t["run"][0], "Rscript")
                script_src = script_path.read_text(encoding="utf-8")
                # Every param declared in tools.yaml must appear as --<param> in the R script
                for pname in t.get("params", {}):
                    self.assertIn(f'"--{pname}"', script_src, f"{script_path.name} missing flag --{pname}")

    @unittest.skipUnless(RSCRIPT, "Rscript not installed")
    def test_all_r_scripts_parse(self):
        for r_file in sorted(PLUGIN.rglob("*.R")):
            r = subprocess.run([RSCRIPT, "-e", f'parse(file="{r_file.as_posix()}")'], capture_output=True, text=True)
            self.assertEqual(r.returncode, 0, f"Syntax error in {r_file}: {r.stderr}")


@unittest.skipUnless(HAS_CORE_R, "Local R lacks jsonlite/data.table/ggplot2")
class MetabolomicsEndToEndTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.work = Path(self.tmp.name)
        self._build_synthetic_fixtures()

    def tearDown(self):
        self.tmp.cleanup()

    def _run_tool(self, skill: str, script: str, args: list[str], expect_fail: bool = False):
        cmd = [RSCRIPT, str(PLUGIN / "skills" / skill / "scripts" / script)] + args
        r = subprocess.run(cmd, capture_output=True, text=True)
        if expect_fail:
            self.assertNotEqual(r.returncode, 0, f"{script} expected failure, got 0: {r.stdout[:200]}")
            return r
        self.assertEqual(r.returncode, 0, f"{script} failed:\nSTDOUT:\n{r.stdout}\nSTDERR:\n{r.stderr}")
        lines = [ln.strip() for ln in r.stdout.splitlines() if ln.strip()]
        return json.loads(lines[-1])

    def _build_synthetic_fixtures(self):
        # 18 samples: 6 Control, 6 Case, 4 pooled QC, 2 Blank with injection-order drift
        samples = [
            ("Blank_1", "Blank", 1, ""),
            ("QC_1", "QC", 2, ""),
            ("Ctrl_1", "Control", 3, "P1"),
            ("Case_1", "Case", 4, "P1"),
            ("Ctrl_2", "Control", 5, "P2"),
            ("Case_2", "Case", 6, "P2"),
            ("QC_2", "QC", 7, ""),
            ("Ctrl_3", "Control", 8, "P3"),
            ("Case_3", "Case", 9, "P3"),
            ("Ctrl_4", "Control", 10, "P4"),
            ("Case_4", "Case", 11, "P4"),
            ("QC_3", "QC", 12, ""),
            ("Ctrl_5", "Control", 13, "P5"),
            ("Case_5", "Case", 14, "P5"),
            ("Ctrl_6", "Control", 15, "P6"),
            ("Case_6", "Case", 16, "P6"),
            ("QC_4", "QC", 17, ""),
            ("Blank_2", "Blank", 18, ""),
        ]
        self.meta_path = self.work / "metadata.tsv"
        with self.meta_path.open("w", encoding="utf-8") as f:
            f.write("sample_id\tgroup\tinjection_order\tsubject\tbatch\n")
            for sid, grp, order, subj in samples:
                batch = "B1" if order <= 9 else "B2"
                f.write(f"{sid}\t{grp}\t{order}\t{subj}\t{batch}\n")

        # 40 features including:
        # - F01..F10: strong Case > Control biomarkers (with drift across injection order)
        # - F11..F12: 13C isotope pair & [M+H]+/[M+Na]+ adduct pair co-eluting at RT=120s
        # - F13..F35: stable background features + lipid names for lipid_class test
        # - F36..F38: noisy high-RSD features (>50% QC RSD, should be filtered by mb_qc)
        # - F39..F40: blank contaminant features (high in Blank, should be filtered by mb_qc)
        self.ft_path = self.work / "feature_table.tsv"
        lipid_names = [
            "PC(34:1)", "PC(36:2)", "PC(38:4)", "PC(34:2)", "PC(32:0)",
            "PE(36:2)", "PE(38:4)", "PE(34:1)", "TG(52:2)", "TG(54:3)",
            "TG(50:1)", "TG(52:3)", "SM(d18:1/16:0)", "SM(d18:1/18:0)", "Cer(d18:1/16:0)",
            "Cer(d18:1/24:1)", "LPC(16:0)", "LPC(18:0)", "LPC(18:1)", "LPC(18:2)",
        ]
        header = ["feature_id", "mz", "rt", "name"] + [s[0] for s in samples]
        rows = []
        for i in range(1, 41):
            fid = f"FT{i:04d}"
            mz = 180.0 + i * 10.0
            rt = 60.0 + i * 5.0
            if i == 11:
                mz, rt = 181.07066, 120.0  # [M+H]+ of M=180.063388 (glucose)
            elif i == 12:
                mz, rt = 182.07401, 120.5  # 13C [M+1] of F11
            elif i == 13:
                mz, rt = 203.05261, 120.8  # [M+Na]+ of M=180.063388
            lname = lipid_names[i - 1] if i <= len(lipid_names) else f"Metab_{i}"

            vals = []
            for idx, (sid, grp, order, _) in enumerate(samples):
                drift = 1.0 + 0.03 * (order - 9.0)  # linear drift
                noise = 1.0 + 0.03 * math.sin(i * 3.1 + idx * 1.7)
                if i <= 10:
                    base = 40000.0 if grp == "Case" else (10000.0 if grp == "Control" else (22000.0 if grp == "QC" else 100.0))
                    v = base * drift * noise
                elif i in (36, 37, 38):
                    # Wild QC noise -> RSD >> 30%
                    base = 10000.0 * (4.0 if order in (2, 12) else 0.2) if grp == "QC" else (100.0 if grp == "Blank" else 10000.0)
                    v = base
                elif i in (39, 40):
                    # Blank contaminant
                    v = 50000.0 if grp == "Blank" else 20000.0
                else:
                    base = 15000.0 if grp != "Blank" else 100.0
                    if i == 12:
                        base = 1500.0 if grp != "Blank" else 10.0  # M+1 smaller than M
                    v = base * drift * noise
                if i == 5 and sid == "Ctrl_3":
                    vals.append("NA")  # test imputation
                else:
                    vals.append(f"{v:.2f}")
            rows.append([fid, f"{mz:.5f}", f"{rt:.2f}", lname] + vals)

        with self.ft_path.open("w", encoding="utf-8") as f:
            f.write("\t".join(header) + "\n")
            for row in rows:
                f.write("\t".join(row) + "\n")

        # Compound DB & pathway mapping for annotation / pathway tests
        self.cdb_path = self.work / "compound_db.tsv"
        self.cdb_path.write_text(
            "compound_id\tname\texact_mass\n"
            "CHEBI:17234\tD-Glucose\t180.063388\n"
            "CHEBI:15377\tWater\t18.010565\n"
            "CHEBI:16977\tL-Alanine\t89.047678\n"
            "CHEBI:18050\tL-Glutamine\t146.069142\n",
            encoding="utf-8",
        )
        self.map_path = self.work / "pathway_map.tsv"
        self.map_path.write_text(
            "metabolite_id\tpathway_name\n"
            "FT0001\tGlycolysis\nFT0002\tGlycolysis\nFT0003\tGlycolysis\nFT0004\tGlycolysis\n"
            "FT0005\tTCA_Cycle\nFT0006\tTCA_Cycle\nFT0007\tTCA_Cycle\n"
            "FT0015\tGlycolysis\nFT0016\tTCA_Cycle\nFT0017\tOther\nFT0018\tOther\nFT0019\tOther\n",
            encoding="utf-8",
        )

        # Query MGF and Library MSP for MS2 matching
        self.query_mgf = self.work / "query.mgf"
        self.query_mgf.write_text(
            "BEGIN IONS\nTITLE=FT0011\nFEATURE_ID=FT0011\nPEPMASS=181.0707\n"
            "85.0284 400\n127.0390 1000\n145.0495 800\n163.0601 600\nEND IONS\n",
            encoding="utf-8",
        )
        self.lib_msp = self.work / "library.msp"
        self.lib_msp.write_text(
            "Name: D-Glucose\nPrecursorMZ: 181.07066\nPrecursor_type: [M+H]+\n"
            "InChIKey: WQZGKKKJIJFFOK-GASJEMHNSA-N\nNum Peaks: 4\n"
            "85.0284 420\n127.0391 980\n145.0496 790\n163.0600 610\n\n",
            encoding="utf-8",
        )

    def test_full_end_to_end_pipeline(self):
        # 1. mb_inspect
        ins = self._run_tool("metabolomics-preprocess", "mb_inspect.R", [
            "--feature_table", str(self.ft_path),
            "--metadata", str(self.meta_path),
            "--group_col", "group",
            "--ms2_lib", str(self.lib_msp),
        ])
        self.assertEqual(ins["feature_table"]["n_features"], 40)
        self.assertEqual(ins["feature_table"]["n_qc_samples"], 4)
        self.assertEqual(ins["feature_table"]["n_blank_samples"], 2)
        self.assertEqual(ins["feature_table"]["rt_unit"], "seconds")
        self.assertFalse(ins["feature_table"]["likely_logged"])
        self.assertEqual(ins["ms2_lib"]["n_spectra"], 1)

        # 2. mb_drift_correct
        drift_dir = self.work / "drift"
        dr = self._run_tool("metabolomics-preprocess", "mb_drift_correct.R", [
            "--input", str(self.ft_path),
            "--metadata", str(self.meta_path),
            "--group_col", "group",
            "--order_col", "injection_order",
            "--output_dir", str(drift_dir),
        ])
        self.assertLess(dr["median_qc_rsd_after"], dr["median_qc_rsd_before"])
        self.assertTrue((drift_dir / "drift_corrected_matrix.tsv").exists())

        # 3. mb_qc
        qc_dir = self.work / "qc"
        qc = self._run_tool("metabolomics-preprocess", "mb_qc.R", [
            "--input", str(drift_dir / "drift_corrected_matrix.tsv"),
            "--metadata", str(self.meta_path),
            "--group_col", "group",
            "--max_qc_rsd", "0.30",
            "--min_detection", "0.80",
            "--blank_fold", "3.0",
            "--output_dir", str(qc_dir),
        ])
        self.assertEqual(qc["n_removed_qc_rsd"], 3)
        self.assertEqual(qc["n_removed_blank"], 2)
        self.assertEqual(qc["n_features_retained"], 35)

        # 4. mb_preprocess
        prep_dir = self.work / "prep"
        pr = self._run_tool("metabolomics-preprocess", "mb_preprocess.R", [
            "--input", str(qc_dir / "qc_filtered_matrix.tsv"),
            "--metadata", str(self.meta_path),
            "--impute", "half_min",
            "--normalize", "pqn",
            "--transform", "log2",
            "--output_dir", str(prep_dir),
        ])
        self.assertTrue(pr["is_logged"])
        self.assertEqual(pr["value_semantics"], "log_transformed")
        self.assertGreaterEqual(pr["n_imputed"], 1)

        # 5. mb_multivariate (PCA + ropls PLS-DA + binary OPLS-DA + S-plot)
        mv_dir = self.work / "multivariate"
        mv_method = "both" if HAS_ROPLS else "pca"
        mv = self._run_tool("metabolomics-stats", "mb_multivariate.R", [
            "--input", str(prep_dir / "preprocessed_matrix.tsv"),
            "--metadata", str(self.meta_path),
            "--group_col", "group",
            "--method", mv_method,
            "--scale", "pareto",
            "--n_perm", "20",
            "--output_dir", str(mv_dir),
        ])
        self.assertIn("pca", mv)
        if HAS_ROPLS:
            self.assertIn("plsda", mv)
            self.assertIn("oplsda", mv)
            self.assertGreater(mv["plsda"]["q2_cum"], 0.5)
            self.assertTrue((mv_dir / "oplsda_splot.tsv").exists())

        # 6. mb_univariate (Welch + paired + limma covariate-adjusted)
        uni_dir = self.work / "univariate"
        uni = self._run_tool("metabolomics-stats", "mb_univariate.R", [
            "--input", str(prep_dir / "preprocessed_matrix.tsv"),
            "--metadata", str(self.meta_path),
            "--group_col", "group",
            "--case", "Case",
            "--control", "Control",
            "--test", "limma" if HAS_LIMMA else "welch",
            "--pair_col", "subject",
            "--logged", "true",
            "--fdr", "0.05",
            "--output_dir", str(uni_dir),
        ])
        self.assertGreaterEqual(uni["n_up"], 8)
        self.assertTrue((uni_dir / "volcano_plot.png").exists())

        # 7. mb_plot (clustered heatmap)
        if HAS_PHEATMAP:
            plot_dir = self.work / "plot"
            pl = self._run_tool("metabolomics-stats", "mb_plot.R", [
                "--input", str(prep_dir / "preprocessed_matrix.tsv"),
                "--metadata", str(self.meta_path),
                "--group_col", "group",
                "--univariate_table", str(uni_dir / "univariate_results.tsv"),
                "--top_n", "20",
                "--output_dir", str(plot_dir),
            ])
            self.assertEqual(pl["rank_by"], "univariate_padj")
            self.assertTrue((plot_dir / "feature_heatmap.png").exists())

        # 8. mb_annotate (13C isotope + [M+H]+/[M+Na]+ adduct + exact-mass DB match)
        ann_dir = self.work / "annotate"
        an = self._run_tool("metabolomics-annotation-pathway", "mb_annotate.R", [
            "--input", str(self.ft_path),
            "--polarity", "pos",
            "--ppm", "10",
            "--rt_tol", "5",
            "--compound_db", str(self.cdb_path),
            "--output_dir", str(ann_dir),
        ])
        self.assertGreaterEqual(an["n_isotope_pairs"], 1)
        self.assertGreaterEqual(an["n_adduct_pairs"], 1)
        self.assertGreaterEqual(an["n_db_matches"], 2)

        # 9. mb_ms2_match (MSI Level 2)
        ms2_dir = self.work / "ms2"
        ms2 = self._run_tool("metabolomics-annotation-pathway", "mb_ms2_match.R", [
            "--query", str(self.query_mgf),
            "--library", str(self.lib_msp),
            "--precursor_ppm", "10",
            "--frag_ppm", "20",
            "--min_score", "0.70",
            "--output_dir", str(ms2_dir),
        ])
        self.assertEqual(ms2["n_queries_matched"], 1)
        self.assertGreater(ms2["top_cosine_score"], 0.95)
        self.assertTrue((ms2_dir / "ms2_top_mirror.png").exists())

        # 10. mb_pathway (ids + lipid_class)
        pw_ids_dir = self.work / "pw_ids"
        pw_ids = self._run_tool("metabolomics-annotation-pathway", "mb_pathway.R", [
            "--input", str(uni_dir / "univariate_results.tsv"),
            "--mode", "ids",
            "--mapping", str(self.map_path),
            "--id_col", "feature_id",
            "--p_cutoff", "0.05",
            "--output_dir", str(pw_ids_dir),
        ])
        self.assertGreaterEqual(pw_ids["n_tested"], 1)

        pw_lip_dir = self.work / "pw_lipid"
        pw_lip = self._run_tool("metabolomics-annotation-pathway", "mb_pathway.R", [
            "--input", str(uni_dir / "univariate_results.tsv"),
            "--mode", "lipid_class",
            "--id_col", "name",
            "--p_cutoff", "0.05",
            "--output_dir", str(pw_lip_dir),
        ])
        self.assertGreaterEqual(pw_lip["n_tested"], 1)

        # 11. Adversarial regression checks:
        # 11a. mb_annotate on univariate_results.tsv (statistical columns must NOT be treated as sample intensities)
        ann_uni_dir = self.work / "annotate_uni"
        an_u = self._run_tool("metabolomics-annotation-pathway", "mb_annotate.R", [
            "--input", str(uni_dir / "univariate_results.tsv"),
            "--polarity", "pos",
            "--ppm", "10",
            "--rt_tol", "5",
            "--compound_db", str(self.cdb_path),
            "--output_dir", str(ann_uni_dir),
        ])
        self.assertGreaterEqual(an_u["n_db_matches"], 2)

        # 11b. Headerless 1-column ID list in mb_pathway --mode ids
        id_list = self.work / "sig_ids.txt"
        id_list.write_text("FT0001\nFT0002\nFT0003\nFT0004\n", encoding="utf-8")
        pw_hdrless = self._run_tool("metabolomics-annotation-pathway", "mb_pathway.R", [
            "--input", str(id_list),
            "--mode", "ids",
            "--mapping", str(self.map_path),
            "--min_set_size", "3",
            "--output_dir", str(self.work / "pw_hdrless"),
        ])
        self.assertGreaterEqual(pw_hdrless["n_tested"], 1)

        # 11c. mb_preprocess must refuse log2 when un-imputed NA remains
        self._run_tool("metabolomics-preprocess", "mb_preprocess.R", [
            "--input", str(self.ft_path),
            "--impute", "none",
            "--normalize", "none",
            "--transform", "log2",
            "--output_dir", str(self.work / "prep_fail"),
        ], expect_fail=True)


if __name__ == "__main__":
    unittest.main()
