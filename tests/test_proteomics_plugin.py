#!/usr/bin/env python3
"""End-to-end runtime tests for the proteomics plugin (0.1.0):
- prot_inspect (MaxQuant-style LFQ table, contaminants/reverse, raw scale, design & batch collinearity)
- prot_qc_impute (contaminant removal, log2, median norm, MinProb & kNN imputation, PCA/QC plots)
- prot_de (empirical-Bayes moderated t-test + volcano/MA)
- prot_ptm (total-protein abundance normalization + KSEA kinase activity)
- prot_enrichment (detected-proteome ORA + deterministic pre-ranked GSEA)
- prot_network (Spearman co-abundance network, modules, hubs, heatmap)
"""

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PLUGIN_DIR = os.path.join(REPO_ROOT, "resources", "plugins", "proteomics")
SKILLS_DIR = os.path.join(PLUGIN_DIR, "skills")

SCRIPT_SKILLS = {
    "prot_inspect.py": "proteomics-preprocess",
    "prot_rollup.py": "proteomics-preprocess",
    "prot_qc_impute.py": "proteomics-preprocess",
    "prot_de.py": "proteomics-de-ptm",
    "prot_ptm.py": "proteomics-de-ptm",
    "prot_fetch_db.py": "proteomics-enrichment-network",
    "prot_enrichment.py": "proteomics-enrichment-network",
    "prot_network.py": "proteomics-enrichment-network",
}


def run_tool(script_name, args):
    skill_name = SCRIPT_SKILLS[script_name]
    script_path = os.path.join(SKILLS_DIR, skill_name, "scripts", script_name)
    cmd = [sys.executable, script_path] + args
    env = {**os.environ, "MPLBACKEND": "Agg"}
    proc = subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=180)
    if proc.returncode != 0:
        raise AssertionError(
            f"{script_name} failed (rc={proc.returncode})\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )
    return json.loads(proc.stdout)


class TestProteomicsPlugin(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmpdir = tempfile.TemporaryDirectory()
        cls.work = cls.tmpdir.name
        rng = np.random.default_rng(123)

        # 8 samples: 4 control, 4 treated across 2 balanced batches
        samples = [f"CTRL_{i}" for i in range(1, 5)] + [f"TRT_{i}" for i in range(1, 5)]
        cls.meta_path = os.path.join(cls.work, "metadata.tsv")
        meta = pd.DataFrame(
            {
                "sample": samples,
                "condition": ["control"] * 4 + ["treated"] * 4,
                "batch": ["B1", "B1", "B2", "B2", "B1", "B1", "B2", "B2"],
            }
        )
        meta.to_csv(cls.meta_path, sep="\t", index=False)

        # Synthetic MaxQuant-style raw LFQ intensity table (80 real proteins + 3 contaminants/decoys)
        n_real = 80
        genes = [f"PROT{i:03d}" for i in range(n_real)]
        # Realistic proteomics: wide dynamic range across proteins, tight replicate SD (~0.25)
        log2_mat = rng.normal(loc=24.0, scale=2.0, size=(n_real, 1)) + rng.normal(
            loc=0.0, scale=0.25, size=(n_real, 8)
        )
        # Strong upregulated module (PROT000..PROT011) and downregulated module (PROT012..PROT023)
        log2_mat[:12, 4:] += 2.6 + rng.normal(0, 0.15, size=(12, 4))
        log2_mat[12:24, 4:] -= 2.4 + rng.normal(0, 0.15, size=(12, 4))
        # Inject realistic MNAR missingness (zeros in raw LFQ)
        raw_lfq = np.power(2.0, log2_mat)
        raw_lfq[0, 0] = 0.0
        raw_lfq[1, 1] = 0.0
        raw_lfq[25, 0] = 0.0
        raw_lfq[25, 5] = 0.0

        rows = []
        for idx, g in enumerate(genes):
            row = {
                "Majority protein IDs": g,
                "Genes": g,
                "Potential contaminant": "",
                "Reverse": "",
                "Only identified by site": "",
            }
            for s_idx, s in enumerate(samples):
                row[f"LFQ intensity {s}"] = round(float(raw_lfq[idx, s_idx]), 2)
            rows.append(row)
        # Add 3 contaminant / decoy rows
        for cid, pc, rev in [("CON__KRT1", "+", ""), ("REV__P0001", "", "+"), ("SITE_ONLY", "", "")]:
            row = {
                "Majority protein IDs": cid,
                "Genes": cid,
                "Potential contaminant": pc,
                "Reverse": rev,
                "Only identified by site": "+" if cid == "SITE_ONLY" else "",
            }
            for s in samples:
                row[f"LFQ intensity {s}"] = 1e7
            rows.append(row)

        cls.mq_path = os.path.join(cls.work, "proteinGroups.txt")
        pd.DataFrame(rows).to_csv(cls.mq_path, sep="\t", index=False)

        # GMT gene-set file
        cls.gmt_path = os.path.join(cls.work, "pathways.gmt")
        with open(cls.gmt_path, "w", encoding="utf-8") as handle:
            handle.write("UP_SIGNALING\tNA\t" + "\t".join(genes[:12]) + "\n")
            handle.write("DOWN_METABOLISM\tNA\t" + "\t".join(genes[12:24]) + "\n")
            handle.write("BACKGROUND_COMPLEX\tNA\t" + "\t".join(genes[30:45]) + "\n")

        # Synthetic PTM/phosphosite matrix (log2) + kinase-substrate table
        ptm_rows = []
        kinase_rows = []
        for i in range(40):
            parent = genes[i]
            site = f"{parent}_S{100 + i}"
            base = log2_mat[i].copy()
            # Sites 0..7 have genuine stoichiometry increase beyond protein abundance
            if i < 8:
                base[4:] += 2.2
                kinase_rows.append({"kinase": "MAPK1", "site_id": site})
            elif i < 16:
                base[4:] -= 2.0
                kinase_rows.append({"kinase": "CDK2", "site_id": site})
            elif i < 24:
                kinase_rows.append({"kinase": "AKT1", "site_id": site})
            entry = {"site_id": site, "protein_id": parent}
            for s_idx, s in enumerate(samples):
                entry[s] = round(float(base[s_idx] + rng.normal(0, 0.15)), 4)
            ptm_rows.append(entry)

        cls.ptm_path = os.path.join(cls.work, "phospho_sites.tsv")
        pd.DataFrame(ptm_rows).to_csv(cls.ptm_path, sep="\t", index=False)
        cls.kinase_path = os.path.join(cls.work, "kinase_substrates.tsv")
        pd.DataFrame(kinase_rows).to_csv(cls.kinase_path, sep="\t", index=False)

    @classmethod
    def tearDownClass(cls):
        cls.tmpdir.cleanup()

    def test_00_four_skill_structure_and_tools_yaml(self):
        self.assertTrue(os.path.isfile(os.path.join(PLUGIN_DIR, "lib", "_common.py")))

        wf_dir = os.path.join(SKILLS_DIR, "proteomics-workflow")
        self.assertTrue(os.path.isfile(os.path.join(wf_dir, "SKILL.md")))
        self.assertFalse(os.path.exists(os.path.join(wf_dir, "scripts")))
        self.assertFalse(os.path.exists(os.path.join(wf_dir, "tools.yaml")))
        wf_text = Path(wf_dir, "SKILL.md").read_text(encoding="utf-8")
        self.assertNotIn("environment:", wf_text.split("---\n", 2)[1])

        expected_exec = {
            "proteomics-preprocess": (
                ["prot_inspect.py", "prot_rollup.py", "prot_qc_impute.py"],
                ["inspect-result.json", "rollup-result.json", "qc-impute-result.json"],
            ),
            "proteomics-de-ptm": (
                ["prot_de.py", "prot_ptm.py"],
                ["de-result.json", "ptm-result.json"],
            ),
            "proteomics-enrichment-network": (
                ["prot_fetch_db.py", "prot_enrichment.py", "prot_network.py"],
                ["fetch-db-result.json", "enrichment-result.json", "network-result.json"],
            ),
        }
        for skill_name, (scripts, schemas) in expected_exec.items():
            sdir = os.path.join(SKILLS_DIR, skill_name)
            skill_md = Path(sdir, "SKILL.md").read_text(encoding="utf-8")
            self.assertIn("environment: phi:base@1", skill_md)
            self.assertIn("tools: ./tools.yaml", skill_md)
            tools_yaml = Path(sdir, "tools.yaml").read_text(encoding="utf-8")
            self.assertIn(f"skill: {skill_name}", tools_yaml)
            for script in scripts:
                self.assertTrue(os.path.isfile(os.path.join(sdir, "scripts", script)))
                self.assertIn(f"./scripts/{script}", tools_yaml)
            for schema in schemas:
                schema_path = os.path.join(sdir, "schemas", schema)
                self.assertTrue(os.path.isfile(schema_path))
                json.loads(Path(schema_path).read_text(encoding="utf-8"))
                self.assertIn(f"./schemas/{schema}", tools_yaml)

    def test_01_inspect_qc_de_enrichment_network_and_ptm(self):
        # 1. prot_inspect
        insp = run_tool(
            "prot_inspect.py",
            [
                "--input", self.mq_path,
                "--metadata", self.meta_path,
                "--group_col", "condition",
                "--batch_col", "batch",
            ],
        )
        self.assertEqual(insp["detected_format"], "maxquant")
        self.assertEqual(insp["contaminant_or_decoy_rows"], 3)
        self.assertEqual(insp["scale"]["scale"], "raw_intensity")
        self.assertEqual(insp["design"]["matched_samples"], 8)
        self.assertFalse(insp["design"]["batch_collinearity"]["confounded"])

        # 2. prot_qc_impute (minprob)
        qc_dir = os.path.join(self.work, "qc")
        qc = run_tool(
            "prot_qc_impute.py",
            [
                "--input", self.mq_path,
                "--metadata", self.meta_path,
                "--normalization", "median",
                "--imputation", "minprob",
                "--output_dir", qc_dir,
            ],
        )
        self.assertEqual(qc["n_contaminants_removed"], 3)
        self.assertEqual(qc["n_features_kept"], 80)
        self.assertTrue(qc["log2_transformed"])
        self.assertEqual(len(qc["figures"]), 3)
        self.assertEqual(len(qc["artifacts"]), 5)
        for art in qc["artifacts"]:
            self.assertTrue(os.path.exists(art + ".phi-artifact.json"))
        proc_mat = qc["processed_matrix"]
        self.assertEqual(qc["scientificContext"][proc_mat]["valueSemantics"], "log_transformed")
        self.assertTrue(os.path.exists(proc_mat))

        # 3. prot_de (empirical-Bayes moderated t-test)
        de_dir = os.path.join(self.work, "de")
        de = run_tool(
            "prot_de.py",
            [
                "--input", proc_mat,
                "--metadata", self.meta_path,
                "--case", "treated",
                "--control", "control",
                "--method", "moderated_t",
                "--output_dir", de_dir,
            ],
        )
        self.assertGreaterEqual(de["n_up"], 10)
        self.assertGreaterEqual(de["n_down"], 10)
        self.assertTrue(de["empirical_bayes"]["shrunk"])
        self.assertEqual(len(de["figures"]), 2)
        self.assertEqual(len(de["artifacts"]), 3)
        de_table = de["de_table"]
        self.assertEqual(de["scientificContext"][de_table]["valueSemantics"], "de_stats")

        # 4. prot_ptm (with total-protein normalization + KSEA)
        ptm_dir = os.path.join(self.work, "ptm")
        ptm = run_tool(
            "prot_ptm.py",
            [
                "--ptm_matrix", self.ptm_path,
                "--protein_matrix", proc_mat,
                "--metadata", self.meta_path,
                "--case", "treated",
                "--control", "control",
                "--kinase_table", self.kinase_path,
                "--min_substrates", "3",
                "--output_dir", ptm_dir,
            ],
        )
        self.assertTrue(ptm["protein_normalized"])
        self.assertEqual(ptm["n_sites_protein_normalized"], 40)
        self.assertGreaterEqual(ptm["n_up"], 6)
        self.assertEqual(ptm["ksea"]["n_kinases_tested"], 3)
        self.assertGreaterEqual(ptm["ksea"]["n_significant"], 1)

        # 5. prot_enrichment (ORA + GSEA)
        enr_dir = os.path.join(self.work, "enrichment")
        enr = run_tool(
            "prot_enrichment.py",
            [
                "--de_table", de_table,
                "--gmt", self.gmt_path,
                "--mode", "both",
                "--permutations", "200",
                "--output_dir", enr_dir,
            ],
        )
        self.assertEqual(enr["ora"]["universe_size"], 80)
        self.assertGreaterEqual(enr["ora"]["n_significant"], 1)
        self.assertGreaterEqual(enr["gsea"]["n_significant"], 1)
        self.assertEqual(len(enr["figures"]), 1)

        # 6. prot_network (co-abundance modules & hubs)
        net_dir = os.path.join(self.work, "network")
        net = run_tool(
            "prot_network.py",
            [
                "--input", proc_mat,
                "--de_table", de_table,
                "--top_n", "40",
                "--min_abs_corr", "0.75",
                "--output_dir", net_dir,
            ],
        )
        self.assertGreater(net["n_edges"], 10)
        self.assertGreaterEqual(net["n_modules_ge2"], 1)
        self.assertEqual(len(net["figures"]), 1)

    def test_02_peptide_rollup_and_chain_to_de(self):
        rng = np.random.default_rng(99)
        samples = [f"CTRL_{i}" for i in range(1, 5)] + [f"TRT_{i}" for i in range(1, 5)]
        pep_rows = []
        # 25 proteins, each with 4 unique peptides + ionization offsets; proteins 0..5 upregulated +2.5 log2FC
        for p_idx in range(25):
            prot = f"P{p_idx:03d}"
            base = rng.normal(22.0, 1.0)
            for k in range(4):
                ion_offset = rng.normal(0.0, 1.5)
                vals = base + ion_offset + rng.normal(0.0, 0.2, size=8)
                if p_idx < 6:
                    vals[4:] += 2.5
                lin = np.power(2.0, vals)
                if k == 3 and p_idx % 2 == 0:
                    lin[0] = 0.0  # missing in one sample
                row = {"Precursor.Id": f"{prot}_PEP{k}", "Protein.Group": prot}
                for s_idx, s in enumerate(samples):
                    row[s] = round(float(lin[s_idx]), 2)
                pep_rows.append(row)
        # Add 2 shared peptides and 1 contaminant peptide
        for idx, (pid, pg) in enumerate([("SHARED_1", "P000;P001"), ("SHARED_2", "P002;P003"), ("CONT_1", "CON__KRT2")]):
            row = {"Precursor.Id": pid, "Protein.Group": pg}
            for s in samples:
                row[s] = 1e6
            pep_rows.append(row)

        pep_path = os.path.join(self.work, "pr_matrix.tsv")
        pd.DataFrame(pep_rows).to_csv(pep_path, sep="\t", index=False)

        # Unique-only rrollup
        r_dir = os.path.join(self.work, "rollup_rrollup")
        res_r = run_tool(
            "prot_rollup.py",
            [
                "--input", pep_path,
                "--method", "rrollup",
                "--shared_peptides", "unique_only",
                "--min_peptides", "2",
                "--output_dir", r_dir,
            ],
        )
        self.assertEqual(res_r["n_contaminants_removed"], 1)
        self.assertEqual(res_r["n_shared_peptides_dropped"], 2)
        self.assertEqual(res_r["n_proteins_quantified"], 25)
        self.assertEqual(len(res_r["figures"]), 1)

        # Razor + top3 smoke check
        t_dir = os.path.join(self.work, "rollup_top3")
        res_t = run_tool(
            "prot_rollup.py",
            [
                "--input", pep_path,
                "--method", "top3",
                "--shared_peptides", "razor",
                "--min_peptides", "2",
                "--output_dir", t_dir,
            ],
        )
        self.assertEqual(res_t["n_shared_peptides_dropped"], 0)
        self.assertEqual(res_t["n_proteins_quantified"], 25)

        # Chain rolled-up protein matrix straight into prot_de
        de_dir = os.path.join(self.work, "rollup_de")
        de_res = run_tool(
            "prot_de.py",
            [
                "--input", res_r["protein_matrix"],
                "--metadata", self.meta_path,
                "--case", "treated",
                "--control", "control",
                "--method", "moderated_t",
                "--output_dir", de_dir,
            ],
        )
        self.assertGreaterEqual(de_res["n_up"], 5)

    def test_03_combat_batch_correction_and_paired_covariate_de(self):
        rng = np.random.default_rng(2026)
        # 10 paired samples (5 donors x 2 conditions) across 2 batches + age covariate
        donors = [f"D{i}" for i in range(1, 6)]
        samples = [f"{d}_PRE" for d in donors] + [f"{d}_POST" for d in donors]
        meta = pd.DataFrame(
            {
                "sample": samples,
                "condition": ["control"] * 5 + ["treated"] * 5,
                "donor": donors + donors,
                "batch": ["B1", "B1", "B2", "B2", "B1", "B2", "B2", "B1", "B1", "B2"],
                "age": [42, 55, 38, 61, 49, 42, 55, 38, 61, 49],
            }
        )
        meta_path = os.path.join(self.work, "paired_meta.tsv")
        meta.to_csv(meta_path, sep="\t", index=False)

        n_prot = 60
        donor_eff = rng.normal(0.0, 2.0, size=(n_prot, 5))
        mat = np.zeros((n_prot, 10))
        for j in range(5):
            mat[:, j] = 20.0 + donor_eff[:, j] + rng.normal(0, 0.15, size=n_prot)
            mat[:, j + 5] = 20.0 + donor_eff[:, j] + rng.normal(0, 0.15, size=n_prot)
        # True treatment signal in first 10 proteins
        mat[:10, 5:] += 2.2
        # Strong batch shift on B2 samples
        b2_idx = [i for i, b in enumerate(meta["batch"]) if b == "B2"]
        mat[:, b2_idx] += rng.normal(2.5, 0.6, size=(n_prot, 1))

        df = pd.DataFrame(mat, columns=samples)
        df.insert(0, "protein_id", [f"G{i:03d}" for i in range(n_prot)])
        mat_path = os.path.join(self.work, "batch_paired_mat.tsv")
        df.to_csv(mat_path, sep="\t", index=False)

        # ComBat batch correction via prot_qc_impute
        qc_dir = os.path.join(self.work, "qc_combat")
        qc_res = run_tool(
            "prot_qc_impute.py",
            [
                "--input", mat_path,
                "--metadata", meta_path,
                "--normalization", "none",
                "--imputation", "none",
                "--batch_col", "batch",
                "--batch_method", "combat",
                "--output_dir", qc_dir,
            ],
        )
        self.assertTrue(qc_res["batch_correction"]["applied"])
        self.assertEqual(qc_res["batch_correction"]["method"], "combat")
        adj = pd.read_csv(qc_res["processed_matrix"], sep="\t").set_index("protein_id")
        b1_cols = [s for s, b in zip(samples, meta["batch"]) if b == "B1"]
        b2_cols = [s for s, b in zip(samples, meta["batch"]) if b == "B2"]
        batch_gap_after = abs(float(adj[b2_cols].mean().mean() - adj[b1_cols].mean().mean()))
        self.assertLess(batch_gap_after, 0.4)

        # Paired + batch-covariate moderated linear model on unadjusted matrix
        de_dir = os.path.join(self.work, "de_paired")
        de_res = run_tool(
            "prot_de.py",
            [
                "--input", mat_path,
                "--metadata", meta_path,
                "--case", "treated",
                "--control", "control",
                "--method", "moderated_t",
                "--paired_col", "donor",
                "--covariates", "batch",
                "--output_dir", de_dir,
            ],
        )
        self.assertEqual(de_res["design"]["n_pairs"], 5)
        self.assertEqual(de_res["design"]["paired_col"], "donor")
        self.assertGreaterEqual(de_res["n_up"], 8)

        # PTM paired moderated linear model
        ptm_dir = os.path.join(self.work, "ptm_paired")
        ptm_res = run_tool(
            "prot_ptm.py",
            [
                "--ptm_matrix", mat_path,
                "--metadata", meta_path,
                "--site_col", "protein_id",
                "--case", "treated",
                "--control", "control",
                "--paired_col", "donor",
                "--covariates", "batch",
                "--output_dir", ptm_dir,
            ],
        )
        self.assertEqual(ptm_res["design"]["n_pairs"], 5)
        self.assertGreaterEqual(ptm_res["n_up"], 8)

    def test_04_fetch_db_gmt_and_ksea_offline(self):
        fetch_dir = os.path.join(self.work, "prot_fetch_cache")

        # 1) GMT fetch + SHA-256 repeat cache
        raw_gmt = Path(self.work) / "reactome_sample.gmt"
        raw_gmt.write_text(
            "REACTOME_SIGNALING\tna\tAKT1\tMAPK1\tEGFR\tMTOR\n"
            "REACTOME_CELL_CYCLE\tna\tCDK1\tCDK2\tRB1\tTP53\n",
            encoding="utf-8",
        )
        res1 = run_tool(
            "prot_fetch_db.py",
            [
                "--resource", "reactome",
                "--species", "human",
                "--source_url", raw_gmt.as_uri(),
                "--output_dir", fetch_dir,
            ],
        )
        self.assertEqual(res1["tool"], "prot_fetch_db")
        self.assertFalse(res1["cached"])
        self.assertEqual(res1["format"], "gmt")
        self.assertEqual(res1["n_groups"], 2)

        res2 = run_tool(
            "prot_fetch_db.py",
            [
                "--resource", "reactome",
                "--species", "human",
                "--output_dir", fetch_dir,
            ],
        )
        self.assertTrue(res2["cached"])

        # 2) OmniPath enz_sub kinase-substrate normalization + artifact descriptor
        raw_enz = Path(self.work) / "omnipath_enz_sub.tsv"
        raw_enz.write_text(
            "enzyme_genesymbol\tsubstrate_genesymbol\tresidue_type\tresidue_offset\tmodification\n"
            "CDK1\tLMNA\tS\t22\tphosphorylation\n"
            "CDK1\tRB1\tS\t795\tphosphorylation\n"
            "MAPK1\tELK1\tS\t383\tphosphorylation\n"
            "EP300\tTP53\tK\t382\tacetylation\n",
            encoding="utf-8",
        )
        ksea_res = run_tool(
            "prot_fetch_db.py",
            [
                "--resource", "kinase_substrates",
                "--species", "human",
                "--modification", "phosphorylation",
                "--site_sep", "_",
                "--source_url", raw_enz.as_uri(),
                "--output_dir", fetch_dir,
            ],
        )
        self.assertEqual(ksea_res["format"], "tsv")
        self.assertEqual(ksea_res["n_groups"], 2)
        self.assertEqual(ksea_res["n_entries"], 3)
        self.assertTrue(os.path.exists(ksea_res["output_path"] + ".phi-artifact.json"))
        kdf = pd.read_csv(ksea_res["output_path"], sep="\t")
        self.assertEqual(list(kdf.columns), ["kinase", "site_id", "substrate_gene", "residue", "modification"])
        self.assertIn("LMNA_S22", set(kdf["site_id"]))

        # Cache must invalidate when modification or site_sep changes
        ksea_colon = run_tool(
            "prot_fetch_db.py",
            [
                "--resource", "kinase_substrates",
                "--species", "human",
                "--modification", "phosphorylation",
                "--site_sep", ":",
                "--source_url", raw_enz.as_uri(),
                "--output_dir", fetch_dir,
            ],
        )
        self.assertFalse(ksea_colon["cached"])
        kdf_colon = pd.read_csv(ksea_colon["output_path"], sep="\t")
        self.assertIn("LMNA:S22", set(kdf_colon["site_id"]))

    def test_05_adversarial_json_contaminants_collinearity_and_rollup(self):
        sys.modules.pop("_common", None)
        sys.path.insert(0, os.path.join(PLUGIN_DIR, "lib"))
        import _common as prot_common

        # 1. Strict JSON sanitization: NaN/Inf must serialize as null with allow_nan=False
        sanitized = prot_common._sanitize_json(
            {"a": float("nan"), "b": float("inf"), "c": float("-inf"), "d": [np.float64(1.5), np.int64(3)]}
        )
        raw_json = json.dumps(sanitized, allow_nan=False)
        parsed = json.loads(raw_json)
        self.assertIsNone(parsed["a"])
        self.assertIsNone(parsed["b"])
        self.assertIsNone(parsed["c"])
        self.assertEqual(parsed["d"], [1.5, 3])

        # 2. Semicolon-delimited contaminant / decoy tokens & case-insensitive flags
        cdf = pd.DataFrame(
            {
                "Majority protein IDs": ["P12345;CON__KRT1", "P99999;REV__DECOY1", "P55555", "P66666"],
                "Potential contaminant": ["", "", "true", ""],
            }
        )
        cmask = prot_common.contaminant_mask(cdf, "Majority protein IDs")
        self.assertEqual(cmask.tolist(), [True, True, True, False])

        # 3. Single-batch metadata must NOT be flagged as confounded
        single_batch_meta = pd.DataFrame(
            {
                "sample": ["S1", "S2", "S3", "S4"],
                "condition": ["ctrl", "ctrl", "trt", "trt"],
                "batch": ["B1", "B1", "B1", "B1"],
            }
        )
        collin_single = prot_common.check_collinearity(single_batch_meta, "condition", "batch")
        self.assertFalse(collin_single["confounded"])

        confounded_meta = pd.DataFrame(
            {
                "sample": ["S1", "S2", "S3", "S4"],
                "condition": ["ctrl", "ctrl", "trt", "trt"],
                "batch": ["B1", "B1", "B2", "B2"],
            }
        )
        collin_conf = prot_common.check_collinearity(confounded_meta, "condition", "batch")
        self.assertTrue(collin_conf["confounded"])

        # 4. prot_inspect on UTF-8 BOM + 0-row table produces strict JSON (no NaN)
        empty_bom_path = os.path.join(self.work, "empty_bom.tsv")
        Path(empty_bom_path).write_text("\ufeffprotein_id\tS1\tS2\n", encoding="utf-8")
        insp_empty = run_tool("prot_inspect.py", ["--input", empty_bom_path])
        self.assertEqual(insp_empty["id_col"], "protein_id")
        self.assertEqual(insp_empty["n_features"], 0)
        self.assertEqual(insp_empty["overall_missing_fraction"], 0.0)

        # 5. prot_rollup deduplicates repeated protein IDs ("P001;P001") and sums on linear scale
        pep_dup = pd.DataFrame(
            [
                {"Precursor.Id": "PEP1", "Protein.Group": "P001;P001", "S1": 20.0, "S2": 20.0},
                {"Precursor.Id": "PEP2", "Protein.Group": "P001", "S1": 20.0, "S2": 20.0},
            ]
        )
        pep_dup_path = os.path.join(self.work, "pep_dup.tsv")
        pep_dup.to_csv(pep_dup_path, sep="\t", index=False)
        roll_sum_dir = os.path.join(self.work, "rollup_sum_adv")
        roll_sum = run_tool(
            "prot_rollup.py",
            [
                "--input", pep_dup_path,
                "--method", "sum",
                "--shared_peptides", "unique_only",
                "--min_peptides", "2",
                "--output_dir", roll_sum_dir,
            ],
        )
        self.assertEqual(roll_sum["n_shared_peptides_dropped"], 0)
        self.assertEqual(roll_sum["n_proteins_quantified"], 1)
        sum_mat = pd.read_csv(roll_sum["protein_matrix"], sep="\t").set_index("protein_id")
        # Linear sum of two 2^20 intensities is 2^21 -> log2 == 21.0 (NOT 40.0)
        self.assertAlmostEqual(float(sum_mat.loc["P001", "S1"]), 21.0, places=3)

    def test_06_adversarial_knn_minprob_combat_and_constant_pca(self):
        sys.modules.pop("_common", None)
        sys.path.insert(0, os.path.join(PLUGIN_DIR, "lib"))
        import _common as prot_common

        rng = np.random.default_rng(77)
        samples = ["S1", "S2", "S3", "S4"]
        # 12 proteins x 4 samples with an all-NaN row and an all-NaN column
        data = rng.normal(22.0, 1.0, size=(12, 4))
        data[0, 1] = np.nan
        data[1, :] = np.nan  # all-NaN protein row
        data[:, 3] = np.nan  # all-NaN sample column
        df_knn = pd.DataFrame(data, columns=samples)
        df_knn.insert(0, "protein_id", [f"K{i:02d}" for i in range(12)])
        knn_path = os.path.join(self.work, "knn_edge.tsv")
        df_knn.to_csv(knn_path, sep="\t", index=False)

        knn_dir = os.path.join(self.work, "qc_knn_edge")
        knn_res = run_tool(
            "prot_qc_impute.py",
            [
                "--input", knn_path,
                "--min_valid_frac", "0.0",
                "--filter_mode", "overall",
                "--normalization", "none",
                "--imputation", "knn",
                "--knn_k", "5",
                "--output_dir", knn_dir,
            ],
        )
        knn_out = pd.read_csv(knn_res["processed_matrix"], sep="\t").set_index("protein_id")
        self.assertEqual(list(knn_out.columns), samples)
        self.assertTrue(np.isfinite(knn_out.loc["K00", "S2"]))
        self.assertTrue(knn_out.loc["K01"].isna().all())
        self.assertTrue(knn_out["S4"].isna().all())

        # MinProb must leave completely empty sample column as NaN rather than fabricating N(-1.8, 0.3)
        mp_dir = os.path.join(self.work, "qc_mp_edge")
        mp_res = run_tool(
            "prot_qc_impute.py",
            [
                "--input", knn_path,
                "--min_valid_frac", "0.0",
                "--filter_mode", "overall",
                "--normalization", "none",
                "--imputation", "minprob",
                "--seed", "42",
                "--output_dir", mp_dir,
            ],
        )
        mp_out = pd.read_csv(mp_res["processed_matrix"], sep="\t").set_index("protein_id")
        self.assertTrue(mp_out["S4"].isna().all())

        # ComBat with constant (zero-variance) features and partial-NaN rank-deficient feature
        cb_samples = [f"C{i}" for i in range(8)]
        cb_mat = pd.DataFrame(rng.normal(20.0, 0.5, size=(15, 8)), index=[f"F{i}" for i in range(15)], columns=cb_samples)
        cb_mat.iloc[:, 4:] += 2.0  # batch effect
        cb_mat.loc["F0"] = 18.0  # zero-variance constant feature
        cb_mat.loc["F1", cb_samples[4:]] = np.nan  # missing entire batch B2 -> rank-deficient partial row
        cb_batch = pd.Series(["B1"] * 4 + ["B2"] * 4, index=cb_samples)
        cb_adj, cb_info = prot_common.combat_batch_correct(cb_mat, cb_batch)
        self.assertTrue(cb_info["applied"])
        # Constant feature preserved untouched, partial-NaN rank-deficient feature preserved untouched, variable features finite
        self.assertTrue(np.allclose(cb_adj.loc["F0"].to_numpy(), 18.0))
        self.assertTrue(cb_adj.loc["F1", cb_samples[4:]].isna().all())
        self.assertTrue(np.isfinite(cb_adj.iloc[2:].to_numpy()).all())

        # Zero-variance complete matrix must not emit NaN in PCA JSON
        const_df = pd.DataFrame(
            {"protein_id": ["C1", "C2", "C3", "C4"], "S1": [20.0] * 4, "S2": [20.0] * 4, "S3": [20.0] * 4}
        )
        const_path = os.path.join(self.work, "const_mat.tsv")
        const_df.to_csv(const_path, sep="\t", index=False)
        const_dir = os.path.join(self.work, "qc_const")
        const_res = run_tool(
            "prot_qc_impute.py",
            [
                "--input", const_path,
                "--normalization", "none",
                "--imputation", "none",
                "--output_dir", const_dir,
            ],
        )
        self.assertIsNone(const_res["pca"])

    def test_07_adversarial_ebayes_d0_inf_ptm_ksea_gsea_and_network(self):
        sys.modules.pop("_common", None)
        sys.path.insert(0, os.path.join(PLUGIN_DIR, "lib"))
        import _common as prot_common

        # 1. Homogeneous variances -> Smyth d0 == inf limit handled cleanly (finite pvals, JSON-safe d0=None)
        n_feat = 30
        base_ctrl = np.tile(np.array([19.8, 20.0, 20.2, 20.0]), (n_feat, 1))
        base_case = np.tile(np.array([19.8, 20.0, 20.2, 20.0]), (n_feat, 1))
        base_case[:5, :] += 2.0
        base_ctrl[10, :] = 20.0  # zero-variance feature
        base_case[10, :] = 20.0
        eb_res = prot_common.moderated_t_test(base_case, base_ctrl)
        self.assertTrue(eb_res["shrunk"])
        self.assertTrue(eb_res["d0_infinite"])
        self.assertIsNone(eb_res["d0"])
        self.assertTrue(np.all(np.isfinite(eb_res["pvalue"][:5])))
        self.assertTrue(np.all(eb_res["padj"][:5] < 1e-3))

        # 2. PTM partial protein overlap + KSEA delta == 0 (identical site log2FCs)
        samples = [f"CTRL_{i}" for i in range(1, 5)] + [f"TRT_{i}" for i in range(1, 5)]
        ptm_rows = []
        for i in range(10):
            # First 5 match PROT000..PROT004; next 5 have unmatched parent UNMATCHED_i
            parent = f"PROT{i:03d}" if i < 5 else f"UNMATCHED_{i}"
            row = {"site_id": f"{parent}_S{10 + i}", "protein_id": parent}
            for s in samples:
                row[s] = 20.0
            ptm_rows.append(row)
        ptm_edge_path = os.path.join(self.work, "ptm_edge.tsv")
        pd.DataFrame(ptm_rows).to_csv(ptm_edge_path, sep="\t", index=False)

        prot_rows = []
        for i in range(5):
            row = {"protein_id": f"PROT{i:03d}"}
            for s in samples:
                row[s] = 18.0
            prot_rows.append(row)
        prot_edge_path = os.path.join(self.work, "prot_edge.tsv")
        pd.DataFrame(prot_rows).to_csv(prot_edge_path, sep="\t", index=False)

        kt_edge = pd.DataFrame(
            [{"kinase": "KIN1", "site_id": f"PROT{i:03d}_S{10 + i}"} for i in range(4)]
        )
        kt_edge_path = os.path.join(self.work, "kt_edge.tsv")
        kt_edge.to_csv(kt_edge_path, sep="\t", index=False)

        ptm_edge_dir = os.path.join(self.work, "ptm_edge_out")
        ptm_edge_res = run_tool(
            "prot_ptm.py",
            [
                "--ptm_matrix", ptm_edge_path,
                "--protein_matrix", prot_edge_path,
                "--metadata", self.meta_path,
                "--case", "treated",
                "--control", "control",
                "--kinase_table", kt_edge_path,
                "--min_substrates", "3",
                "--output_dir", ptm_edge_dir,
            ],
        )
        self.assertEqual(ptm_edge_res["n_sites_protein_normalized"], 5)
        ptm_df = pd.read_csv(ptm_edge_res["ptm_de_table"], sep="\t").set_index("site_id")
        self.assertTrue(bool(ptm_df.loc["PROT000_S10", "protein_normalized"]))
        self.assertFalse(bool(ptm_df.loc["UNMATCHED_5_S15", "protein_normalized"]))
        self.assertEqual(ptm_edge_res["ksea"]["top_kinases"][0]["zscore"], 0.0)
        self.assertEqual(ptm_edge_res["ksea"]["top_kinases"][0]["padj"], 1.0)

        # 3. GSEA must skip pathways where k == n (all ranked proteins in set) without ZeroDivisionError
        de_small = pd.DataFrame(
            {
                "protein_id": [f"G{i}" for i in range(6)],
                "log2fc": [2.0, 1.5, 1.2, -1.1, -1.6, -2.1],
                "stat": [4.0, 3.0, 2.0, -2.0, -3.0, -4.0],
                "pvalue": [1e-4, 1e-3, 1e-2, 1e-2, 1e-3, 1e-4],
                "padj": [3e-4, 2e-3, 1e-2, 1e-2, 2e-3, 3e-4],
            }
        )
        de_small_path = os.path.join(self.work, "de_small.tsv")
        de_small.to_csv(de_small_path, sep="\t", index=False)
        gmt_full_path = os.path.join(self.work, "gmt_full.gmt")
        Path(gmt_full_path).write_text(
            "ALL_SIX\tna\tG0\tG1\tG2\tG3\tG4\tG5\n"
            "SUBSET_FIVE\tna\tG0\tG1\tG2\tG3\tG4\n",
            encoding="utf-8",
        )
        enr_edge_dir = os.path.join(self.work, "enr_edge")
        enr_edge = run_tool(
            "prot_enrichment.py",
            [
                "--de_table", de_small_path,
                "--gmt", gmt_full_path,
                "--mode", "gsea",
                "--min_set_size", "5",
                "--permutations", "50",
                "--output_dir", enr_edge_dir,
            ],
        )
        self.assertEqual(enr_edge["gsea"]["n_pathways_tested"], 1)

        # 4. prot_network with a zero-variance protein must succeed cleanly without NaN JSON
        net_df = pd.DataFrame(
            {
                "protein_id": ["N1", "N2", "N3", "N4", "CONST"],
                "S1": [1.0, 1.1, 5.0, 4.9, 10.0],
                "S2": [2.0, 2.1, 4.0, 3.9, 10.0],
                "S3": [3.0, 3.1, 3.0, 2.9, 10.0],
                "S4": [4.0, 4.1, 2.0, 1.9, 10.0],
                "S5": [5.0, 5.1, 1.0, 0.9, 10.0],
            }
        )
        net_path = os.path.join(self.work, "net_const.tsv")
        net_df.to_csv(net_path, sep="\t", index=False)
        net_dir = os.path.join(self.work, "net_const_out")
        net_res = run_tool(
            "prot_network.py",
            [
                "--input", net_path,
                "--method", "pearson",
                "--min_abs_corr", "0.8",
                "--output_dir", net_dir,
            ],
        )
        self.assertEqual(net_res["n_proteins"], 5)
        hubs_df = pd.read_csv(net_res["hubs_table"], sep="\t").set_index("protein_id")
        self.assertEqual(int(hubs_df.loc["CONST", "degree"]), 0)


if __name__ == "__main__":
    unittest.main()
