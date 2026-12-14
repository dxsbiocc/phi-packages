#!/usr/bin/env python3
"""Contract and end-to-end runtime tests for the genomics plugin (1.0.0):
- Contract checks: manifest 1.0.0, summary <= 300, 4-skill layout, lib/_common.py, tools.yaml, 10 tools/schemas, py_compile, Genomics.md
- gen_inspect (MAF validation, VAF, context, clinical & CNV alignment)
- gen_summary (gene/sample summaries, Ti/Tv spectrum, dashboard & waterfall oncoplot)
- gen_tmb_ith (FoCR TMB with explicit capture_size_mb, MATH with CNV exclusion & group test)
- gen_interactions (pairwise co-occurrence/exclusivity, 10 Sanchez-Vega pathways, clinical contrast)
- gen_signatures (SBS96 catalog + NNLS refitting with cosine similarity + 6-class fallback)
- gen_cnv (CBS/CNVkit FGA, recurrent chromosome gain/loss, clinical group test)
- gen_hrd_msi (scarHRD LOH/TAI/LST + MSIsensor-pro & MAF indel surrogate stratification)
- gen_clonality (McGranahan/PyClone CCF multiplicity MLE, 95% CI, drivers & 1/f neutral tail)
- gen_fetch_signatures (COSMIC SBS96 offline download, artifact filtering & SHA-256 cache)
"""

import importlib.util
import json
import os
import py_compile
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

HAS_SCIENTIFIC_STACK = all(
    importlib.util.find_spec(mod) is not None for mod in ("numpy", "pandas", "scipy", "matplotlib")
)
if HAS_SCIENTIFIC_STACK:
    import numpy as np
    import pandas as pd

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PLUGIN_DIR = Path(REPO_ROOT) / "resources" / "plugins" / "genomics"
LIB_DIR = PLUGIN_DIR / "lib"
SKILLS_DIR = PLUGIN_DIR / "skills"
WORKFLOW_SKILL_DIR = SKILLS_DIR / "genomics-workflow"
EXEC_SKILLS = {
    "genomics-preprocess": ["gen_vcf2maf.py", "gen_inspect.py", "gen_summary.py"],
    "genomics-signatures-cnv": [
        "gen_fetch_signatures.py",
        "gen_signatures.py",
        "gen_cnv.py",
        "gen_hrd_msi.py",
    ],
    "genomics-evolution-pathways": [
        "gen_tmb_ith.py",
        "gen_interactions.py",
        "gen_clonality.py",
    ],
}
SCRIPT_TO_SKILL = {
    script: skill for skill, scripts in EXEC_SKILLS.items() for script in scripts
}


def run_tool(script_name, args):
    skill_name = SCRIPT_TO_SKILL[script_name]
    script_path = SKILLS_DIR / skill_name / "scripts" / script_name
    cmd = [sys.executable, str(script_path)] + args
    env = {**os.environ, "MPLBACKEND": "Agg"}
    proc = subprocess.run(cmd, capture_output=True, text=True, env=env, timeout=180)
    if proc.returncode != 0:
        raise AssertionError(
            f"{script_name} failed (rc={proc.returncode})\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )
    return json.loads(proc.stdout)


class TestGenomicsContract(unittest.TestCase):
    def test_manifest_docs_skills_and_schemas_v100(self):
        manifest = (PLUGIN_DIR / "phi-package.yaml").read_text(encoding="utf-8")
        self.assertRegex(manifest, re.compile(r"^version:\s*1\.0\.0\s*$", re.M))
        self.assertRegex(manifest, re.compile(r"^toolPrefix:\s*gen\s*$", re.M))
        m_sum = re.search(r"^summary:\s*>-\n((?:\s+.*\n)+)", manifest, re.M)
        self.assertIsNotNone(m_sum)
        summary_text = " ".join(line.strip() for line in m_sum.group(1).splitlines())
        self.assertLessEqual(len(summary_text), 300)

        expected_skills = [
            "skills/genomics-workflow",
            "skills/genomics-preprocess",
            "skills/genomics-signatures-cnv",
            "skills/genomics-evolution-pathways",
        ]
        for rel_skill in expected_skills:
            self.assertIn(f"- {rel_skill}", manifest)

        # Shared library check
        common_py = LIB_DIR / "_common.py"
        self.assertTrue(common_py.is_file(), "missing lib/_common.py")
        with tempfile.TemporaryDirectory() as pyc_dir:
            py_compile.compile(str(common_py), cfile=os.path.join(pyc_dir, "_common.pyc"), doraise=True)

        readme = (PLUGIN_DIR / "README.md").read_text(encoding="utf-8")
        self.assertIn("1.0.0", readme)
        self.assertIn("10 tools", readme)
        self.assertIn("gen_hrd_msi", readme)
        self.assertIn("gen_clonality", readme)
        self.assertIn("gen_fetch_signatures", readme)

        changelog = (PLUGIN_DIR / "CHANGELOG.md").read_text(encoding="utf-8")
        self.assertIn("## 1.0.0", changelog)

        agent_md = (PLUGIN_DIR / "agents" / "Genomics.md").read_text(encoding="utf-8")
        agent_fm = agent_md.split("\n---\n", 1)[0]
        self.assertRegex(agent_fm, re.compile(r"^environment:\s*phi:base@1\s*$", re.M))
        for sname in (
            "genomics-workflow",
            "genomics-preprocess",
            "genomics-signatures-cnv",
            "genomics-evolution-pathways",
        ):
            self.assertIn(f"- {sname}", agent_fm)
        for kw in (
            "gen_hrd_msi",
            "gen_clonality",
            "hrd",
            "loh",
            "lst",
            "tai",
            "msi",
            "clonality",
            "ccf",
            "subclonal",
            "同源重组缺陷",
            "微卫星不稳定",
            "克隆演化",
        ):
            self.assertIn(kw, agent_md)

        # Orchestrator skill checks: NO scripts/, NO tools.yaml, NO phi.environment
        wf_skill_md = (WORKFLOW_SKILL_DIR / "SKILL.md").read_text(encoding="utf-8")
        wf_fm = wf_skill_md.split("\n---\n", 1)[0]
        self.assertNotRegex(wf_fm, re.compile(r"^\s+environment:", re.M))
        self.assertNotRegex(wf_fm, re.compile(r"^\s+tools:", re.M))
        self.assertNotRegex(wf_fm, re.compile(r"^\s+toolPrefix:", re.M))
        self.assertIn("- Genomics", wf_fm)
        self.assertFalse((WORKFLOW_SKILL_DIR / "scripts").exists())
        self.assertFalse((WORKFLOW_SKILL_DIR / "tools.yaml").exists())

        playbook = (WORKFLOW_SKILL_DIR / "references" / "analysis-playbook.md").read_text(encoding="utf-8")
        self.assertIn("gen_hrd_msi", playbook)
        self.assertIn("gen_clonality", playbook)

        # Executable skills checks: SKILL.md, tools.yaml, scripts/, schemas/
        total_tools = 0
        all_tool_names = []
        for sname, expected_scripts in EXEC_SKILLS.items():
            sdir = SKILLS_DIR / sname
            skill_md = (sdir / "SKILL.md").read_text(encoding="utf-8")
            fm = skill_md.split("\n---\n", 1)[0]
            self.assertRegex(fm, re.compile(r"^\s+environment:\s*phi:base@1\s*$", re.M))
            self.assertRegex(fm, re.compile(r"^\s+tools:\s*\./tools\.yaml\s*$", re.M))
            self.assertNotRegex(fm, re.compile(r"^\s+toolPrefix:", re.M))
            self.assertIn("- Genomics", fm)

            tools_yaml_path = sdir / "tools.yaml"
            self.assertTrue(tools_yaml_path.is_file(), f"missing {sname}/tools.yaml")
            tools_yaml = tools_yaml_path.read_text(encoding="utf-8")
            self.assertRegex(tools_yaml, re.compile(rf"^skill:\s*{re.escape(sname)}\s*$", re.M))
            self.assertRegex(tools_yaml, re.compile(r"^environment:\s*phi:base@1\s*$", re.M))

            tool_names = re.findall(r"^  - name:\s+(\S+)", tools_yaml, re.M)
            script_refs = re.findall(r"^    script:\s+(\S+)", tools_yaml, re.M)
            output_schemas = re.findall(r"^    output:\s+(\S+)", tools_yaml, re.M)

            self.assertEqual(len(tool_names), len(expected_scripts), f"{sname}: tool count mismatch")
            self.assertEqual(len(script_refs), len(expected_scripts), f"{sname}: script ref count mismatch")
            self.assertEqual(len(output_schemas), len(expected_scripts), f"{sname}: schema count mismatch")
            total_tools += len(tool_names)
            all_tool_names.extend(tool_names)

            with tempfile.TemporaryDirectory() as pyc_dir:
                for sref in script_refs:
                    spath = sdir / sref
                    self.assertTrue(spath.is_file(), f"{sname}: missing script {sref}")
                    py_compile.compile(str(spath), cfile=os.path.join(pyc_dir, f"{spath.stem}.pyc"), doraise=True)

            for rel in output_schemas:
                schema_path = sdir / rel
                self.assertTrue(schema_path.is_file(), f"{sname}: missing schema {rel}")
                json.loads(schema_path.read_text(encoding="utf-8"))

            actual_py = sorted(p.name for p in (sdir / "scripts").glob("*.py"))
            self.assertEqual(actual_py, sorted(expected_scripts), f"{sname}: scripts mismatch")

        self.assertEqual(total_tools, 10)
        self.assertIn("hrd_msi", all_tool_names)
        self.assertIn("clonality", all_tool_names)
        self.assertIn("fetch_signatures", all_tool_names)


@unittest.skipUnless(HAS_SCIENTIFIC_STACK, "requires plugin:genomics scientific stack (numpy/pandas/scipy/matplotlib)")
class TestGenomicsPlugin(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmpdir = tempfile.TemporaryDirectory()
        cls.work = cls.tmpdir.name
        rng = np.random.default_rng(77)

        # 20 samples: 10 responder, 10 nonresponder
        samples = [f"S{i:02d}" for i in range(1, 21)]
        groups = ["responder"] * 10 + ["nonresponder"] * 10
        cls.clin_path = os.path.join(cls.work, "clinical.tsv")
        pd.DataFrame({"Tumor_Sample_Barcode": samples, "response": groups}).to_csv(
            cls.clin_path, sep="\t", index=False
        )

        # Build synthetic MAF with clear biological patterns:
        # - TP53 + PIK3CA co-occurring in responders
        # - KRAS mutually exclusive with EGFR
        # - Rich SBS1 (N[C>T]G) in responders vs SBS4 (C>A) in nonresponders
        maf_rows = []
        bases = ["A", "C", "G", "T"]
        for idx, s in enumerate(samples):
            is_resp = idx < 10
            # Driver hits
            if is_resp:
                for gene, vc in [("TP53", "Missense_Mutation"), ("PIK3CA", "Missense_Mutation"), ("EGFR", "Missense_Mutation")]:
                    if idx < 8:
                        maf_rows.append({
                            "Hugo_Symbol": gene, "Chromosome": "17", "Start_Position": 7577120 + idx,
                            "End_Position": 7577120 + idx, "Reference_Allele": "C", "Tumor_Seq_Allele2": "T",
                            "Variant_Classification": vc, "Variant_Type": "SNP",
                            "Tumor_Sample_Barcode": s, "t_vaf": round(float(rng.uniform(0.25, 0.55)), 4),
                            "Context": "ACG",
                        })
            else:
                if idx < 18:
                    maf_rows.append({
                        "Hugo_Symbol": "KRAS", "Chromosome": "12", "Start_Position": 25398284 + idx,
                        "End_Position": 25398284 + idx, "Reference_Allele": "C", "Tumor_Seq_Allele2": "A",
                        "Variant_Classification": "Missense_Mutation", "Variant_Type": "SNP",
                        "Tumor_Sample_Barcode": s, "t_vaf": round(float(rng.uniform(0.15, 0.50)), 4),
                        "Context": "CCA",
                    })
                    maf_rows.append({
                        "Hugo_Symbol": "APC", "Chromosome": "5", "Start_Position": 112175000 + idx,
                        "End_Position": 112175000 + idx, "Reference_Allele": "C", "Tumor_Seq_Allele2": "T",
                        "Variant_Classification": "Nonsense_Mutation", "Variant_Type": "SNP",
                        "Tumor_Sample_Barcode": s, "t_vaf": round(float(rng.uniform(0.10, 0.60)), 4),
                        "Context": "TCG",
                    })

            # Background SNVs (30 in responders -> higher TMB, 15 in nonresponders)
            n_bg = 30 if is_resp else 15
            for k in range(n_bg):
                b5 = bases[int(rng.integers(0, 4))]
                if is_resp and k % 2 == 0:
                    ref, alt, ctx = "C", "T", f"{b5}CG"
                else:
                    ref, alt, ctx = "C", "A", f"{b5}C{bases[int(rng.integers(0, 4))]}"
                vc = "Silent" if k % 5 == 0 else "Missense_Mutation"
                maf_rows.append({
                    "Hugo_Symbol": f"GENE{k:02d}", "Chromosome": str((k % 5) + 1),
                    "Start_Position": 100000 + k * 5000, "End_Position": 100000 + k * 5000,
                    "Reference_Allele": ref, "Tumor_Seq_Allele2": alt,
                    "Variant_Classification": vc, "Variant_Type": "SNP",
                    "Tumor_Sample_Barcode": s, "t_vaf": round(float(rng.uniform(0.08, 0.55)), 4),
                    "Context": ctx,
                })

        cls.maf_path = os.path.join(cls.work, "cohort.maf")
        pd.DataFrame(maf_rows).to_csv(cls.maf_path, sep="\t", index=False)

        # Synthetic 2-signature SBS96 reference matrix (SBS1_like: N[C>T]G, SBS4_like: N[C>A]N)
        sys.modules.pop("_common", None)
        sys.path.insert(0, str(LIB_DIR))
        from _common import all_sbs96_channels
        channels = all_sbs96_channels()
        sbs1 = np.array([1.0 if ch.endswith("[C>T]G") else 0.001 for ch in channels], dtype=float)
        sbs1 /= sbs1.sum()
        sbs4 = np.array([1.0 if "[C>A]" in ch else 0.001 for ch in channels], dtype=float)
        sbs4 /= sbs4.sum()
        cls.ref_sig_path = os.path.join(cls.work, "cosmic_ref.tsv")
        pd.DataFrame({"Type": channels, "SBS1": sbs1, "SBS4": sbs4}).to_csv(
            cls.ref_sig_path, sep="\t", index=False
        )

        # Synthetic CNV .seg file
        seg_rows = []
        for idx, s in enumerate(samples):
            is_resp = idx < 10
            seg_rows.append({"Sample": s, "Chromosome": "1", "Start": 1, "End": 10000000, "Segment_Mean": 0.02})
            seg_rows.append({"Sample": s, "Chromosome": "8", "Start": 1, "End": 8000000, "Segment_Mean": 0.65 if is_resp else 0.05})
            seg_rows.append({"Sample": s, "Chromosome": "17", "Start": 1, "End": 9000000, "Segment_Mean": -0.55 if not is_resp else -0.02})
        cls.seg_path = os.path.join(cls.work, "cohort.seg")
        pd.DataFrame(seg_rows).to_csv(cls.seg_path, sep="\t", index=False)

    @classmethod
    def tearDownClass(cls):
        cls.tmpdir.cleanup()

    def test_01_full_genomics_chain(self):
        # 1. gen_inspect
        insp = run_tool(
            "gen_inspect.py",
            ["--maf", self.maf_path, "--clinical", self.clin_path, "--seg", self.seg_path],
        )
        self.assertEqual(insp["n_samples"], 20)
        self.assertTrue(insp["vaf"]["present"])
        self.assertEqual(insp["context_column"], "Context")
        self.assertEqual(insp["clinical"]["n_matched_samples"], 20)
        self.assertEqual(insp["cnv_seg"]["n_matched_with_maf"], 20)

        # 2. gen_summary
        sum_dir = os.path.join(self.work, "summary")
        summ = run_tool("gen_summary.py", ["--maf", self.maf_path, "--top_genes", "15", "--output_dir", sum_dir])
        self.assertEqual(summ["n_samples"], 20)
        self.assertIsNotNone(summ["titv_ratio"])
        self.assertEqual(len(summ["figures"]), 2)
        self.assertEqual(len(summ["artifacts"]), 5)
        for art in summ["artifacts"]:
            self.assertTrue(os.path.exists(art + ".phi-artifact.json"))

        # 3. gen_tmb_ith (with CNV exclusion + clinical group test)
        tmb_dir = os.path.join(self.work, "tmb_ith")
        tmb = run_tool(
            "gen_tmb_ith.py",
            [
                "--maf", self.maf_path,
                "--capture_size_mb", "2.0",
                "--min_vaf", "0.05",
                "--seg", self.seg_path,
                "--clinical", self.clin_path,
                "--group_col", "response",
                "--output_dir", tmb_dir,
            ],
        )
        self.assertTrue(tmb["cnv_filtered_for_math"])
        self.assertIsNotNone(tmb["tmb_median"])
        self.assertIsNotNone(tmb["math_median"])
        self.assertLess(tmb["group_comparison"]["tmb_per_mb"]["pvalue"], 0.01)

        # 4. gen_interactions (co-occurrence/exclusivity + 10 pathways + clinical contrast)
        int_dir = os.path.join(self.work, "interactions")
        inter = run_tool(
            "gen_interactions.py",
            [
                "--maf", self.maf_path,
                "--clinical", self.clin_path,
                "--group_col", "response",
                "--case", "responder",
                "--control", "nonresponder",
                "--top_genes", "15",
                "--output_dir", int_dir,
            ],
        )
        self.assertGreaterEqual(inter["n_significant_pairs"], 1)
        self.assertEqual(len(inter["pathways"]), 10)
        self.assertGreaterEqual(inter["cohort_comparison"]["n_significant"], 2)
        self.assertEqual(len(inter["figures"]), 2)

        # 5. gen_signatures (SBS96 + COSMIC NNLS refitting)
        sig_dir = os.path.join(self.work, "signatures")
        sig = run_tool(
            "gen_signatures.py",
            [
                "--maf", self.maf_path,
                "--ref_signatures", self.ref_sig_path,
                "--min_snvs", "10",
                "--output_dir", sig_dir,
            ],
        )
        self.assertEqual(sig["mode"], "sbs96")
        self.assertEqual(sig["refitting"]["n_samples_fitted"], 20)
        self.assertGreater(sig["refitting"]["median_cosine_similarity"], 0.75)
        self.assertEqual(len(sig["figures"]), 2)

        # 6. gen_cnv
        cnv_dir = os.path.join(self.work, "cnv")
        cnv = run_tool(
            "gen_cnv.py",
            [
                "--seg", self.seg_path,
                "--clinical", self.clin_path,
                "--group_col", "response",
                "--output_dir", cnv_dir,
            ],
        )
        self.assertEqual(cnv["n_samples"], 20)
        self.assertGreater(cnv["median_fga"], 0.2)
        self.assertEqual(len(cnv["figures"]), 1)

    def test_02_hrd_msi_and_clonality(self):
        # 7. gen_hrd_msi: exact LOH / TAI / LST verification on hg38
        ascat_path = os.path.join(self.work, "ascat_segments.tsv")
        ascat_rows = [
            # HRD_SAMPLE:
            # chr1 p-arm LOH+TAI (25.5 Mb > 15 Mb & >= 11 Mb near telomere, not whole-arm): +1 LOH, +1 TAI
            {"sample": "HRD_SAMPLE", "chrom": "chr1", "start": 500000, "end": 26000000, "nMajor": 2, "nMinor": 0},
            # chr1 p-arm adjacent balanced gain (16 Mb >= 10 Mb): +1 LST break with prev
            {"sample": "HRD_SAMPLE", "chrom": "chr1", "start": 26000001, "end": 42000000, "nMajor": 2, "nMinor": 1},
            # chr1 p-arm tiny < 3 Mb noise (1.2 Mb): smoothed out before LST
            {"sample": "HRD_SAMPLE", "chrom": "chr1", "start": 42000001, "end": 43200000, "nMajor": 1, "nMinor": 1},
            # chr1 p-arm gain (16.8 Mb >= 10 Mb): +1 LST break with 26M..42M after smoothing 1.2 Mb
            {"sample": "HRD_SAMPLE", "chrom": "chr1", "start": 43200001, "end": 60000000, "nMajor": 3, "nMinor": 1},
            # chr1 q-arm telomeric imbalance (28.5 Mb >= 11 Mb, within 2 Mb of chr1 end): +1 TAI
            {"sample": "HRD_SAMPLE", "chrom": "chr1", "start": 220000000, "end": 248500000, "nMajor": 3, "nMinor": 1},
            # chr2 whole-chromosome LOH: must be excluded from LOH, TAI, LST (0, 0, 0)
            {"sample": "HRD_SAMPLE", "chrom": "chr2", "start": 1, "end": 242000000, "nMajor": 2, "nMinor": 0},
            # chr3 whole p-arm imbalance (reaches centromere): must be excluded from TAI (0 TAI)
            {"sample": "HRD_SAMPLE", "chrom": "chr3", "start": 1, "end": 87000000, "nMajor": 2, "nMinor": 1},
            # chr3 interstitial q-arm LOH (25 Mb > 15 Mb, away from telomere): +1 LOH
            {"sample": "HRD_SAMPLE", "chrom": "chr3", "start": 120000000, "end": 145000000, "nMajor": 2, "nMinor": 0},
            # MSI_SAMPLE & HRP_MSS_SAMPLE: balanced diploid
            {"sample": "MSI_SAMPLE", "chrom": "chr1", "start": 1, "end": 248000000, "nMajor": 1, "nMinor": 1},
            {"sample": "HRP_MSS_SAMPLE", "chrom": "chr1", "start": 1, "end": 248000000, "nMajor": 1, "nMinor": 1},
        ]
        pd.DataFrame(ascat_rows).to_csv(ascat_path, sep="\t", index=False)

        msi_path = os.path.join(self.work, "msisensor.tsv")
        pd.DataFrame([
            {"sample": "HRD_SAMPLE", "Total_Number_of_Sites": 1000, "Number_of_Somatic_Sites": 8, "%": 0.8},
            {"sample": "MSI_SAMPLE", "Total_Number_of_Sites": 1000, "Number_of_Somatic_Sites": 185, "%": 18.5},
            {"sample": "HRP_MSS_SAMPLE", "Total_Number_of_Sites": 1000, "Number_of_Somatic_Sites": 4, "%": 0.4},
        ]).to_csv(msi_path, sep="\t", index=False)

        hrd_dir = os.path.join(self.work, "hrd_msi")
        hrd_res = run_tool(
            "gen_hrd_msi.py",
            [
                "--segments", ascat_path,
                "--msi_table", msi_path,
                "--genome", "hg38",
                "--hrd_cutoff", "5",
                "--msi_pct_cutoff", "3.5",
                "--output_dir", hrd_dir,
            ],
        )
        self.assertEqual(hrd_res["n_samples"], 3)
        by_sample = {r["sample"]: r for r in hrd_res["samples"]}
        self.assertEqual(by_sample["HRD_SAMPLE"]["loh_score"], 2)
        self.assertEqual(by_sample["HRD_SAMPLE"]["tai_score"], 2)
        self.assertEqual(by_sample["HRD_SAMPLE"]["lst_score"], 2)
        self.assertEqual(by_sample["HRD_SAMPLE"]["hrd_sum"], 6)
        self.assertTrue(by_sample["HRD_SAMPLE"]["hrd_positive"])
        self.assertEqual(by_sample["HRD_SAMPLE"]["biomarker_stratum"], "HRD_pos_MSS")
        self.assertEqual(by_sample["MSI_SAMPLE"]["msi_status"], "MSI-H")
        self.assertEqual(by_sample["MSI_SAMPLE"]["biomarker_stratum"], "MSI_H")
        self.assertEqual(by_sample["HRP_MSS_SAMPLE"]["biomarker_stratum"], "HR_proficient_MSS")
        for art in hrd_res["artifacts"]:
            self.assertTrue(os.path.exists(art + ".phi-artifact.json"))

        # 8. gen_clonality: purity=0.60, CN=3 -> clonal CCF~1.0 vs subclonal CCF~0.35
        pur_path = os.path.join(self.work, "purity.tsv")
        pd.DataFrame([{"sample": "CLONAL_TUMOR", "purity": 0.60, "ploidy": 3.0}]).to_csv(
            pur_path, sep="\t", index=False
        )
        cn_seg_path = os.path.join(self.work, "clonality_segs.tsv")
        pd.DataFrame([
            {"sample": "CLONAL_TUMOR", "chrom": "17", "start": 1, "end": 80000000, "total_cn": 3},
            {"sample": "CLONAL_TUMOR", "chrom": "3", "start": 1, "end": 190000000, "total_cn": 3},
            {"sample": "CLONAL_TUMOR", "chrom": "12", "start": 1, "end": 130000000, "total_cn": 3},
        ]).to_csv(cn_seg_path, sep="\t", index=False)

        # Under purity=0.60, CN=3: f_exp(1) = 0.60 / (0.60*3 + 0.40*2) = 0.23077, f_exp(2) = 0.46154
        clon_rows = [
            # Clonal multiplicity=1 (VAF=0.23 -> CCF ~ 0.9967)
            {"Hugo_Symbol": "TP53", "Tumor_Sample_Barcode": "CLONAL_TUMOR", "Chromosome": "17", "Start_Position": 7577120, "Variant_Classification": "Missense_Mutation", "t_alt_count": 23, "t_ref_count": 77},
            # Clonal multiplicity=2 (VAF=0.46 -> CCF ~ 0.9967)
            {"Hugo_Symbol": "PIK3CA", "Tumor_Sample_Barcode": "CLONAL_TUMOR", "Chromosome": "3", "Start_Position": 178936091, "Variant_Classification": "Missense_Mutation", "t_alt_count": 46, "t_ref_count": 54},
            # Subclonal CCF ~ 0.35 (VAF=0.08 -> CCF = 0.08 * 2.60 / 0.60 = 0.3467)
            {"Hugo_Symbol": "KRAS", "Tumor_Sample_Barcode": "CLONAL_TUMOR", "Chromosome": "12", "Start_Position": 25398284, "Variant_Classification": "Missense_Mutation", "t_alt_count": 8, "t_ref_count": 92},
        ]
        # Add neutral-tail variants in [0.12, 0.24] following M(f) ~ 1/f
        for idx, alt_c in enumerate([12, 13, 14, 15, 16, 18, 20, 22, 24], start=1):
            clon_rows.append({
                "Hugo_Symbol": f"PASSENGER{idx}",
                "Tumor_Sample_Barcode": "CLONAL_TUMOR",
                "Chromosome": "12",
                "Start_Position": 50000000 + idx * 10000,
                "Variant_Classification": "Missense_Mutation",
                "t_alt_count": alt_c,
                "t_ref_count": 100 - alt_c,
            })

        clon_maf = os.path.join(self.work, "clonality.maf")
        pd.DataFrame(clon_rows).to_csv(clon_maf, sep="\t", index=False)

        clon_dir = os.path.join(self.work, "clonality")
        clon_res = run_tool(
            "gen_clonality.py",
            [
                "--maf", clon_maf,
                "--purity_table", pur_path,
                "--segments", cn_seg_path,
                "--output_dir", clon_dir,
            ],
        )
        self.assertEqual(clon_res["n_samples"], 1)
        var_df = pd.read_csv(clon_res["variants_table"], sep="\t")
        by_gene = {r["Hugo_Symbol"]: r for _, r in var_df.iterrows()}

        self.assertEqual(by_gene["TP53"]["multiplicity"], 1)
        self.assertAlmostEqual(by_gene["TP53"]["ccf"], 0.9967, places=2)
        self.assertEqual(by_gene["TP53"]["clonality"], "clonal")
        self.assertTrue(bool(by_gene["TP53"]["is_driver"]))

        self.assertEqual(by_gene["PIK3CA"]["multiplicity"], 2)
        self.assertAlmostEqual(by_gene["PIK3CA"]["ccf"], 0.9967, places=2)
        self.assertEqual(by_gene["PIK3CA"]["clonality"], "clonal")

        self.assertEqual(by_gene["KRAS"]["multiplicity"], 1)
        self.assertAlmostEqual(by_gene["KRAS"]["ccf"], 0.3467, places=2)
        self.assertEqual(by_gene["KRAS"]["clonality"], "subclonal")
        self.assertIsNotNone(clon_res["median_r2_neutral"])
        self.assertGreater(clon_res["median_r2_neutral"], 0.80)
        for art in clon_res["artifacts"]:
            self.assertTrue(os.path.exists(art + ".phi-artifact.json"))

    def test_04_fetch_signatures_offline_and_chain(self):
        sys.modules.pop("_common", None)
        sys.path.insert(0, str(LIB_DIR))
        from _common import all_sbs96_channels

        channels = all_sbs96_channels()
        cosmic_df = pd.DataFrame({
            "Type": channels,
            "SBS1": [0.2 if "[C>T]G" in c else (1.0 - 0.2 * 4) / 92.0 for c in channels],
            "SBS4": [0.15 if "[C>A]" in c else (1.0 - 0.15 * 16) / 80.0 for c in channels],
            "SBS43": [1.0 / 96.0 for _ in channels],  # known sequencing artifact
        })
        raw_cosmic = Path(self.work) / "COSMIC_v3.4_SBS_GRCh38.txt"
        cosmic_df.to_csv(raw_cosmic, sep="\t", index=False)

        fetch_dir = os.path.join(self.work, "fetched_cosmic")
        res1 = run_tool(
            "gen_fetch_signatures.py",
            [
                "--genome", "GRCh38",
                "--cosmic_version", "3.4",
                "--exclude_artifacts",
                "--source_url", raw_cosmic.as_uri(),
                "--output_dir", fetch_dir,
            ],
        )
        self.assertEqual(res1["tool"], "gen_fetch_signatures")
        self.assertFalse(res1["cached"])
        self.assertEqual(res1["n_channels"], 96)
        self.assertEqual(res1["n_signatures"], 2)
        self.assertEqual(res1["n_artifacts_removed"], 1)
        self.assertTrue(os.path.exists(res1["output_path"] + ".phi-artifact.json"))

        # Repeat without --force hits SHA-256 cache
        res2 = run_tool(
            "gen_fetch_signatures.py",
            [
                "--genome", "GRCh38",
                "--cosmic_version", "3.4",
                "--exclude_artifacts",
                "--output_dir", fetch_dir,
            ],
        )
        self.assertTrue(res2["cached"])

        # Chain into gen_signatures
        sig2 = run_tool(
            "gen_signatures.py",
            [
                "--maf", self.maf_path,
                "--ref_signatures", res1["output_path"],
                "--min_snvs", "10",
                "--output_dir", os.path.join(self.work, "signatures_from_fetch"),
            ],
        )
        self.assertEqual(sig2["refitting"]["n_samples_fitted"], 20)

    def test_05_adversarial_scientific_and_json_regressions(self):
        sys.modules.pop("_common", None)
        sys.path.insert(0, str(LIB_DIR))
        from _common import bh_fdr, canonical_sbs96, sanitize_json

        # 1. SBS96 pyrimidine reverse-complement order & edge cases
        self.assertEqual(canonical_sbs96("G", "A", "AGT"), "A[C>T]T")
        self.assertEqual(canonical_sbs96("G", "A", "CGT"), "A[C>T]G")
        self.assertEqual(canonical_sbs96("A", "G", "CAT"), "A[T>C]G")
        # Reverse-strand context (center is complement of ref)
        self.assertEqual(canonical_sbs96("C", "T", "AGT"), "A[C>T]T")
        # Even-length context rejected
        self.assertIsNone(canonical_sbs96("C", "T", "ACGT"))

        # 2. Strict JSON sanitization & BH FDR with NaNs
        cleaned = sanitize_json({"a": float("nan"), "b": float("inf"), "c": [float("-inf"), 1.5]})
        self.assertIsNone(cleaned["a"])
        self.assertIsNone(cleaned["b"])
        self.assertEqual(cleaned["c"], [None, 1.5])
        raw_json = json.dumps(cleaned, allow_nan=False)
        json.loads(raw_json, parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"bad JSON: {c}")))

        fdr = bh_fdr(np.array([0.01, np.nan, 0.04]))
        self.assertAlmostEqual(float(fdr[0]), 0.02, places=6)
        self.assertTrue(np.isnan(fdr[1]))
        self.assertAlmostEqual(float(fdr[2]), 0.04, places=6)

        # 3. gen_tmb_ith: exact Mroz & Rocco 1.4826 MATH scaling + silent exclusion + Chr1 CNV + 3-group identical Kruskal
        tmb_maf = os.path.join(self.work, "adv_tmb.maf")
        adv_rows = []
        # Sample A: 5 missense SNVs with VAFs [0.10, 0.20, 0.30, 0.40, 0.50] + 2 Silent -> TMB = 5/2.0 = 2.5
        # MATH = 100 * (1.4826 * 0.10) / 0.30 = 49.42
        for i, v in enumerate([0.10, 0.20, 0.30, 0.40, 0.50]):
            adv_rows.append({
                "Hugo_Symbol": f"G{i}", "Chromosome": "Chr1", "Start_Position": 1000 + i * 100,
                "End_Position": 1000 + i * 100, "Reference_Allele": "C", "Tumor_Seq_Allele2": "T",
                "Variant_Classification": "Missense_Mutation", "Variant_Type": "SNP",
                "Tumor_Sample_Barcode": "SA", "t_vaf": v,
            })
        for i in range(2):
            adv_rows.append({
                "Hugo_Symbol": f"SIL{i}", "Chromosome": "Chr2", "Start_Position": 5000 + i * 100,
                "End_Position": 5000 + i * 100, "Reference_Allele": "C", "Tumor_Seq_Allele2": "T",
                "Variant_Classification": "Silent", "Variant_Type": "SNP",
                "Tumor_Sample_Barcode": "SA", "t_vaf": 0.30,
            })
        # Sample B..G: identical TMB across 3 clinical groups to test Kruskal identical-values guard, <3 VAF loci -> MATH NaN
        for s in ["SB", "SC", "SD", "SE", "SF", "SG"]:
            adv_rows.append({
                "Hugo_Symbol": "TP53", "Chromosome": "Chr17", "Start_Position": 7577120,
                "End_Position": 7577120, "Reference_Allele": "C", "Tumor_Seq_Allele2": "T",
                "Variant_Classification": "Missense_Mutation", "Variant_Type": "SNP",
                "Tumor_Sample_Barcode": s, "t_vaf": 0.30,
            })
        pd.DataFrame(adv_rows).to_csv(tmb_maf, sep="\t", index=False)
        adv_clin = os.path.join(self.work, "adv_tmb_clin.tsv")
        pd.DataFrame({
            "Tumor_Sample_Barcode": ["SB", "SC", "SD", "SE", "SF", "SG"],
            "grp": ["G1", "G1", "G2", "G2", "G3", "G3"],
        }).to_csv(adv_clin, sep="\t", index=False)
        tmb_out = run_tool(
            "gen_tmb_ith.py",
            [
                "--maf", tmb_maf, "--capture_size_mb", "2.0", "--clinical", adv_clin,
                "--group_col", "grp", "--output_dir", os.path.join(self.work, "adv_tmb_out"),
            ],
        )
        tmb_tbl = pd.read_csv(tmb_out["table"], sep="\t").set_index("Tumor_Sample_Barcode")
        self.assertAlmostEqual(float(tmb_tbl.loc["SA", "tmb_per_mb"]), 2.5, places=4)
        # Note: SA has 7 VAF loci (5 missense [0.1..0.5] + 2 silent [0.3, 0.3]) -> median=0.30, |v-med|=[0.2,0.1,0,0,0,0.1,0.2] -> MAD=1.4826*0.1 -> MATH=49.42
        self.assertAlmostEqual(float(tmb_tbl.loc["SA", "math_score"]), 49.42, places=2)
        self.assertTrue(pd.isna(tmb_tbl.loc["SB", "math_score"]))
        self.assertEqual(tmb_out["group_comparison"]["tmb_per_mb"]["pvalue"], 1.0)

        # 4. gen_interactions: multi-hit sample counted once + infinite odds ratio -> strict JSON null + Neutral for 100%-mutated
        inter_maf = os.path.join(self.work, "adv_inter.maf")
        inter_rows = []
        # 4 samples: all 4 have TP53 (S1 has 3 TP53 mutations -> still 1 mutated sample!), S1 & S2 have PIK3CA & PTEN (perfect co-occurrence -> OR=inf)
        for s in ["S1", "S2", "S3", "S4"]:
            n_hits = 3 if s == "S1" else 1
            for k in range(n_hits):
                inter_rows.append({
                    "Hugo_Symbol": "TP53", "Chromosome": "17", "Start_Position": 7577120 + k,
                    "End_Position": 7577120 + k, "Reference_Allele": "C", "Tumor_Seq_Allele2": "T",
                    "Variant_Classification": "Missense_Mutation", "Variant_Type": "SNP",
                    "Tumor_Sample_Barcode": s,
                })
        for s in ["S1", "S2"]:
            for g in ["PIK3CA", "PTEN"]:
                inter_rows.append({
                    "Hugo_Symbol": g, "Chromosome": "3", "Start_Position": 1000,
                    "End_Position": 1000, "Reference_Allele": "C", "Tumor_Seq_Allele2": "T",
                    "Variant_Classification": "Missense_Mutation", "Variant_Type": "SNP",
                    "Tumor_Sample_Barcode": s,
                })
        pd.DataFrame(inter_rows).to_csv(inter_maf, sep="\t", index=False)
        inter_proc = subprocess.run(
            [
                sys.executable,
                str(SKILLS_DIR / "genomics-evolution-pathways" / "scripts" / "gen_interactions.py"),
                "--maf", inter_maf, "--output_dir", os.path.join(self.work, "adv_inter_out"),
            ],
            capture_output=True, text=True, env={**os.environ, "MPLBACKEND": "Agg"}, timeout=180,
        )
        self.assertEqual(inter_proc.returncode, 0, inter_proc.stderr)
        # Strict JSON parse (rejects Infinity / NaN)
        inter_json = json.loads(
            inter_proc.stdout,
            parse_constant=lambda c: (_ for _ in ()).throw(ValueError(f"non-standard JSON constant: {c}")),
        )
        pair_map = {(r["gene1"], r["gene2"]): r for r in inter_json["top_interactions"]}
        pair_map.update({(r["gene2"], r["gene1"]): r for r in inter_json["top_interactions"]})
        self.assertEqual(pair_map[("PIK3CA", "PTEN")]["n11"], 2)
        self.assertEqual(pair_map[("PIK3CA", "PTEN")]["n00"], 2)
        self.assertIsNone(pair_map[("PIK3CA", "PTEN")]["odds_ratio"])
        self.assertEqual(pair_map[("TP53", "PIK3CA")]["n11"] + pair_map[("TP53", "PIK3CA")]["n10"], 4)
        self.assertEqual(pair_map[("TP53", "PIK3CA")]["event"], "Neutral")

        # 5. gen_hrd_msi: unsorted Chr1 segments + MSI proportion 0.21 vs 0.2% + NA site counts
        hrd_seg = os.path.join(self.work, "adv_hrd_seg.tsv")
        pd.DataFrame([
            {"sample": "S_FRAC", "chrom": "Chr1", "start": 26000001, "end": 42000000, "nMajor": 2, "nMinor": 1},
            {"sample": "S_FRAC", "chrom": "Chr1", "start": 500000, "end": 26000000, "nMajor": 2, "nMinor": 0},
        ]).to_csv(hrd_seg, sep="\t", index=False)
        msi_adv = os.path.join(self.work, "adv_msi.tsv")
        pd.DataFrame([
            {"sample": "S_FRAC", "Total_Number_of_Sites": 1000, "Number_of_Somatic_Sites": 210, "%": 0.21},
            {"sample": "S_MSS", "Total_Number_of_Sites": 1000, "Number_of_Somatic_Sites": 2, "%": 0.2},
            {"sample": "S_NA", "Total_Number_of_Sites": "NA", "Number_of_Somatic_Sites": ".", "%": 15.0},
        ]).to_csv(msi_adv, sep="\t", index=False)
        hrd_adv = run_tool(
            "gen_hrd_msi.py",
            ["--segments", hrd_seg, "--msi_table", msi_adv, "--output_dir", os.path.join(self.work, "adv_hrd_out")],
        )
        by_s = {r["sample"]: r for r in hrd_adv["samples"]}
        self.assertEqual(by_s["S_FRAC"]["loh_score"], 1)
        self.assertEqual(by_s["S_FRAC"]["lst_score"], 1)
        self.assertAlmostEqual(by_s["S_FRAC"]["msi_pct"], 21.0, places=2)
        self.assertEqual(by_s["S_FRAC"]["msi_status"], "MSI-H")
        self.assertAlmostEqual(by_s["S_MSS"]["msi_pct"], 0.2, places=2)
        self.assertEqual(by_s["S_MSS"]["msi_status"], "MSS")
        self.assertEqual(by_s["S_NA"]["msi_status"], "MSI-H")

        # 6. gen_clonality: nucleotide REF/ALT columns + VAF must NOT fail; purity<=0 falls back to default_purity
        clon_tsv = os.path.join(self.work, "adv_clon.tsv")
        pd.DataFrame([
            {"Hugo_Symbol": "TP53", "Tumor_Sample_Barcode": "S1", "Chromosome": "Chr17", "Start_Position": 7577120, "REF": "C", "ALT": "T", "VAF": 0.35},
        ]).to_csv(clon_tsv, sep="\t", index=False)
        bad_pur = os.path.join(self.work, "adv_bad_pur.tsv")
        pd.DataFrame([{"sample": "S1", "purity": 0.0}]).to_csv(bad_pur, sep="\t", index=False)
        clon_adv = run_tool(
            "gen_clonality.py",
            [
                "--maf", clon_tsv, "--purity_table", bad_pur, "--default_purity", "0.70",
                "--output_dir", os.path.join(self.work, "adv_clon_out"),
            ],
        )
        self.assertEqual(clon_adv["n_variants"], 1)
        self.assertAlmostEqual(clon_adv["samples"][0]["purity"], 0.70, places=2)


class TestGenomicsVcf2MafAdversarial(unittest.TestCase):
    """Pure-Python adversarial tests for gen_vcf2maf.py (runs without scientific stack)."""

    def test_multiallelic_csq_spanning_del_indel_norm_and_fasta_context(self):
        with tempfile.TemporaryDirectory() as tmp:
            # FASTA with chr1 (length 10: A C G T A C G T A C) and chrM (length 6: G A T C G A)
            fa_path = os.path.join(tmp, "ref.fa")
            with open(fa_path, "w", encoding="utf-8") as fh:
                fh.write(">chr1\nACGTACGTAC\n>chrM\nGATCGA\n")

            vcf_path = os.path.join(tmp, "adv.vcf")
            vcf_lines = [
                "##fileformat=VCFv4.2",
                '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from Ensembl VEP. Format: Allele|Consequence|SYMBOL|Feature|CANONICAL|BIOTYPE|HGVSc|HGVSp">',
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR1",
                # 1. Multi-allelic SNP at chr1:2 (C in ACG): ALT=A is stop_gained, ALT=T is synonymous_variant
                "1\t2\t.\tC\tA,T\t.\tPASS\tCSQ=A|stop_gained|TP53|ENST1|YES|protein_coding|c.1C>A|p.Y1*,T|synonymous_variant|TP53|ENST1|YES|protein_coding|c.1C>T|p.Y1%3D\tGT:AD:DP\t1/2:50,25,25:100",
                # 2. Spanning deletion '*' at ALT index 1, real SNP 'A' at ALT index 2 (chr1:3 = G in CGT)
                "Chr1\t3\t.\tG\t*,A\t.\tPASS\tCSQ=A|missense_variant|KRAS|ENST2|YES|protein_coding|c.35G>A|p.G12D\tGT:AD:DP:AF\t0/2:80,0,20:100:0.0,0.20",
                # 3. Right-anchored multi-allelic deletion REF=GT, ALT=T at pos 3 -> DEL of G at pos 3..3
                "chr1\t3\t.\tGT\tT\t.\tPASS\tCSQ=-|frameshift_variant|APC|ENST3|YES|protein_coding|c.10del|p.X4fs\tGT:AD:DP\t0/1:70,30:100",
                # 4. Boundary pos=1 SNP (no left base -> Context must be "") and pos=10 SNP (no right base -> Context "")
                "chr1\t1\t.\tA\tG\t.\tPASS\tCSQ=G|missense_variant|B1|ENST4|YES|protein_coding||\tGT:AD:DP\t0/1:80,20:100",
                "chr1\t10\t.\tC\tT\t.\tPASS\tCSQ=T|missense_variant|B2|ENST5|YES|protein_coding||\tGT:AD:DP\t0/1:80,20:100",
                # 5. MT -> chrM resolution at pos=2 (A in GAT)
                "MT\t2\t.\tA\tG\t.\tPASS\tCSQ=G|missense_variant|MT-ND1|ENST6|YES|protein_coding||\tGT:AD:DP\t0/1:60,40:100",
                # 6. Degenerate REF == ALT must be skipped
                "chr1\t5\t.\tA\tA\t.\tPASS\tCSQ=A|missense_variant|NOOP|ENST7|YES|protein_coding||\tGT:AD:DP\t0/1:50,50:100",
            ]
            with open(vcf_path, "w", encoding="utf-8") as fh:
                fh.write("\n".join(vcf_lines) + "\n")

            out_maf = os.path.join(tmp, "out.maf")
            res = run_tool(
                "gen_vcf2maf.py",
                ["--vcf", vcf_path, "--output_maf", out_maf, "--ref_fasta", fa_path],
            )
            self.assertEqual(res["n_maf_variants"], 7)

            with open(out_maf, "r", encoding="utf-8") as fh:
                lines = [l.rstrip("\n").split("\t") for l in fh]
            header, rows = lines[0], lines[1:]
            idx = {col: i for i, col in enumerate(header)}

            # Row 0 & 1: multi-allelic C->A (Nonsense) and C->T (Silent), both with 3-mer Context "ACG"
            self.assertEqual(rows[0][idx["Tumor_Seq_Allele2"]], "A")
            self.assertEqual(rows[0][idx["Variant_Classification"]], "Nonsense_Mutation")
            self.assertEqual(rows[0][idx["Context"]], "ACG")
            self.assertEqual(rows[1][idx["Tumor_Seq_Allele2"]], "T")
            self.assertEqual(rows[1][idx["Variant_Classification"]], "Silent")
            self.assertEqual(rows[1][idx["Context"]], "ACG")

            # Row 2: spanning deletion '*' skipped without shifting alt_idx -> reads AD[2]=20, AF[1]=0.20, Context "CGT"
            self.assertEqual(rows[2][idx["Hugo_Symbol"]], "KRAS")
            self.assertEqual(rows[2][idx["t_alt_count"]], "20")
            self.assertEqual(rows[2][idx["t_vaf"]], "0.2000")
            self.assertEqual(rows[2][idx["Context"]], "CGT")

            # Row 3: right-anchored GT -> T normalized to G -> - at 3..3 DEL
            self.assertEqual(rows[3][idx["Start_Position"]], "3")
            self.assertEqual(rows[3][idx["End_Position"]], "3")
            self.assertEqual(rows[3][idx["Reference_Allele"]], "G")
            self.assertEqual(rows[3][idx["Tumor_Seq_Allele2"]], "-")
            self.assertEqual(rows[3][idx["Variant_Type"]], "DEL")
            self.assertEqual(rows[3][idx["Variant_Classification"]], "Frame_Shift_Del")

            # Row 4 & 5: chromosome boundary positions have empty Context
            self.assertEqual(rows[4][idx["Context"]], "")
            self.assertEqual(rows[5][idx["Context"]], "")

            # Row 6: MT resolved to chrM -> Context "GAT"
            self.assertEqual(rows[6][idx["Context"]], "GAT")


if __name__ == "__main__":
    unittest.main()
