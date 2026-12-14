#!/usr/bin/env python3
"""Contract, layout, AST, and end-to-end tests for multi-omics (1.0.0) and methylation (1.0.0)."""

from __future__ import annotations

import gzip
import importlib.util
import json
import py_compile
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]

MO_DIR = ROOT / "resources/plugins/multi-omics"
MO_SKILLS = {
    "multiomics-workflow": {
        "orchestrator": True,
        "scripts": set(),
        "schemas": set(),
    },
    "multiomics-preprocess": {
        "orchestrator": False,
        "scripts": {"mo_inspect.py", "mo_rna_protein.py"},
        "schemas": {"inspect-result.json", "rna-protein-result.json"},
    },
    "multiomics-integration": {
        "orchestrator": False,
        "scripts": {"mo_pair_assoc.py", "mo_factor_integration.py"},
        "schemas": {"pair-assoc-result.json", "factor-integration-result.json"},
    },
    "multiomics-subtyping": {
        "orchestrator": False,
        "scripts": {"mo_subtype.py"},
        "schemas": {"subtype-result.json"},
    },
}

METH_DIR = ROOT / "resources/plugins/methylation"
METH_SKILLS = {
    "methylation-workflow": {
        "orchestrator": True,
        "scripts": set(),
        "schemas": set(),
    },
    "methylation-preprocess": {
        "orchestrator": False,
        "scripts": {"meth_inspect.py", "meth_merge.py", "meth_qc.py"},
        "schemas": {"inspect-result.json", "merge-result.json", "qc-result.json"},
    },
    "methylation-dmr": {
        "orchestrator": False,
        "scripts": {"meth_dmr.py"},
        "schemas": {"dmr-result.json"},
    },
    "methylation-annotation": {
        "orchestrator": False,
        "scripts": {"meth_annotate.py"},
        "schemas": {"annotate-result.json"},
    },
}

HAS_SCIPY_STACK = all(
    importlib.util.find_spec(pkg) is not None for pkg in ("numpy", "pandas", "scipy", "matplotlib")
)


def run_json(script: Path, args: list[str], cwd: Path) -> dict:
    proc = subprocess.run(
        [sys.executable, "-B", str(script), *args],
        cwd=str(cwd),
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise AssertionError(
            f"{script.name} failed (rc={proc.returncode}):\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )
    return json.loads(proc.stdout)


class TestMultiOmicsAndMethylationContracts(unittest.TestCase):
    def _assert_four_skill_plugin(
        self,
        plugin_dir: Path,
        plugin_id: str,
        tool_prefix: str,
        agent_rel: str,
        skills_spec: dict[str, dict],
    ) -> None:
        manifest = (plugin_dir / "phi-package.yaml").read_text(encoding="utf-8")
        self.assertIn(f"id: {plugin_id}", manifest)
        self.assertIn("version: 1.0.0", manifest)
        self.assertIn(f"toolPrefix: {tool_prefix}", manifest)

        for req in (
            "icon.svg",
            "README.md",
            "CHANGELOG.md",
            agent_rel,
            "lib/_common.py",
            "environments/pyproject.toml",
            "environments/uv.lock",
        ):
            self.assertTrue((plugin_dir / req).is_file(), f"{plugin_id}: missing {req}")

        py_compile.compile(str(plugin_dir / "lib/_common.py"), doraise=True)

        agent_text = (plugin_dir / agent_rel).read_text(encoding="utf-8")
        self.assertIn("environment: phi:base@1", agent_text)
        for sname in skills_spec:
            self.assertIn(f"skills/{sname}", manifest)
            self.assertIn(f"- {sname}", agent_text)

        actual_skills = {p.name for p in (plugin_dir / "skills").iterdir() if p.is_dir()}
        self.assertEqual(actual_skills, set(skills_spec.keys()))

        for sname, spec in skills_spec.items():
            sdir = plugin_dir / "skills" / sname
            skill_md = sdir / "SKILL.md"
            self.assertTrue(skill_md.is_file(), f"{plugin_id}/{sname}: missing SKILL.md")
            fm_text = skill_md.read_text(encoding="utf-8").split("---", 2)[1]

            if spec["orchestrator"]:
                self.assertFalse((sdir / "scripts").exists(), f"{plugin_id}/{sname}: orchestrator must not have scripts/")
                self.assertFalse((sdir / "tools.yaml").exists(), f"{plugin_id}/{sname}: orchestrator must not have tools.yaml")
                self.assertNotIn("environment:", fm_text, f"{plugin_id}/{sname}: orchestrator must not declare environment")
            else:
                self.assertIn("environment: phi:base@1", fm_text)
                self.assertIn("tools: ./tools.yaml", fm_text)
                tools_yaml = sdir / "tools.yaml"
                self.assertTrue(tools_yaml.is_file(), f"{plugin_id}/{sname}: missing tools.yaml")
                tools_text = tools_yaml.read_text(encoding="utf-8")
                self.assertIn(f"skill: {sname}", tools_text)
                self.assertIn("environment: phi:base@1", tools_text)

                scripts_dir = sdir / "scripts"
                schemas_dir = sdir / "schemas"
                self.assertEqual({p.name for p in scripts_dir.glob("*.py")}, spec["scripts"])
                self.assertEqual({p.name for p in schemas_dir.glob("*.json")}, spec["schemas"])

                for py in scripts_dir.glob("*.py"):
                    py_compile.compile(str(py), doraise=True)
                    self.assertIn(f"./scripts/{py.name}", tools_text)
                for sp in schemas_dir.glob("*.json"):
                    self.assertEqual(json.loads(sp.read_text(encoding="utf-8"))["type"], "object")
                    self.assertIn(f"./schemas/{sp.name}", tools_text)

    def test_multiomics_layout_locks_schemas_and_ast(self):
        self._assert_four_skill_plugin(
            MO_DIR,
            plugin_id="multi-omics",
            tool_prefix="mo",
            agent_rel="agents/MultiOmics.md",
            skills_spec=MO_SKILLS,
        )

    def test_methylation_layout_locks_schemas_and_ast(self):
        self._assert_four_skill_plugin(
            METH_DIR,
            plugin_id="methylation",
            tool_prefix="meth",
            agent_rel="agents/Methylation.md",
            skills_spec=METH_SKILLS,
        )

    def test_strict_json_serialization_and_utf8_encoding(self):
        for plugin_dir in (MO_DIR, METH_DIR):
            common_src = (plugin_dir / "lib/_common.py").read_text(encoding="utf-8")
            self.assertIn("allow_nan=False", common_src, f"{plugin_dir.name}: _common.py must enforce allow_nan=False")
            self.assertIn("_sanitize_json", common_src, f"{plugin_dir.name}: _common.py must sanitize NaN/Inf before JSON dumps")
            for py in plugin_dir.rglob("*.py"):
                src = py.read_text(encoding="utf-8")
                py_compile.compile(str(py), doraise=True)
                for lineno, line in enumerate(src.splitlines(), start=1):
                    if ".to_csv(" in line or ".read_csv(" in line or ".write_text(" in line:
                        self.assertIn(
                            'encoding="utf-8"',
                            line,
                            f"{py.relative_to(ROOT)}:{lineno} missing explicit encoding='utf-8'",
                        )


@unittest.skipUnless(HAS_SCIPY_STACK, "numpy/pandas/scipy/matplotlib required for live E2E")
class TestMultiOmicsAndMethylationE2E(unittest.TestCase):
    def test_multiomics_full_chain(self):
        import numpy as np
        import pandas as pd

        rng = np.random.default_rng(101)
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            n = 24
            samples = [f"S{i:02d}" for i in range(1, n + 1)]
            grp = ["Case"] * 12 + ["Control"] * 12
            age = np.round(rng.normal(55, 8, size=n), 1)
            meta = pd.DataFrame({"sample": samples, "group": grp, "age": age})
            meta_p = tdir / "meta.tsv"
            meta.to_csv(meta_p, sep="\t", index=False)

            # Shared latent factor driving RNA, Protein, and Metabolome
            latent = np.concatenate([np.ones(12), -np.ones(12)]) + rng.normal(0, 0.35, size=n)
            genes = [f"GENE{i:02d}" for i in range(1, 21)]
            rna_mat = pd.DataFrame(
                np.outer(np.linspace(1.2, -1.0, 20), latent) + rng.normal(0, 0.4, size=(20, n)) + 8.0,
                index=genes,
                columns=samples,
            )
            prot_mat = pd.DataFrame(
                np.outer(np.linspace(1.0, -0.8, 20), latent) + rng.normal(0, 0.4, size=(20, n)) + 20.0,
                index=genes,
                columns=samples,
            )
            # Compositional microbiome (sums to 100)
            raw_taxa = np.exp(np.outer(np.linspace(0.9, -0.9, 12), latent) + rng.normal(0, 0.3, size=(12, n)))
            taxa_mat = pd.DataFrame(
                100.0 * raw_taxa / raw_taxa.sum(axis=0, keepdims=True),
                index=[f"Taxon_{i:02d}" for i in range(1, 13)],
                columns=samples,
            )
            rna_p = tdir / "rna.tsv"
            prot_p = tdir / "prot.tsv"
            taxa_p = tdir / "taxa.tsv"
            rna_mat.to_csv(rna_p, sep="\t")
            prot_mat.to_csv(prot_p, sep="\t")
            taxa_mat.to_csv(taxa_p, sep="\t")

            # 1) mo_inspect
            ins = run_json(
                MO_DIR / "skills/multiomics-preprocess/scripts/mo_inspect.py",
                [
                    "--matrices", f"rna={rna_p}",
                    "--matrices", f"protein={prot_p}",
                    "--matrices", f"microbiome={taxa_p}",
                    "--metadata", str(meta_p),
                    "--group_col", "group",
                ],
                cwd=tdir,
            )
            self.assertEqual(ins["n_shared_samples"], n)
            scales = {m["modality"]: m["inferred_scale"] for m in ins["modalities"]}
            self.assertEqual(scales["microbiome"], "relative_compositional")

            # 2) mo_rna_protein (DE 9-quadrant + sample-level correlation)
            rna_de = pd.DataFrame({
                "gene": genes,
                "log2FoldChange": np.concatenate([[2.2, 1.8, 2.0, -2.1], rng.normal(0, 0.3, size=16)]),
                "padj": np.concatenate([[1e-5, 1e-4, 1e-4, 2e-5], np.full(16, 0.5)]),
            })
            prot_de = pd.DataFrame({
                "gene": genes,
                "log2FC": np.concatenate([[1.5, 0.05, -1.2, -1.4], rng.normal(0, 0.2, size=16)]),
                "fdr": np.concatenate([[1e-4, 0.7, 1e-3, 1e-4], np.full(16, 0.6)]),
            })
            rde_p = tdir / "rna_de.tsv"
            pde_p = tdir / "prot_de.tsv"
            rna_de.to_csv(rde_p, sep="\t", index=False)
            prot_de.to_csv(pde_p, sep="\t", index=False)

            rp = run_json(
                MO_DIR / "skills/multiomics-preprocess/scripts/mo_rna_protein.py",
                [
                    "--rna_de", str(rde_p),
                    "--prot_de", str(pde_p),
                    "--rna_matrix", str(rna_p),
                    "--prot_matrix", str(prot_p),
                    "--output_dir", str(tdir / "rp_out"),
                ],
                cwd=tdir,
            )
            q_cnt = rp["de_concordance"]["quadrant_counts"]
            self.assertIn("concordant_up", q_cnt)
            self.assertIn("rna_only_up_buffered", q_cnt)
            self.assertIsNotNone(rp["sample_level_correlation"])
            for art in rp["artifacts"]:
                self.assertTrue(Path(art + ".phi-artifact.json").is_file())

            # 3) mo_pair_assoc (CLR microbiome vs protein with age covariate)
            pa = run_json(
                MO_DIR / "skills/multiomics-integration/scripts/mo_pair_assoc.py",
                [
                    "--matrix_x", str(taxa_p),
                    "--matrix_y", str(prot_p),
                    "--name_x", "Microbiome",
                    "--name_y", "Proteome",
                    "--transform_x", "clr",
                    "--metadata", str(meta_p),
                    "--group_col", "group",
                    "--covariates", "age",
                    "--permutations", "99",
                    "--output_dir", str(tdir / "pa_out"),
                ],
                cwd=tdir,
            )
            self.assertEqual(pa["network"]["method"], "partial_spearman")
            self.assertLess(pa["procrustes"]["pvalue"], 0.05)

            # 4) mo_factor_integration (3 modalities)
            fi = run_json(
                MO_DIR / "skills/multiomics-integration/scripts/mo_factor_integration.py",
                [
                    "--matrices", f"rna={rna_p}",
                    "--matrices", f"protein={prot_p}",
                    "--matrices", f"microbiome={taxa_p}",
                    "--metadata", str(meta_p),
                    "--group_col", "group",
                    "--n_factors", "3",
                    "--output_dir", str(tdir / "fi_out"),
                ],
                cwd=tdir,
            )
            self.assertEqual(fi["n_factors"], 3)
            self.assertEqual(fi["factor_variance_explained"][0]["kind"], "shared_multiomics")

            # 5) mo_subtype (SNF multi-omics molecular subtyping)
            snf = run_json(
                MO_DIR / "skills/multiomics-subtyping/scripts/mo_subtype.py",
                [
                    "--matrices", f"rna={rna_p}",
                    "--matrices", f"protein={prot_p}",
                    "--matrices", f"microbiome={taxa_p}",
                    "--metadata", str(meta_p),
                    "--group_col", "group",
                    "--n_neighbors", "8",
                    "--n_iters", "12",
                    "--output_dir", str(tdir / "snf_out"),
                ],
                cwd=tdir,
            )
            self.assertEqual(snf["tool"], "mo_subtype")
            self.assertEqual(snf["n_shared_samples"], n)
            self.assertEqual(snf["n_modalities"], 3)
            self.assertGreater(snf["silhouette_score"], 0.2)
            self.assertGreater(snf["group_association"]["ari"], 0.75)
            for art in snf["artifacts"]:
                self.assertTrue(Path(art + ".phi-artifact.json").is_file())

    def test_methylation_full_chain(self):
        import pandas as pd

        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            cov_dir = tdir / "bismark"
            cov_dir.mkdir()
            samples = ["Tumor_1", "Tumor_2", "Tumor_3", "Norm_1", "Norm_2", "Norm_3"]
            # 4 adjacent CpGs in TP53 promoter CpG island (hypermethylated in Tumor) + 16 background CpGs
            dmr_pos = [1050, 1120, 1190, 1260]
            bg_pos = [5000 + i * 800 for i in range(16)]

            for s_idx, sname in enumerate(samples):
                is_tumor = sname.startswith("Tumor")
                lines = []
                for p in dmr_pos:
                    m_cnt = (42 + s_idx) if is_tumor else (5 + (s_idx % 2))
                    u_cnt = 50 - m_cnt
                    pct = 100.0 * m_cnt / 50.0
                    lines.append(f"chr17\t{p}\t{p}\t{pct:.1f}\t{m_cnt}\t{u_cnt}")
                for b_i, p in enumerate(bg_pos):
                    m_cnt = 10 + ((b_i + s_idx) % 5)
                    u_cnt = 40 - m_cnt
                    pct = 100.0 * m_cnt / 40.0
                    lines.append(f"chr17\t{p}\t{p}\t{pct:.1f}\t{m_cnt}\t{u_cnt}")
                with gzip.open(cov_dir / f"{sname}.bismark.cov.gz", "wt", encoding="utf-8") as fh:
                    fh.write("\n".join(lines) + "\n")

            meta = pd.DataFrame({
                "sample": samples,
                "condition": ["Tumor", "Tumor", "Tumor", "Normal", "Normal", "Normal"],
                "age": [61, 65, 59, 60, 63, 58],
            })
            meta_p = tdir / "meta.tsv"
            meta.to_csv(meta_p, sep="\t", index=False)

            # 1) meth_inspect on directory
            ins = run_json(
                METH_DIR / "skills/methylation-preprocess/scripts/meth_inspect.py",
                ["--input", str(cov_dir), "--metadata", str(meta_p), "--group_col", "condition"],
                cwd=tdir,
            )
            self.assertEqual(ins["n_samples"], 6)

            # 2) meth_merge
            mrg_dir = tdir / "merged"
            mrg = run_json(
                METH_DIR / "skills/methylation-preprocess/scripts/meth_merge.py",
                ["--inputs", str(cov_dir), "--min_cov", "10", "--output_dir", str(mrg_dir)],
                cwd=tdir,
            )
            self.assertEqual(mrg["n_cpgs_retained"], 20)
            beta_p = mrg["outputs"]["beta_matrix"]

            # 3) meth_qc
            qc = run_json(
                METH_DIR / "skills/methylation-preprocess/scripts/meth_qc.py",
                [
                    "--matrix", beta_p,
                    "--coverage_matrix", mrg["outputs"]["coverage_matrix"],
                    "--metadata", str(meta_p),
                    "--group_col", "condition",
                    "--output_dir", str(tdir / "qc"),
                ],
                cwd=tdir,
            )
            self.assertEqual(qc["input_scale"], "beta")

            # 4) meth_dmr (with age covariate)
            dmr = run_json(
                METH_DIR / "skills/methylation-dmr/scripts/meth_dmr.py",
                [
                    "--matrix", beta_p,
                    "--metadata", str(meta_p),
                    "--group_col", "condition",
                    "--case", "Tumor",
                    "--control", "Normal",
                    "--covariates", "age",
                    "--delta_beta", "0.20",
                    "--min_cpgs", "3",
                    "--output_dir", str(tdir / "dmr"),
                ],
                cwd=tdir,
            )
            self.assertEqual(dmr["dmc_summary"]["n_hyper_dmcs"], 4)
            self.assertEqual(dmr["dmr_summary"]["n_hyper_dmrs"], 1)

            # 5) meth_annotate (GTF + CpG Island BED)
            gtf = tdir / "ref.gtf"
            gtf.write_text(
                'chr17\tENSEMBL\tgene\t1200\t8000\t.\t+\t.\tgene_id "ENSG1"; gene_name "TP53";\n'
                'chr17\tENSEMBL\tgene\t9000\t15000\t.\t+\t.\tgene_id "ENSG2"; gene_name "WRAP53";\n',
                encoding="utf-8",
            )
            cgi = tdir / "cgi.bed"
            cgi.write_text("chr17\t900\t1500\tCGI_1\n", encoding="utf-8")

            ann = run_json(
                METH_DIR / "skills/methylation-annotation/scripts/meth_annotate.py",
                [
                    "--input", dmr["outputs"]["dmr_table"],
                    "--gtf", str(gtf),
                    "--cpg_islands", str(cgi),
                    "--output_dir", str(tdir / "annot"),
                ],
                cwd=tdir,
            )
            self.assertEqual(ann["genomic_feature_counts"].get("Promoter"), 1)
            self.assertEqual(ann["cpg_island_context_counts"].get("Island"), 1)

    def test_methylation_adversarial_zero_var_dmc_bedgraph_and_chrom_isolation(self):
        import numpy as np
        import pandas as pd

        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            bg_dir = tdir / "bedgraph"
            bg_dir.mkdir()
            samples = ["Case_1", "Case_2", "Case_3", "Ctrl_1", "Ctrl_2", "Ctrl_3"]
            for s_idx, sname in enumerate(samples):
                is_case = sname.startswith("Case")
                lines = [
                    "track type=bedGraph",
                    # 0-based half-open 1-bp bedGraph -> 1-based pos 100
                    f"chr1\t99\t100\t{100.0 if is_case else 0.0}\t{20 if is_case else 0}\t{0 if is_case else 20}",
                    # 0-based half-open 2-bp merged CpG -> 1-based pos 200
                    f"chr1\t199\t201\t{100.0 if is_case else 0.0}\t{20 if is_case else 0}\t{0 if is_case else 20}",
                    # Zero-coverage and negative-count malformed lines (must be skipped)
                    "chr1\t299\t300\t0.0\t0\t0",
                    "chr1\t399\t400\t50.0\t-5\t10",
                ]
                # Duplicate line within sample 0 ONLY for chr9:500 (must NOT pass min_samples_frac=0.7)
                if s_idx == 0:
                    lines.extend([
                        "chr9\t499\t500\t50.0\t10\t10",
                        "chr9\t499\t500\t50.0\t10\t10",
                        "chr9\t499\t500\t50.0\t10\t10",
                        "chr9\t499\t500\t50.0\t10\t10",
                        "chr9\t499\t500\t50.0\t10\t10",
                    ])
                # 2 CpGs on chr1 and 2 CpGs on chr2 with overlapping coordinates (must NEVER merge across chroms)
                for p0 in (999, 1049):
                    m = 45 if is_case else 5
                    lines.append(f"chr1\t{p0}\t{p0 + 1}\t{100.0 * m / 50:.1f}\t{m}\t{50 - m}")
                for p0 in (1099, 1149):
                    m = 45 if is_case else 5
                    lines.append(f"chr2\t{p0}\t{p0 + 1}\t{100.0 * m / 50:.1f}\t{m}\t{50 - m}")
                # 12 noisy background CpGs for empirical-Bayes prior estimation
                for b_i in range(12):
                    m = 15 + ((b_i * 3 + s_idx * 2) % 7)
                    lines.append(f"chr3\t{5000 + b_i * 1000}\t{5001 + b_i * 1000}\t{100.0 * m / 40:.1f}\t{m}\t{40 - m}")
                (bg_dir / f"{sname}.bedGraph").write_text("\n".join(lines) + "\n", encoding="utf-8")

            mrg = run_json(
                METH_DIR / "skills/methylation-preprocess/scripts/meth_merge.py",
                ["--inputs", str(bg_dir), "--min_cov", "10", "--min_samples_frac", "0.7", "--output_dir", str(tdir / "mrg")],
                cwd=tdir,
            )
            beta_df = pd.read_csv(mrg["outputs"]["beta_matrix"], sep="\t", index_col=0, encoding="utf-8")
            # Duplicate-in-one-sample chr9:500 must NOT be retained; 1-bp and 2-bp bedGraph coords must be 1-based
            self.assertNotIn("chr9:500", beta_df.index)
            self.assertIn("chr1:100", beta_df.index)
            self.assertIn("chr1:200", beta_df.index)

            # Metadata with an NA in numeric covariate 'age'
            meta = pd.DataFrame({
                "sample": samples,
                "condition": ["Case", "Case", "Case", "Ctrl", "Ctrl", "Ctrl"],
                "age": [60, np.nan, 64, 58, 62, 59],
                "collinear": ["A", "A", "A", "B", "B", "B"],
            })
            meta_p = tdir / "meta.tsv"
            meta.to_csv(meta_p, sep="\t", index=False)

            # Zero-variance perfect DMCs (chr1:100, chr1:200) MUST NOT be dropped as NaN; chr1/chr2 must NOT merge
            dmr = run_json(
                METH_DIR / "skills/methylation-dmr/scripts/meth_dmr.py",
                [
                    "--matrix", mrg["outputs"]["beta_matrix"],
                    "--metadata", str(meta_p),
                    "--group_col", "condition",
                    "--case", "Case",
                    "--control", "Ctrl",
                    "--covariates", "age",
                    "--delta_beta", "0.20",
                    "--min_cpgs", "3",
                    "--max_dist", "500",
                    "--output_dir", str(tdir / "dmr"),
                ],
                cwd=tdir,
            )
            dmc_df = pd.read_csv(dmr["outputs"]["dmc_table"], sep="\t", encoding="utf-8").set_index("cpg_id")
            self.assertIn("chr1:100", dmc_df.index)
            self.assertEqual(dmc_df.loc["chr1:100", "status"], "hyper")
            self.assertEqual(dmr["dmr_summary"]["n_candidate_dmrs"], 0)  # 2 on chr1 + 2 on chr2 never merge to 4!

            # Collinear covariate must fail cleanly with JSON error
            proc = subprocess.run(
                [
                    sys.executable, "-B",
                    str(METH_DIR / "skills/methylation-dmr/scripts/meth_dmr.py"),
                    "--matrix", mrg["outputs"]["beta_matrix"],
                    "--metadata", str(meta_p),
                    "--group_col", "condition",
                    "--case", "Case",
                    "--control", "Ctrl",
                    "--covariates", "collinear",
                    "--output_dir", str(tdir / "dmr_bad"),
                ],
                cwd=str(tdir),
                capture_output=True,
                text=True,
                check=False,
            )
            self.assertNotEqual(proc.returncode, 0)
            self.assertIn("rank-deficient", json.loads(proc.stdout)["error"])

    def test_methylation_adversarial_annotation_strand_prefix_and_tiebreak(self):
        import pandas as pd

        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            # Minus-strand gene G_MINUS (start=1000, end=5000 => TSS=5000; promoter is [4500, 7000])
            # Bidirectional pair: G_FAR (+, TSS=10000) and G_NEAR (-, TSS=10400)
            gtf = tdir / "ref.gtf"
            gtf.write_text(
                'chr17\tENSEMBL\tgene\t1000\t5000\t.\t-\t.\tgene_id "G1"; gene_name "G_MINUS";\n'
                'chr17\tENSEMBL\tgene\t10000\t12000\t.\t+\t.\tgene_id "G2"; gene_name "G_FAR";\n'
                'chr17\tENSEMBL\tgene\t8000\t10400\t.\t-\t.\tgene_id "G3"; gene_name "G_NEAR";\n',
                encoding="utf-8",
            )
            cgi = tdir / "cgi.bed"
            cgi.write_text("chr17\t5900\t6500\tCGI_1\n", encoding="utf-8")

            # Use bare '17' (prefix mismatch with 'chr17' in both GTF & CGI!)
            dmrs = pd.DataFrame({
                "dmr_id": ["D1", "D2", "D3"],
                "chrom": ["17", "17", "17"],
                # D1: [5600, 6000] is upstream of G_MINUS TSS=5000 (minus strand => Promoter!) and overlaps CGI [5900, 6500] edge => Island!
                # D2: [10350, 10360] overlaps both G_FAR (dist 355) and G_NEAR (dist 45) promoters => must pick G_NEAR!
                # D3: [500, 600] is downstream of G_MINUS end=1000 (minus strand 3' end) => Downstream!
                "start": [5600, 10350, 500],
                "end": [6000, 10360, 600],
                "significant": ["True", "False", "False"],
            })
            dmr_p = tdir / "dmrs.tsv"
            dmrs.to_csv(dmr_p, sep="\t", index=False)

            ann = run_json(
                METH_DIR / "skills/methylation-annotation/scripts/meth_annotate.py",
                [
                    "--input", str(dmr_p),
                    "--gtf", str(gtf),
                    "--cpg_islands", str(cgi),
                    "--output_dir", str(tdir / "ann"),
                ],
                cwd=tdir,
            )
            ann_df = pd.read_csv(ann["outputs"]["annotated_table"], sep="\t", encoding="utf-8").set_index("dmr_id")
            self.assertEqual(ann_df.loc["D1", "genomic_feature"], "Promoter")
            self.assertEqual(ann_df.loc["D1", "nearest_gene"], "G_MINUS")
            self.assertEqual(ann_df.loc["D1", "cpg_island_context"], "Island")
            self.assertEqual(ann_df.loc["D2", "genomic_feature"], "Promoter")
            self.assertEqual(ann_df.loc["D2", "nearest_gene"], "G_NEAR")
            self.assertEqual(ann_df.loc["D3", "genomic_feature"], "Downstream")

    def test_multiomics_adversarial_edge_cases(self):
        import numpy as np
        import pandas as pd

        rng = np.random.default_rng(77)
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            # 1) mo_rna_protein with Inf log2FC, NaN gene symbol, and constant protein log2FC -> strict JSON (no NaN)
            rna_de = pd.DataFrame({
                "gene": ["G1", "G2", "G3", "G4", "G5", "G6", np.nan],
                "log2FC": [2.0, -2.0, 1.5, -1.5, 0.2, np.inf, 3.0],
                "padj": [1e-4, 1e-4, 1e-3, 1e-3, 0.5, 1e-5, 1e-4],
            })
            prot_de = pd.DataFrame({
                "gene": ["G1", "G2", "G3", "G4", "G5", "G6", np.nan],
                "log2FC": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
                "fdr": [0.5, 0.5, 0.5, 0.5, 0.5, 0.5, 0.5],
            })
            r_p = tdir / "r_de.tsv"
            p_p = tdir / "p_de.tsv"
            rna_de.to_csv(r_p, sep="\t", index=False)
            prot_de.to_csv(p_p, sep="\t", index=False)
            rp = run_json(
                MO_DIR / "skills/multiomics-preprocess/scripts/mo_rna_protein.py",
                ["--rna_de", str(r_p), "--prot_de", str(p_p), "--output_dir", str(tdir / "rp_adv")],
                cwd=tdir,
            )
            self.assertEqual(rp["de_concordance"]["n_shared_genes"], 5)
            self.assertIsNone(rp["de_concordance"]["spearman_r"])

            # 2) mo_factor_integration with total features (4) < n_factors (5) and collinear feature
            samples = [f"S{i:02d}" for i in range(1, 13)]
            sig = np.concatenate([np.ones(6), -np.ones(6)])
            b1 = pd.DataFrame(np.vstack([sig, sig]), index=["F1", "F2"], columns=samples)
            b2 = pd.DataFrame(np.vstack([sig + rng.normal(0, 0.1, 12), -sig + rng.normal(0, 0.1, 12)]), index=["P1", "P2"], columns=samples)
            meta = pd.DataFrame({"sample": samples, "group": ["A"] * 6 + ["B"] * 6, "age": [40, np.nan, 45, 50, 55, 60, 42, 48, 52, 58, 62, 66]})
            b1_p, b2_p, m_p = tdir / "b1.tsv", tdir / "b2.tsv", tdir / "m.tsv"
            b1.to_csv(b1_p, sep="\t")
            b2.to_csv(b2_p, sep="\t")
            meta.to_csv(m_p, sep="\t", index=False)
            fi = run_json(
                MO_DIR / "skills/multiomics-integration/scripts/mo_factor_integration.py",
                [
                    "--matrices", f"b1={b1_p}", "--matrices", f"b2={b2_p}",
                    "--metadata", str(m_p), "--group_col", "group",
                    "--n_factors", "5", "--output_dir", str(tdir / "fi_adv"),
                ],
                cwd=tdir,
            )
            self.assertLessEqual(fi["n_factors"], 4)

            # 3) mo_pair_assoc with NA in numeric covariate 'age'
            pa = run_json(
                MO_DIR / "skills/multiomics-integration/scripts/mo_pair_assoc.py",
                [
                    "--matrix_x", str(b1_p), "--matrix_y", str(b2_p),
                    "--metadata", str(m_p), "--covariates", "age",
                    "--permutations", "19", "--output_dir", str(tdir / "pa_adv"),
                ],
                cwd=tdir,
            )
            self.assertEqual(pa["network"]["method"], "partial_spearman")
            self.assertTrue(any("imputed" in w for w in pa["warnings"]))

            # 4) mo_subtype high-dimensional (p=250) affinity kernel scale invariance + k guard on N=6
            n_hd = 20
            s_hd = [f"H{i:02d}" for i in range(1, n_hd + 1)]
            z_hd = np.concatenate([np.ones(10), -np.ones(10)])
            m1_hd = pd.DataFrame(np.outer(rng.normal(0.8, 0.2, 250), z_hd) + rng.normal(0, 0.5, (250, n_hd)), index=[f"G{i}" for i in range(250)], columns=s_hd)
            m2_hd = pd.DataFrame(np.outer(rng.normal(0.8, 0.2, 250), z_hd) + rng.normal(0, 0.5, (250, n_hd)), index=[f"P{i}" for i in range(250)], columns=s_hd)
            meta_hd = pd.DataFrame({"sample": s_hd, "group": ["G1"] * 10 + ["G2"] * 10})
            m1_p, m2_p, mh_p = tdir / "m1_hd.tsv", tdir / "m2_hd.tsv", tdir / "mh.tsv"
            m1_hd.to_csv(m1_p, sep="\t")
            m2_hd.to_csv(m2_p, sep="\t")
            meta_hd.to_csv(mh_p, sep="\t", index=False)
            snf_hd = run_json(
                MO_DIR / "skills/multiomics-subtyping/scripts/mo_subtype.py",
                [
                    "--matrices", f"m1={m1_p}", "--matrices", f"m2={m2_p}",
                    "--metadata", str(mh_p), "--group_col", "group",
                    "--k_clusters", "2", "--n_neighbors", "8", "--n_iters", "10",
                    "--output_dir", str(tdir / "snf_hd"),
                ],
                cwd=tdir,
            )
            self.assertGreater(snf_hd["group_association"]["ari"], 0.75)
            self.assertGreater(snf_hd["silhouette_score"], 0.2)


if __name__ == "__main__":
    unittest.main()
