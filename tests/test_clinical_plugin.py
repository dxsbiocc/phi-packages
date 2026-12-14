#!/usr/bin/env python3
"""Contract, layout, AST, schema, and end-to-end tests for the unified clinical plugin (0.2.0)."""

from __future__ import annotations

import ast
import importlib.util
import json
import math
import py_compile
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PLUGIN_DIR = ROOT / "resources/plugins/clinical"
SURV_DIR = PLUGIN_DIR / "skills/clinical-cohort-survival"
PRED_DIR = PLUGIN_DIR / "skills/clinical-prediction-validation"

def _find_script(script_name: str) -> Path:
    hits = list((PLUGIN_DIR / "skills").glob(f"*/scripts/{script_name}"))
    assert len(hits) == 1, f"Expected 1 match for {script_name}, got {hits}"
    return hits[0]


def _find_schema(schema_name: str) -> Path:
    hits = list((PLUGIN_DIR / "skills").glob(f"*/schemas/{schema_name}"))
    assert len(hits) == 1, f"Expected 1 match for {schema_name}, got {hits}"
    return hits[0]


HAS_SCIPY_STACK = all(
    importlib.util.find_spec(pkg) is not None
    for pkg in ("numpy", "pandas", "scipy", "sklearn", "matplotlib")
)
HAS_JSONSCHEMA = importlib.util.find_spec("jsonschema") is not None


def run_tool(skill_dir: Path, script_name: str, args: list[str], cwd: Path) -> dict:
    script = _find_script(script_name)
    proc = subprocess.run(
        [sys.executable, "-B", str(script), *args],
        cwd=str(cwd),
        capture_output=True,
        text=True,
        check=False,
    )
    if proc.returncode != 0:
        raise AssertionError(
            f"{script_name} failed (rc={proc.returncode}):\nSTDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
        )
    try:
        return json.loads(proc.stdout)
    except json.JSONDecodeError as exc:
        raise AssertionError(f"{script_name} did not emit single valid JSON: {exc}\nSTDOUT:\n{proc.stdout}") from exc


def validate_output_schema(payload: dict, schema_path: Path) -> None:
    schema = json.loads(schema_path.read_text(encoding="utf-8"))
    if HAS_JSONSCHEMA:
        import jsonschema
        jsonschema.validate(instance=payload, schema=schema)
    for req in schema.get("required", []):
        if req not in payload:
            raise AssertionError(f"missing required key '{req}' for schema {schema_path.name}")
    props = schema.get("properties", {})
    type_map = {
        "string": str,
        "integer": int,
        "number": (int, float),
        "boolean": bool,
        "array": list,
        "object": dict,
        "null": type(None),
    }
    for key, val in payload.items():
        if key not in props:
            continue
        spec = props[key]
        t_decl = spec.get("type")
        if t_decl:
            allowed = t_decl if isinstance(t_decl, list) else [t_decl]
            allowed_types = tuple(type_map[t] for t in allowed)
            if not isinstance(val, allowed_types) or (isinstance(val, bool) and "boolean" not in allowed):
                raise AssertionError(f"{schema_path.name}: key '{key}' got {type(val).__name__}, expected {allowed}")
        if "enum" in spec and val not in spec["enum"]:
            raise AssertionError(f"{schema_path.name}: key '{key}'={val!r} not in enum {spec['enum']}")


def assert_artifacts_valid(testcase: unittest.TestCase, payload: dict, expected_skill: str) -> None:
    testcase.assertGreater(len(payload["artifacts"]), 0)
    for art in payload["artifacts"]:
        art_p = Path(art)
        sidecar_p = Path(art + ".phi-artifact.json")
        testcase.assertTrue(art_p.is_file(), f"missing artifact file: {art}")
        testcase.assertTrue(sidecar_p.is_file(), f"missing artifact sidecar: {sidecar_p}")
        desc = json.loads(sidecar_p.read_text(encoding="utf-8"))
        testcase.assertEqual(desc["contractVersion"], "1.0.0")
        testcase.assertEqual(desc["provenance"]["skill"], expected_skill)


class TestClinicalPluginContract(unittest.TestCase):
    def test_plugin_layout_locks_schemas_and_ast(self) -> None:
        manifest = (PLUGIN_DIR / "phi-package.yaml").read_text(encoding="utf-8")
        self.assertIn("schemaVersion: 1", manifest)
        self.assertIn("id: clinical", manifest)
        self.assertIn("type: plugin", manifest)
        self.assertIn("version: 1.0.0", manifest)
        self.assertIn("toolPrefix: clin", manifest)
        self.assertIn("- agents/Clinical.md", manifest)
        for sname in ['clinical-workflow', 'clinical-cohort-survival', 'clinical-prediction-validation', 'clinical-causal-evidence']:
            self.assertIn(f"- skills/{sname}", manifest)

        for req in ("icon.svg", "README.md", "CHANGELOG.md", "agents/Clinical.md", "environments/pyproject.toml", "environments/uv.lock"):
            self.assertTrue((PLUGIN_DIR / req).is_file(), f"missing {req}")
        for reserved in ("mcp", "wrappers", "orchestrator"):
            self.assertFalse((PLUGIN_DIR / reserved).exists(), f"reserved dir {reserved} exists")

        agent_txt = (PLUGIN_DIR / "agents/Clinical.md").read_text(encoding="utf-8")
        agent_fm = agent_txt[4 : agent_txt.index("\n---\n", 4)]
        for sname in ['clinical-workflow', 'clinical-cohort-survival', 'clinical-prediction-validation', 'clinical-causal-evidence']:
            self.assertIn(f"- {sname}", agent_fm)

        for cf in ['_common.py', '_pred_common.py']:
            cpath = PLUGIN_DIR / "lib" / cf
            self.assertTrue(cpath.is_file(), f"missing lib/{cf}")
            with tempfile.TemporaryDirectory() as pyc_tmp:
                py_compile.compile(str(cpath), cfile=str(Path(pyc_tmp) / f"{cpath.stem}.pyc"), doraise=True)

        # Router skill checks
        rdir = PLUGIN_DIR / "skills" / "clinical-workflow"
        rtext = (rdir / "SKILL.md").read_text(encoding="utf-8")
        rfm = rtext[4 : rtext.index("\n---\n", 4)]
        self.assertIn("name: clinical-workflow", rfm)
        self.assertIn("- Clinical", rfm)
        self.assertNotIn("environment:", rfm)
        self.assertFalse((rdir / "scripts").exists())
        self.assertTrue((rdir / "references" / "analysis-playbook.md").is_file())

        # Sub-skills checks
        found_tools: list[str] = []
        for sname in ['clinical-cohort-survival', 'clinical-prediction-validation', 'clinical-causal-evidence']:
            sdir = PLUGIN_DIR / "skills" / sname
            stext = (sdir / "SKILL.md").read_text(encoding="utf-8")
            sfm = stext[4 : stext.index("\n---\n", 4)]
            self.assertIn(f"name: {sname}", sfm)
            self.assertIn("environment: phi:base@1", sfm)
            self.assertIn("tools: ./tools.yaml", sfm)
            self.assertIn("- Clinical", sfm)

            ty = (sdir / "tools.yaml").read_text(encoding="utf-8")
            self.assertIn(f"skill: {sname}", ty)
            names = re.findall(r"^  - name:\s+(\S+)", ty, re.M)
            scripts = re.findall(r"^    script:\s+(\S+)", ty, re.M)
            outs = re.findall(r"^    output:\s+(\S+)", ty, re.M)
            self.assertEqual(len(names), len(scripts))
            self.assertEqual(len(names), len(outs))
            found_tools.extend(names)
            with tempfile.TemporaryDirectory() as pyc_tmp:
                for rel in scripts:
                    py = sdir / rel
                    self.assertTrue(py.is_file(), f"missing script {py}")
                    src = py.read_text(encoding="utf-8")
                    ast.parse(src, filename=str(py))
                    py_compile.compile(str(py), cfile=str(Path(pyc_tmp) / f"{py.stem}.pyc"), doraise=True)
            for rel in outs:
                sf = sdir / rel
                self.assertTrue(sf.is_file(), f"missing schema {sf}")
                json.loads(sf.read_text(encoding="utf-8"))

        self.assertEqual(sorted(found_tools), sorted(['deidentify', 'inspect', 'table1', 'km', 'cox', 'competing_risk', 'time_roc', 'diagnostic_roc', 'calibration_dca', 'nomogram', 'rcs', 'psm_iptw', 'subgroup_interaction', 'meta', 'sample_size']))
        self.assertEqual(list(PLUGIN_DIR.rglob("__pycache__")), [])

@unittest.skipUnless(HAS_SCIPY_STACK, "numpy/pandas/scipy/sklearn/matplotlib required for live E2E")
class TestClinicalWorkflowsE2E(unittest.TestCase):
    def test_survival_and_competing_risk_tools(self):
        import numpy as np
        import pandas as pd

        rng = np.random.default_rng(2026)
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            n = 100
            samples = [f"PT_{i:03d}" for i in range(1, n + 1)]
            arm = np.array(["Experimental"] * 50 + ["Control"] * 50)
            age = np.round(rng.normal(62.0, 9.0, size=n), 1)
            stage = rng.choice(["Stage_I_II", "Stage_III_IV"], size=n, p=[0.55, 0.45])
            gene_a = np.round(rng.normal(0.0, 1.0, size=n) + np.where(arm == "Control", 0.8, -0.4), 3)
            gene_b = np.round(rng.normal(0.0, 1.0, size=n), 3)

            linpred = (
                0.75 * (arm == "Control").astype(float)
                + 0.65 * (stage == "Stage_III_IV").astype(float)
                + 0.80 * gene_a
                + 0.02 * (age - 60.0)
            )
            true_t = rng.exponential(scale=36.0 * np.exp(-linpred))
            cens_t = rng.uniform(12.0, 72.0, size=n)
            obs_t = np.round(np.maximum(0.5, np.minimum(true_t, cens_t)), 2)
            event_num = (true_t <= cens_t).astype(int)
            os_status = np.where(event_num == 1, "1:DECEASED", "0:LIVING")

            clin_df = pd.DataFrame(
                {
                    "patient_id": samples,
                    "os_months": obs_t,
                    "os_status": os_status,
                    "arm": arm,
                    "age": age,
                    "stage": stage,
                }
            )
            clin_path = tdir / "clinical.tsv"
            clin_df.to_csv(clin_path, sep="\t", index=False)

            mat_df = pd.DataFrame([gene_a, gene_b], index=["GENE_A", "GENE_B"], columns=samples)
            mat_df.index.name = "gene_symbol"
            mat_path = tdir / "expr.tsv"
            mat_df.to_csv(mat_path, sep="\t")

            # 1) clin_inspect
            ins = run_tool(
                SURV_DIR,
                "clin_inspect.py",
                ["--clinical", str(clin_path), "--time_col", "os_months", "--event_col", "os_status", "--matrix", str(mat_path)],
                cwd=tdir,
            )
            validate_output_schema(ins, _find_schema("inspect-result.json"))
            self.assertEqual(ins["n_valid_survival"], n)
            self.assertEqual(ins["inferred_time_unit"], "months")

            # 2) clin_table1
            t1 = run_tool(
                SURV_DIR,
                "clin_table1.py",
                ["--clinical", str(clin_path), "--group_col", "arm", "--variables", "age", "--variables", "stage", "--output_dir", str(tdir / "t1")],
                cwd=tdir,
            )
            validate_output_schema(t1, _find_schema("table1-result.json"))
            assert_artifacts_valid(self, t1, "clinical-workflow")

            # 3) clin_km
            km = run_tool(
                SURV_DIR,
                "clin_km.py",
                [
                    "--clinical", str(clin_path), "--time_col", "os_months", "--event_col", "os_status",
                    "--biomarker_col", "GENE_A", "--matrix", str(mat_path),
                    "--landmarks", "12", "--landmarks", "36", "--output_dir", str(tdir / "km"),
                ],
                cwd=tdir,
            )
            validate_output_schema(km, _find_schema("km-result.json"))
            assert_artifacts_valid(self, km, "clinical-workflow")
            self.assertLess(km["logrank_pvalue"], 0.05)

            # 4) clin_cox
            cox = run_tool(
                SURV_DIR,
                "clin_cox.py",
                [
                    "--clinical", str(clin_path), "--time_col", "os_months", "--event_col", "os_status",
                    "--covariates", "arm", "--covariates", "stage", "--covariates", "GENE_A",
                    "--matrix", str(mat_path), "--standardize_continuous", "--output_dir", str(tdir / "cox"),
                ],
                cwd=tdir,
            )
            validate_output_schema(cox, _find_schema("cox-result.json"))
            assert_artifacts_valid(self, cox, "clinical-workflow")
            self.assertGreater(cox["multivariable"]["c_index"], 0.65)

            # 5) clin_time_roc
            troc = run_tool(
                SURV_DIR,
                "clin_time_roc.py",
                [
                    "--clinical", str(clin_path), "--time_col", "os_months", "--event_col", "os_status",
                    "--feature_cols", "age", "--feature_cols", "GENE_A", "--feature_cols", "GENE_B",
                    "--matrix", str(mat_path), "--landmarks", "12", "--landmarks", "24", "--landmarks", "36",
                    "--output_dir", str(tdir / "troc"),
                ],
                cwd=tdir,
            )
            validate_output_schema(troc, _find_schema("time-roc-result.json"))
            assert_artifacts_valid(self, troc, "clinical-workflow")
            self.assertGreater(troc["c_index"], 0.60)

            # 6) clin_competing_risk
            n_cr = 160
            grp_cr = np.array(["HighRisk"] * 80 + ["LowRisk"] * 80)
            age_cr = np.round(rng.normal(64.0, 8.0, size=n_cr), 1)
            # Cause 1 (primary) hazard higher in HighRisk; Cause 2 (competing) substantial in both
            t1_lat = rng.exponential(scale=np.where(grp_cr == "HighRisk", 18.0, 55.0))
            t2_lat = rng.exponential(scale=30.0, size=n_cr)
            c_lat = rng.uniform(24.0, 60.0, size=n_cr)
            obs_cr = np.round(np.maximum(0.2, np.minimum(np.minimum(t1_lat, t2_lat), c_lat)), 2)
            st_cr = np.where((t1_lat <= t2_lat) & (t1_lat <= c_lat), 1, np.where((t2_lat <= t1_lat) & (t2_lat <= c_lat), 2, 0))
            cr_df = pd.DataFrame({"id": [f"CR_{i}" for i in range(n_cr)], "time": obs_cr, "status": st_cr, "risk_group": grp_cr, "age": age_cr})
            cr_path = tdir / "competing.tsv"
            cr_df.to_csv(cr_path, sep="\t", index=False)

            cr = run_tool(
                SURV_DIR,
                "clin_competing_risk.py",
                [
                    "--clinical", str(cr_path), "--time_col", "time", "--status_col", "status",
                    "--primary_code", "1", "--group_col", "risk_group",
                    "--covariates", "risk_group", "--covariates", "age",
                    "--landmarks", "12", "--landmarks", "24", "--output_dir", str(tdir / "cr"),
                ],
                cwd=tdir,
            )
            validate_output_schema(cr, _find_schema("competing-risk-result.json"))
            assert_artifacts_valid(self, cr, "clinical-workflow")
            self.assertGreater(cr["n_competing_events"], 15)
            self.assertLessEqual(cr["overall_cif"]["final_cif_primary"] + cr["overall_cif"]["final_cif_competing"], 1.0001)
            self.assertGreater(cr["naive_1_minus_km_overestimation"]["final_overestimation"], 0.02)
            self.assertLess(cr["grays_test"]["pvalue"], 0.05)
            self.assertIsNotNone(cr["fine_gray_model"])
            self.assertGreater(len(cr["landmark_cif"]), 0)

    def test_prediction_causal_and_meta_tools(self):
        import numpy as np
        import pandas as pd

        rng = np.random.default_rng(777)
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)

            # 7) clin_diagnostic_roc
            n_d = 180
            y_d = np.array([1] * 70 + [0] * 110)
            strong = rng.normal(loc=np.where(y_d == 1, 1.8, 0.0), scale=1.0)
            weak = rng.normal(loc=np.where(y_d == 1, 0.3, 0.0), scale=1.0)
            inverse = rng.normal(loc=np.where(y_d == 1, -1.5, 0.0), scale=1.0)
            roc_df = pd.DataFrame({"y": y_d, "strong_score": strong, "weak_score": weak, "protective_marker": inverse})
            roc_path = tdir / "diag.tsv"
            roc_df.to_csv(roc_path, sep="\t", index=False)

            droc = run_tool(
                PLUGIN_DIR / "skills/clinical-prediction-validation",
                "clin_diagnostic_roc.py",
                [
                    "--clinical", str(roc_path), "--outcome_col", "y",
                    "--predictors", "strong_score", "--predictors", "weak_score", "--predictors", "protective_marker",
                    "--n_bootstrap", "100", "--output_dir", str(tdir / "droc"),
                ],
                cwd=tdir,
            )
            validate_output_schema(droc, _find_schema("diagnostic-roc-result.json"))
            assert_artifacts_valid(self, droc, "clinical-workflow")
            pmap = {p["predictor"]: p for p in droc["predictors"]}
            self.assertGreater(pmap["strong_score"]["auc"], 0.85)
            self.assertLess(pmap["weak_score"]["auc"], 0.70)
            self.assertTrue(pmap["protective_marker"]["direction_inverted"])
            self.assertGreater(pmap["protective_marker"]["auc"], 0.80)
            dl_map = {d["comparator"]: d for d in droc["delong_comparisons"]}
            self.assertLess(dl_map["weak_score"]["pvalue"], 0.01)
            self.assertLess(dl_map["weak_score"]["delta_auc"], -0.15)

            # 8) clin_calibration_dca (precomputed calibrated probs + OOF CV features)
            n_c = 250
            x1 = rng.normal(0.0, 1.0, size=n_c)
            x2 = rng.normal(0.0, 1.0, size=n_c)
            lin_c = -0.3 + 1.4 * x1 - 0.9 * x2
            p_true = 1.0 / (1.0 + np.exp(-lin_c))
            y_c = rng.binomial(1, p_true)
            cal_df = pd.DataFrame({"y": y_c, "prob_cal": np.round(p_true, 6), "x1": x1, "x2": x2})
            cal_path = tdir / "cal.tsv"
            cal_df.to_csv(cal_path, sep="\t", index=False)

            cal_res = run_tool(
                PRED_DIR,
                "clin_calibration_dca.py",
                ["--clinical", str(cal_path), "--outcome_col", "y", "--prob_col", "prob_cal", "--output_dir", str(tdir / "cal_prob")],
                cwd=tdir,
            )
            validate_output_schema(cal_res, _find_schema("calibration-dca-result.json"))
            assert_artifacts_valid(self, cal_res, "clinical-workflow")
            self.assertGreater(cal_res["calibration"]["calibration_slope"], 0.70)
            self.assertLess(cal_res["calibration"]["calibration_slope"], 1.40)
            self.assertLess(abs(cal_res["calibration"]["citl"]), 0.40)
            self.assertGreater(cal_res["calibration"]["scaled_brier_ipa"], 0.15)
            self.assertIsNotNone(cal_res["dca"]["useful_threshold_range"])
            self.assertGreater(cal_res["dca"]["max_net_benefit"], 0.05)

            cal_oof = run_tool(
                PRED_DIR,
                "clin_calibration_dca.py",
                ["--clinical", str(cal_path), "--outcome_col", "y", "--features", "x1", "--features", "x2", "--output_dir", str(tdir / "cal_oof")],
                cwd=tdir,
            )
            validate_output_schema(cal_oof, _find_schema("calibration-dca-result.json"))
            self.assertEqual(cal_oof["evaluation_mode"], "oof_cv_logistic")

            # 9) clin_psm_iptw (confounded observational cohort, true ATE = +2.0)
            n_p = 240
            age_p = rng.normal(60.0, 10.0, size=n_p)
            sev_p = rng.normal(0.0, 1.0, size=n_p)
            sex_p = rng.choice(["F", "M"], size=n_p)
            logit_t = -0.3 + 0.04 * (age_p - 60.0) + 0.85 * sev_p + 0.3 * (sex_p == "M").astype(float)
            treat_p = rng.binomial(1, 1.0 / (1.0 + np.exp(-logit_t)))
            # True treatment effect = +2.0, while severity negatively impacts outcome (-3.0*sev) so unadjusted is biased down!
            y_p = 10.0 + 2.0 * treat_p - 3.0 * sev_p - 0.08 * (age_p - 60.0) + rng.normal(0.0, 1.0, size=n_p)
            psm_df = pd.DataFrame({"id": [f"P{i}" for i in range(n_p)], "treat": treat_p, "age": age_p, "severity": sev_p, "sex": sex_p, "score": y_p})
            psm_path = tdir / "psm.tsv"
            psm_df.to_csv(psm_path, sep="\t", index=False)

            psm_res = run_tool(
                PRED_DIR,
                "clin_psm_iptw.py",
                [
                    "--clinical", str(psm_path), "--treatment_col", "treat",
                    "--covariates", "age", "--covariates", "severity", "--covariates", "sex",
                    "--outcome_col", "score", "--method", "both", "--caliper_sd", "0.25",
                    "--output_dir", str(tdir / "psm"),
                ],
                cwd=tdir,
            )
            validate_output_schema(psm_res, _find_schema("psm-iptw-result.json"))
            assert_artifacts_valid(self, psm_res, "clinical-workflow")
            sev_bal = [b for b in psm_res["covariate_balance"] if b["covariate"] == "severity"][0]
            self.assertGreater(sev_bal["abs_smd_unadjusted"], 0.40)
            self.assertLess(sev_bal["abs_smd_psm"], 0.15)
            self.assertLess(sev_bal["abs_smd_iptw"], 0.15)
            iptw_est = psm_res["treatment_effects"]["iptw"]["estimate"]
            self.assertAlmostEqual(iptw_est, 2.0, delta=0.6)

            # 10) clin_rcs (U-shaped nonlinear vs linear exposure)
            n_r = 220
            x_r = rng.uniform(0.0, 10.0, size=n_r)
            adj_r = rng.normal(0.0, 1.0, size=n_r)
            y_quad = 0.7 * ((x_r - 5.0) ** 2) + 0.5 * adj_r + rng.normal(0.0, 1.5, size=n_r)
            y_lin = 0.8 * x_r + 0.5 * adj_r + rng.normal(0.0, 1.5, size=n_r)
            rcs_df = pd.DataFrame({"exposure": x_r, "adj": adj_r, "y_quad": y_quad, "y_lin": y_lin})
            rcs_path = tdir / "rcs.tsv"
            rcs_df.to_csv(rcs_path, sep="\t", index=False)

            rcs_nl = run_tool(
                PRED_DIR,
                "clin_rcs.py",
                [
                    "--clinical", str(rcs_path), "--exposure_col", "exposure", "--outcome_col", "y_quad",
                    "--covariates", "adj", "--n_knots", "4", "--ref_value", "5.0", "--output_dir", str(tdir / "rcs_nl"),
                ],
                cwd=tdir,
            )
            validate_output_schema(rcs_nl, _find_schema("rcs-result.json"))
            assert_artifacts_valid(self, rcs_nl, "clinical-workflow")
            self.assertLess(rcs_nl["p_overall"], 0.001)
            self.assertLess(rcs_nl["p_nonlinear"], 0.001)

            rcs_l = run_tool(
                PRED_DIR,
                "clin_rcs.py",
                [
                    "--clinical", str(rcs_path), "--exposure_col", "exposure", "--outcome_col", "y_lin",
                    "--covariates", "adj", "--n_knots", "4", "--output_dir", str(tdir / "rcs_lin"),
                ],
                cwd=tdir,
            )
            validate_output_schema(rcs_l, _find_schema("rcs-result.json"))
            self.assertLess(rcs_l["p_overall"], 0.001)
            self.assertGreater(rcs_l["p_nonlinear"], 0.10)

            # 11) clin_meta (ratio-scale HRs + 2x2 zero-cell OR)
            meta_df = pd.DataFrame(
                {
                    "study": ["Trial_A", "Trial_B", "Trial_C", "Trial_D", "Trial_E"],
                    "hr": [0.65, 0.72, 0.58, 0.88, 0.62],
                    "ci_low": [0.48, 0.55, 0.40, 0.64, 0.45],
                    "ci_high": [0.88, 0.94, 0.84, 1.21, 0.85],
                    "region": ["Asia", "Europe", "Asia", "Europe", "Asia"],
                }
            )
            meta_path = tdir / "meta_hr.tsv"
            meta_df.to_csv(meta_path, sep="\t", index=False)

            m_res = run_tool(
                PRED_DIR,
                "clin_meta.py",
                [
                    "--studies", str(meta_path), "--study_col", "study",
                    "--effect_col", "hr", "--ci_low_col", "ci_low", "--ci_high_col", "ci_high",
                    "--is_ratio_scale", "--subgroup_col", "region", "--output_dir", str(tdir / "meta_hr"),
                ],
                cwd=tdir,
            )
            validate_output_schema(m_res, _find_schema("meta-result.json"))
            assert_artifacts_valid(self, m_res, "clinical-workflow")
            self.assertEqual(m_res["n_studies"], 5)
            # Analytical FE pooled log-HR check
            log_hr = np.log(meta_df["hr"].to_numpy())
            se_hr = (np.log(meta_df["ci_high"].to_numpy()) - np.log(meta_df["ci_low"].to_numpy())) / (2.0 * 1.959964)
            w_fe = 1.0 / (se_hr ** 2)
            exp_fe = math.exp(float(np.sum(w_fe * log_hr) / np.sum(w_fe)))
            self.assertAlmostEqual(m_res["fixed_effect"]["estimate"], exp_fe, places=3)
            self.assertIsNotNone(m_res["prediction_interval_95"])
            self.assertIsNotNone(m_res["eggers_test"])
            self.assertIsNotNone(m_res["subgroups"])
            self.assertEqual(len(m_res["leave_one_out"]), 5)

            # 2x2 contingency mode with zero cell
            tab22 = pd.DataFrame(
                {
                    "study": ["S1", "S2", "S3"],
                    "ai": [12, 0, 18],
                    "bi": [38, 25, 42],
                    "ci": [22, 5, 30],
                    "di": [28, 20, 30],
                }
            )
            tab22_path = tdir / "meta_2x2.tsv"
            tab22.to_csv(tab22_path, sep="\t", index=False)
            m22 = run_tool(
                PRED_DIR,
                "clin_meta.py",
                [
                    "--studies", str(tab22_path), "--study_col", "study",
                    "--ai_col", "ai", "--bi_col", "bi", "--ci_col", "ci", "--di_col", "di",
                    "--measure", "OR", "--output_dir", str(tdir / "meta_22"),
                ],
                cwd=tdir,
            )
            validate_output_schema(m22, _find_schema("meta-result.json"))
            self.assertTrue(any("Haldane-Anscombe" in w for w in m22["warnings"]))

            # 12) clin_sample_size (Schoenfeld survival log-rank, Farrington-Manning NI, exact nct, Hanley-McNeil AUC)
            ss_surv = run_tool(
                PRED_DIR,
                "clin_sample_size.py",
                [
                    "--design", "survival_logrank",
                    "--hr", "0.65",
                    "--median_surv_ctrl", "18.0",
                    "--accrual_time", "24.0",
                    "--followup_time", "18.0",
                    "--power", "0.80",
                    "--dropout_rate", "0.10",
                    "--output_dir", str(tdir / "ss_surv"),
                ],
                cwd=tdir,
            )
            validate_output_schema(ss_surv, _find_schema("sample-size-result.json"))
            assert_artifacts_valid(self, ss_surv, "clinical-workflow")
            # Schoenfeld E = ceil((1.96 + 0.8416)^2 * 4 / (ln 0.65)^2) = ceil(31.396 / 0.1856) = 170 events
            self.assertAlmostEqual(ss_surv["required_events"], 170, delta=2)
            self.assertGreater(ss_surv["n_total_enrolled"], ss_surv["n_total_evaluable"])

            ss_ni = run_tool(
                PRED_DIR,
                "clin_sample_size.py",
                [
                    "--design", "two_proportions",
                    "--p_ctrl", "0.75",
                    "--p_exp", "0.75",
                    "--non_inferiority_margin", "0.10",
                    "--one_sided",
                    "--alpha", "0.025",
                    "--power", "0.80",
                    "--dropout_rate", "0.0",
                    "--output_dir", str(tdir / "ss_ni"),
                ],
                cwd=tdir,
            )
            validate_output_schema(ss_ni, _find_schema("sample-size-result.json"))
            self.assertIn("Farrington-Manning", ss_ni["method"])

            ss_auc = run_tool(
                PRED_DIR,
                "clin_sample_size.py",
                [
                    "--design", "diagnostic_auc",
                    "--auc_target", "0.80",
                    "--auc_null", "0.65",
                    "--prevalence", "0.25",
                    "--output_dir", str(tdir / "ss_auc"),
                ],
                cwd=tdir,
            )
            validate_output_schema(ss_auc, _find_schema("sample-size-result.json"))
            self.assertGreaterEqual(ss_auc["achieved_power"], 0.80)

            # 13) clin_subgroup_interaction (true treatment x biomarker interaction vs null sex interaction)
            n_sg = 320
            treat_sg = rng.binomial(1, 0.5, size=n_sg)
            biomarker_pos = rng.choice(["PDL1_High", "PDL1_Low"], size=n_sg)
            sex_sg = rng.choice(["Female", "Male"], size=n_sg)
            age_sg = np.round(rng.normal(62.0, 9.0, size=n_sg), 1)
            # Strong benefit in PDL1_High (log-OR = +1.8), null/slight reverse in PDL1_Low (-0.2)
            eff_vec = np.where(biomarker_pos == "PDL1_High", 1.8, -0.2) * treat_sg
            lin_sg = -0.5 + eff_vec + 0.02 * (age_sg - 62.0)
            y_sg = rng.binomial(1, 1.0 / (1.0 + np.exp(-lin_sg)))
            sg_df = pd.DataFrame(
                {
                    "treat": np.where(treat_sg == 1, "Drug", "Placebo"),
                    "response": y_sg,
                    "pdl1_group": biomarker_pos,
                    "sex": sex_sg,
                    "age": age_sg,
                }
            )
            sg_path = tdir / "subgroup.tsv"
            sg_df.to_csv(sg_path, sep="\t", index=False)

            sg_res = run_tool(
                PRED_DIR,
                "clin_subgroup_interaction.py",
                [
                    "--clinical", str(sg_path),
                    "--exposure_col", "treat",
                    "--exposed_label", "Drug",
                    "--outcome_col", "response",
                    "--subgroups", "pdl1_group",
                    "--subgroups", "sex",
                    "--adjust_covariates", "age",
                    "--output_dir", str(tdir / "sg_out"),
                ],
                cwd=tdir,
            )
            validate_output_schema(sg_res, _find_schema("subgroup-interaction-result.json"))
            assert_artifacts_valid(self, sg_res, "clinical-workflow")
            sg_map = {s["subgroup_var"]: s for s in sg_res["subgroups"]}
            self.assertLess(sg_map["pdl1_group"]["p_interaction"], 0.01)
            self.assertLess(sg_map["pdl1_group"]["padj_interaction"], 0.02)
            self.assertGreater(sg_map["sex"]["p_interaction"], 0.10)

            # 14) clin_nomogram (Logistic risk nomogram + Cox landmark survival nomogram)
            nom_log = run_tool(
                PRED_DIR,
                "clin_nomogram.py",
                [
                    "--clinical", str(cal_path),
                    "--predictors", "x1",
                    "--predictors", "x2",
                    "--outcome_col", "y",
                    "--output_dir", str(tdir / "nom_log"),
                ],
                cwd=tdir,
            )
            validate_output_schema(nom_log, _find_schema("nomogram-result.json"))
            assert_artifacts_valid(self, nom_log, "clinical-workflow")
            self.assertEqual(nom_log["model_type"], "logistic")
            self.assertGreater(nom_log["apparent_discrimination"], 0.75)

            # Cox nomogram on survival cohort built from age + stage + risk_score
            surv_nom_df = pd.DataFrame(
                {
                    "os_months": np.round(rng.exponential(scale=np.exp(3.6 - 0.6 * x1 - 0.5 * (x2 > 0).astype(float))), 2),
                    "os_event": rng.binomial(1, 0.65, size=n_c),
                    "biomarker": x1,
                    "stage_grp": np.where(x2 > 0, "III_IV", "I_II"),
                    "age": np.round(rng.normal(63.0, 8.0, size=n_c), 1),
                }
            )
            surv_nom_df["os_months"] = np.maximum(0.5, surv_nom_df["os_months"])
            surv_nom_path = tdir / "surv_nom.tsv"
            surv_nom_df.to_csv(surv_nom_path, sep="\t", index=False)

            nom_cox = run_tool(
                PRED_DIR,
                "clin_nomogram.py",
                [
                    "--clinical", str(surv_nom_path),
                    "--predictors", "biomarker",
                    "--predictors", "stage_grp",
                    "--predictors", "age",
                    "--outcome_col", "os_event",
                    "--time_col", "os_months",
                    "--landmarks", "12",
                    "--landmarks", "36",
                    "--output_dir", str(tdir / "nom_cox"),
                ],
                cwd=tdir,
            )
            validate_output_schema(nom_cox, _find_schema("nomogram-result.json"))
            assert_artifacts_valid(self, nom_cox, "clinical-workflow")
            self.assertEqual(nom_cox["model_type"], "cox")
            self.assertEqual(nom_cox["discrimination_metric"], "c_index")
            self.assertGreater(len(nom_cox["landmarks"]), 0)


if __name__ == "__main__":
    unittest.main()
