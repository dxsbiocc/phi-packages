#!/usr/bin/env python3
"""Deterministic fixture generator for clinical plugin tests (pure stdlib)."""
from __future__ import annotations
import math, random
from pathlib import Path

OUT = Path(__file__).resolve().parent / "fixtures"

def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rng = random.Random(42)
    n = 48
    subjects = [f"SUBJ_{i:03d}" for i in range(1, n + 1)]

    # 1. clinical_cohort.tsv (covers inspect, table1, km, cox, competing_risk, time_roc,
    #    psm_iptw, subgroup_interaction, diagnostic_roc, calibration_dca, nomogram, rcs, deidentify)
    rows = [
        "subject_id\tpatient_name\tdob\tvisit_date\tage\tsex\tbmi\tstage\ttreatment\t"
        "biomarker\trisk_score\trisk_score2\ttime\tevent\tcr_status\toutcome\tpred_prob"
    ]
    for i, sid in enumerate(subjects):
        treated = 1 if i >= n // 2 else 0
        age = round(52 + rng.gauss(0, 9) + 2 * treated, 1)
        sex = "F" if i % 2 == 0 else "M"
        bmi = round(24.5 + rng.gauss(0, 3.2), 1)
        stage = ["I", "II", "III"][i % 3]
        biomarker = round(rng.gauss(1.5 if treated else 0.2, 0.9), 3)
        risk = round(0.4 * (age - 55) / 10.0 + 0.7 * biomarker - 0.5 * treated + rng.gauss(0, 0.4), 3)
        risk2 = round(risk * 0.7 + rng.gauss(0, 0.5), 3)
        prob = round(1.0 / (1.0 + math.exp(-risk)), 4)
        outcome = 1 if rng.random() < prob else 0
        time_m = round(max(1.0, rng.expovariate(0.03 * math.exp(0.35 * risk))), 2)
        event = 1 if (time_m < 36.0 and rng.random() < 0.75) else 0
        cr_status = 0 if event == 0 else (1 if rng.random() < 0.7 else 2)
        dob = f"{1950 + (i % 30):04d}-{(i % 12) + 1:02d}-{(i % 28) + 1:02d}"
        vdate = f"2023-{(i % 12) + 1:02d}-{(i % 28) + 1:02d}"
        rows.append(
            f"{sid}\tPatient_{i+1:03d}\t{dob}\t{vdate}\t{age}\t{sex}\t{bmi}\t{stage}\t"
            f"{'Treated' if treated else 'Control'}\t{biomarker}\t{risk}\t{risk2}\t"
            f"{time_m}\t{event}\t{cr_status}\t{outcome}\t{prob}"
        )
    (OUT / "clinical_cohort.tsv").write_text("\n".join(rows) + "\n")

    # 2. expr_matrix.tsv (12 genes x 48 subjects for cox/km/time_roc/lasso_cox)
    genes = [f"GENE{i:02d}" for i in range(1, 13)]
    m_rows = ["gene\t" + "\t".join(subjects)]
    for g_idx, g in enumerate(genes):
        vals = [f"{rng.gauss(5.0 + 0.3 * (i >= n // 2 and g_idx < 4), 1.0):.3f}" for i in range(n)]
        m_rows.append(g + "\t" + "\t".join(vals))
    (OUT / "expr_matrix.tsv").write_text("\n".join(m_rows) + "\n")

    # 3. meta_studies.tsv (6 studies for clin_meta.R)
    meta_rows = ["study\teffect\tse\tsubgroup"]
    for idx, (st, eff, se, sub) in enumerate([
        ("Trial_A", -0.35, 0.14, "Phase3"),
        ("Trial_B", -0.28, 0.18, "Phase3"),
        ("Trial_C", -0.42, 0.12, "Phase3"),
        ("Trial_D", -0.15, 0.21, "Phase2"),
        ("Trial_E", -0.22, 0.16, "Phase2"),
        ("Trial_F", -0.31, 0.15, "Phase2"),
    ]):
        meta_rows.append(f"{st}\t{eff}\t{se}\t{sub}")
    (OUT / "meta_studies.tsv").write_text("\n".join(meta_rows) + "\n")

    # 4. longitudinal.tsv (24 subjects x 4 timepoints for clin_longitudinal_lmm.R)
    l_rows = ["subject_id\ttime\tgroup\toutcome\tage"]
    for i in range(24):
        sid = f"L_{i+1:03d}"
        grp = "Case" if i >= 12 else "Control"
        age = round(50 + rng.gauss(0, 8), 1)
        u0 = rng.gauss(0, 1.2)
        for t in (0, 3, 6, 12):
            slope = 0.25 if grp == "Case" else 0.05
            y = round(10.0 + u0 + slope * t + rng.gauss(0, 0.6), 3)
            l_rows.append(f"{sid}\t{t}\t{grp}\t{y}\t{age}")
    (OUT / "longitudinal.tsv").write_text("\n".join(l_rows) + "\n")

if __name__ == "__main__":
    main()
