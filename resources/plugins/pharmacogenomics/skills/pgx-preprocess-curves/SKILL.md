---
name: pgx-preprocess-curves
description: >-
  Audit HTS screening plates (Z'-factor, SSMD, positive/negative control
  separation, edge effects) and fit 4-parameter logistic (4PL) dose-response
  curves for IC50, EC50, AUC, Emax, and R^2 quality metrics.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - Pharmacogenomics
---

# Role & Scope

Audit HTS screening plates (Z'-factor, SSMD, positive/negative control separation, edge effects) and fit 4-parameter logistic (4PL) dose-response curves for IC50, EC50, AUC, Emax, and R^2 quality metrics. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `pgx_hts_qc.py` | Evaluate 96/384-well HTS plates via Z'-factor, SSMD, spatial row/column bias diagnostics, B-score normalization, and hit calling | [Usage](#pgx_hts_qcpy) |
| `pgx_dose_response.py` | Fit 4-parameter log-logistic Hill dose-response curves (IC50, EC50, Emax, AUC/AAC) with range-boundary censoring | [Usage](#pgx_dose_responsepy) |

---

## `pgx_hts_qc.py`

### When to Use
- Evaluate high-throughput drug screening plates (96/384-well) with Zhang's Z'-factor, SSMD, signal-to-background (S/B), control CV%, row/column ANOVA and edge-effect diagnostics, optional Tukey two-way median polish B-score normalization, percent inhibition, and robust MAD z_robust hit calling.

### How to Use
```bash
python ./scripts/pgx_hts_qc.py \
  --plates <plates> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `pgx_dose_response.py`

### When to Use
- Fit 4-parameter log-logistic Hill dose-response curves across compounds and cell lines/samples from a viability table, reporting relative EC50, absolute IC50 (y=0.5), E0, Einf (Emax viability), Hill slope, normalized trapezoidal AUC & AAC, R^2, and beyond_tested_range censoring flags.

### How to Use
```bash
python ./scripts/pgx_dose_response.py \
  --input <input> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

# Pitfalls & Troubleshooting

- Run `pgx_hts_qc.py` first and flag plates with `Z' < 0.5` before fitting dose-response curves.
- Never extrapolate IC50 beyond the tested concentration range; report bounded `> max_conc` or `< min_conc` honestly.
