---
name: assay-immunoassay
description: >-
  Fit 4PL/5PL ELISA and immunoassay standard curves with weighted nonlinear
  regression, back-calculate unknown sample concentrations, and report %CV,
  recovery, LOD, and LLOQ/ULOQ.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - WetlabAssay
---

# Role & Scope

Fit 4PL/5PL ELISA and immunoassay standard curves with weighted nonlinear regression, back-calculate unknown sample concentrations, and report %CV, recovery, LOD, and LLOQ/ULOQ. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `wa_immunoassay_curve.py` | Fit weighted 4PL/5PL immunoassay calibration curves (AICc selection) with LOD/LLOQ/ULOQ censoring and FDA/EMA %recovery | [Usage](#wa_immunoassay_curvepy) |
| `wa_plate_qc.py` | Evaluate 96/384-well plate HTS QC ($Z'$, SSMD, edge/drift diagnostics) and Brideau (2003) B-score median-polish hit calling | [Usage](#wa_plate_qcpy) |

---

## `wa_immunoassay_curve.py`

### When to Use
- Weighted 4PL/5PL immunoassay standard-curve calibration (ELISA, Luminex, MSD, BCA/Bradford) with AICc model selection, blank LOD, FDA/EMA LLOQ/ULOQ validation (80-120% recovery, <=20% CV), and range-censored unknown sample interpolation.

### How to Use
```bash
python ./scripts/wa_immunoassay_curve.py \
  --standards <standards> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `wa_plate_qc.py`

### When to Use
- Evaluate 96-well or 384-well microplate HTS assay quality ($Z'$-factor, robust $Z'$, SSMD, SSMD*, S/B, %CV), diagnose edge effects and row/column drift, and call hits via Brideau (2003) B-score Tukey two-way median polish normalization.

### How to Use
```bash
python ./scripts/wa_plate_qc.py \
  --plate_data <plate_data> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect `plate_qc_summary.tsv`, `plate_well_normalized.tsv`, and `wa_plate_qc.png`.

---

# Pitfalls & Troubleshooting

- **No silent extrapolation outside `[LLOQ, ULOQ]`**: Unknown samples with signals below `LOD`/`LLOQ` or above `ULOQ` must remain censored (`< LOD`, `< LLOQ`, `> ULOQ`) and flagged for re-assay at an adjusted dilution rather than extrapolated.
- **Heteroscedastic weighting (`1/y²`) & model selection**: Immunoassay variance scales with signal intensity; default to `1/y²` weighting and select between 4PL and 5PL via `AICc` (requiring >= 6 positive standards for 5PL).
- **FDA/EMA bioanalytical acceptance**: Verify standard-curve back-calculated `%recovery` stays within `80%–120%` and replicate `%CV <= 20%` across the reportable dynamic range.
