---
name: assay-workflow
description: >-
  Orchestrate quantitative wet-lab biochemical and molecular assay workflows
  in Python: analyze RT-qPCR (Delta-Delta Ct and Pfaffl efficiency-corrected
  fold change), fit ELISA/immunoassay 4PL/5PL standard curves with LOD/LLOQ
  back-calculation, model Michaelis-Menten/Hill enzyme kinetics, and fit
  ligand-binding saturation/competition curves (Kd/Bmax/Ki); route to
  assay-qpcr, assay-immunoassay, and assay-kinetics.
phi:
  attachTo:
    - WetlabAssay
---

# Role & Scope

You orchestrate quantitative wet-lab assay analysis (RT-qPCR, ELISA/immunoassays, enzyme kinetics, and receptor-ligand binding) in Python (`phi:base@1`). Read [references/analysis-playbook.md](references/analysis-playbook.md) for detailed statistical definitions, methodological gates, and reporting thresholds.

# Input Triage & Stage Routing

| Starting Input / Analysis Goal | Stage / Target | Action |
| --- | --- | --- |
| Analyze RT-qPCR Ct tables with technical-replicate QC, reference-gene normalization, Delta-Delta Ct or Pfaffl efficiency-corrected relative expression, and group statistics | `assay-qpcr` (`wa_qpcr_quant.py`) | Analyze RT-qPCR Ct tables with technical-replicate QC, reference-gene normalization, Delta-Delta Ct or Pfaffl efficiency-corrected relative expression, and group statistics. |
| Fit 4PL/5PL ELISA and immunoassay standard curves with weighted nonlinear regression, back-calculate unknown sample concentrations, and report %CV, recovery, LOD, and LLOQ/ULOQ | `assay-immunoassay` (`wa_immunoassay_curve.py`) | Fit 4PL/5PL ELISA and immunoassay standard curves with weighted nonlinear regression, back-calculate unknown sample concentrations, and report %CV, recovery, LOD, and LLOQ/ULOQ. |
| Fit Michaelis-Menten, Hill, and substrate-inhibition enzyme kinetics (`Vmax`, `Km`, `kcat`, `nH`) and saturation/competitive ligand-binding curves (`Kd`, `Bmax`, `Ki` via Cheng-Prusoff) | `assay-kinetics` (`wa_enzyme_kinetics.py`, `wa_binding_kinetics.py`) | Fit Michaelis-Menten, Hill, and substrate-inhibition enzyme kinetics (`Vmax`, `Km`, `kcat`, `nH`) and saturation/competitive ligand-binding curves (`Kd`, `Bmax`, `Ki` via Cheng-Prusoff). |

# Honest Scope Boundaries (Out-of-Scope Gaps)

Report these gaps honestly rather than fabricating workarounds:
- Raw instrument binary file parsing (`.eds`, `.sds`, SPR sensorgram raw trace deconvolution) requires vendor export to CSV/TSV first.

# Pitfalls & Troubleshooting

- Verify concentration units, dilution factors, and technical vs biological replicate columns before running statistical comparisons.
