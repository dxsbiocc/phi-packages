---
name: assay-qpcr
description: >-
  Analyze RT-qPCR Ct tables with technical-replicate QC, reference-gene
  normalization, Delta-Delta Ct or Pfaffl efficiency-corrected relative
  expression, and group statistics.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - WetlabAssay
---

# Role & Scope

Analyze RT-qPCR Ct tables with technical-replicate QC, reference-gene normalization, Delta-Delta Ct or Pfaffl efficiency-corrected relative expression, and group statistics. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `wa_qpcr_quant.py` | Run MIQE-compliant RT-qPCR quantification (Pfaffl & 2^-ddCq), geNorm/NormFinder reference stability, NTC checks, and bio-rep stats | [Usage](#wa_qpcr_quantpy) |

---

## `wa_qpcr_quant.py`

### When to Use
- MIQE-compliant RT-qPCR relative quantification (2^-ddCq and Pfaffl efficiency-corrected), geNorm M and Andersen reference-gene stability ranking with geometric-mean normalization, NTC and technical replicate SD QC guards, and biological-replicate statistical testing with BH FDR.

### How to Use
```bash
python ./scripts/wa_qpcr_quant.py \
  --cq_table <cq_table> \
  --reference_genes <reference_genes> \
  --control_group <control_group> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

# Pitfalls & Troubleshooting

- Flag high technical-replicate Ct spread (`SD > 0.5`) and non-detect wells (`Ct >= 38` or `Undetermined`) before computing fold changes.
- Run statistics on `Delta Ct` / `log2(FC)` scale rather than raw linear fold changes.
