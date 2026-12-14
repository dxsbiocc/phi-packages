---
name: mr-preprocess
description: >-
  Audit GWAS summary statistics, select genome-wide significant instruments
  with F-statistic weak-instrument checks and distance clumping, and harmonize
  exposure/outcome effect alleles, strands, and palindromic EAFs.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - MendelianRandomization
---

# Role & Scope

Audit GWAS summary statistics, select genome-wide significant instruments with F-statistic weak-instrument checks and distance clumping, and harmonize exposure/outcome effect alleles, strands, and palindromic EAFs. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `mr_gwas_qc.py` | Standardize GWAS/QTL summary statistics, compute genomic inflation lambda_GC, and select distance-clumped lead loci | [Usage](#mr_gwas_qcpy) |
| `mr_harmonize.py` | Harmonize exposure/outcome alleles, resolve or drop ambiguous palindromic SNPs, filter weak instruments (F >= 10), and run Steiger | [Usage](#mr_harmonizepy) |

---

## `mr_gwas_qc.py`

### When to Use
- Standardize a GWAS/QTL summary-statistics table (TSV/CSV/.gz; auto-maps SNP, CHR, POS, EA, OA, BETA/OR, SE, P, EAF, N; converts OR to log(OR)), compute genomic inflation factor lambda_GC, extract distance-clumped lead loci, and draw a 2-panel Manhattan + QQ plot.

### How to Use
```bash
python ./scripts/mr_gwas_qc.py \
  --gwas <gwas> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `mr_harmonize.py`

### When to Use
- Harmonize exposure genetic instruments against an outcome GWAS summary table: select/clump exposure SNPs below p_cutoff, enforce F >= min_f, align effect/other alleles (including unambiguous strand flips), filter ambiguous palindromic A/T & C/G SNPs by EAF margin, and optionally apply Steiger directionality filtering.

### How to Use
```bash
python ./scripts/mr_harmonize.py \
  --exposure <exposure> \
  --outcome <outcome> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

# Pitfalls & Troubleshooting

- Always check instrument strength (`F > 10`) and drop ambiguous palindromic SNPs (`0.42 < EAF < 0.58`) during harmonization.
- Distance clumping is a proxy when an LD reference panel is unavailable; disclose LD clumping vs distance clumping explicitly.
