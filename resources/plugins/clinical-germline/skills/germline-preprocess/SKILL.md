---
name: germline-preprocess
description: >-
  Filter germline VCF/variant tables by quality, genotype depth/VAF,
  population allele frequency (gnomAD), and inheritance mode (de novo,
  autosomal dominant, autosomal recessive, X-linked) prior to clinical
  interpretation.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - ClinicalGermline
---

# Role & Scope

Filter germline VCF/variant tables by quality, genotype depth/VAF, population allele frequency (gnomAD), and inheritance mode (de novo, autosomal dominant, autosomal recessive, X-linked) prior to clinical interpretation. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `germ_vcf_filter.py` | Parse germline VCF/MAF tables, apply gnomAD AF and GQ/DP/VAF QC filters, and infer trio inheritance modes | [Usage](#germ_vcf_filterpy) |

---

## `germ_vcf_filter.py`

### When to Use
- Filter single-sample or trio annotated VCF/VCF.gz (INFO/CSQ or INFO/ANN) or variant TSV/CSV by read depth, genotype quality, coding/splice consequence, and population AF, evaluating Mendelian inheritance fit (de novo, AR homozygous, phased in-trans vs unphased compound het, AD, and X-linked).

### How to Use
```bash
python ./scripts/germ_vcf_filter.py \
  --variants <variants> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

# Pitfalls & Troubleshooting

- Confirm genome build (`GRCh38` vs `GRCh37`) and inheritance mode before applying allele-frequency cutoffs.
- Do not discard known low-penetrance or founder pathogenic variants blindly by AF alone without checking ClinVar status.
