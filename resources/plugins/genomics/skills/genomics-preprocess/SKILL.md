---
name: genomics-preprocess
description: >-
  Convert annotated somatic VCFs (VEP CSQ, SnpEff ANN, ANNOVAR) to GDC-compliant
  MAF tables with optional FASTA 3-mer Context extraction, validate MAF/clinical/
  CNV inputs, and generate cohort mutation summaries, 6-class Ti/Tv spectra,
  dashboards, and waterfall oncoplots. Use when preparing and auditing somatic
  variant cohorts before signature, CNV, TMB, pathway, or clonality analyses.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - Genomics
---

# Role & Scope

Convert annotated somatic VCFs to GDC-compliant MAF tables, audit MAF/clinical/CNV cohort inputs, and produce baseline cohort mutation summaries, 6-class Ti/Tv substitution spectra, and waterfall oncoplots. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard diagnostic and conversion steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic (custom transcript prioritization, custom gene panels, custom oncoplot annotations) or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `gen_vcf2maf.py` | Convert annotated somatic VCF (VEP `CSQ`, SnpEff `ANN`, ANNOVAR) to GDC MAF + optional 3-mer `Context` | [Usage](#gen_vcf2mafpy) |
| `gen_inspect.py` | Validate GDC MAF fields, non-synonymous/silent breakdown, VAF/depth, `Context`, clinical & `.seg` overlap | [Usage](#gen_inspectpy) |
| `gen_summary.py` | Cohort gene/sample mutation summaries, 6-class SNV Ti/Tv spectrum, dashboard & waterfall oncoplot | [Usage](#gen_summarypy) |

---

## `gen_vcf2maf.py`

### When to Use
- Starting from annotated somatic VCFs (`.vcf` or `.vcf.gz`, e.g. `nf-core/sarek` Mutect2/Strelka2 + VEP `CSQ`, SnpEff `ANN`, or ANNOVAR) that need deterministic conversion into GDC MAF format.
- Pass `--ref_fasta` whenever downstream SBS96 mutational signature refitting (`gen_signatures.py`) is planned so the `Context` column is populated.

### How to Use
```bash
python ./scripts/gen_vcf2maf.py \
  --vcf data/somatic.vep.vcf.gz \
  --output_maf results/cohort.maf \
  --ref_fasta ref/GRCh38.fa \
  --ncbi_build GRCh38
```
Verify `annotators_detected`, `n_maf_variants`, `n_samples`, `context_extracted`, and `warnings` in stdout JSON.

---

## `gen_inspect.py`

### When to Use
- Always run first on any unfamiliar MAF file before running downstream summaries, TMB/MATH, signatures, interactions, or clonality.
- Audits all 9 mandatory GDC MAF columns (`Hugo_Symbol`, `Chromosome`, `Start_Position`, `End_Position`, `Reference_Allele`, `Tumor_Seq_Allele2`, `Variant_Classification`, `Variant_Type`, `Tumor_Sample_Barcode`), VAF availability, `Context` column presence, and sample overlap with clinical metadata and `.seg` files.

### How to Use
```bash
python ./scripts/gen_inspect.py \
  --maf results/cohort.maf \
  --clinical data/clinical.tsv \
  --seg data/cnv.seg
```
Verify `n_samples`, `n_nonsynonymous`, `vaf.present`, `context_column`, `clinical.n_matched_samples`, and `warnings` in stdout JSON.

---

## `gen_summary.py`

### When to Use
- Run after `gen_inspect.py` to generate per-gene and per-sample mutation tables, 6-class pyrimidine SNV substitution counts & Ti/Tv ratio, a 3-panel MAF summary dashboard (`maf-summary.png`), and a waterfall-sorted oncoplot (`oncoplot.png`, tracking `Multi_Hit` genes).

### How to Use
```bash
python ./scripts/gen_summary.py \
  --maf results/cohort.maf \
  --top_genes 20 \
  --include_silent true \
  --output_dir results/summary
```
Verify `gene_summary_table`, `sample_summary_table`, `titv_ratio`, `figures`, and `artifacts` in stdout JSON.

---

# Pitfalls & Troubleshooting

- **Unannotated VCFs**: If a VCF lacks VEP `CSQ`, SnpEff `ANN`, and ANNOVAR fields, `gen_vcf2maf.py` defaults `Variant_Classification` to `Targeted_Region` and emits a warning — annotate the VCF with VEP/SnpEff upstream before computing coding TMB or oncoplots.
- **Filtered VCF records**: By default `gen_vcf2maf.py` retains only `PASS` / `.` records; if 0 rows are written on a custom-filtered VCF, inspect the `FILTER` column before deciding whether `--include_filtered` is justified.
- **Percentage-scale VAFs**: `gen_inspect.py` (via `_common.extract_vaf`) automatically normalizes percentage-scale VAFs (`> 1`) to `[0, 1]`, but if neither VAF nor `t_alt_count`/`t_depth` is present, downstream MATH and CCF clonality cannot run.
