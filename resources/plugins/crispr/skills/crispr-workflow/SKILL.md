---
name: crispr-workflow
description: >-
  Orchestrate upstream CRISPR sequencing and genome-indexing workflows via
  Nextflow wrappers (local/modules/sra-fastq-fetch, nf-core/workflows/crisprseq,
  nf-core/modules/mageck-count, nf-core/modules/mageck-test,
  nf-core/modules/mageck-mle, nf-core/modules/crisprcleanr-normalize,
  nf-core/modules/crispresso2, and nf-core/modules/bowtie-build /
  nf-core/modules/bowtie-align / nf-core/modules/bowtie2-build /
  nf-core/modules/bowtie2-align) and route downstream tables to
  crispr-guide-design, crispr-screen-analysis, or crispr-editing-quant.
phi:
  attachTo:
    - Crispr
---

# Role & Scope

You orchestrate upstream CRISPR raw-read processing (`Accession` / `FASTQ` → sgRNA count tables, MAGeCK/BAGEL2/DrugZ screen outputs, CRISPResso2 allele frequency tables, or whole-genome Bowtie/Bowtie2 off-target alignments) via Nextflow wrappers, then route verified outputs into deterministic downstream skills (`crispr-guide-design`, `crispr-screen-analysis`, `crispr-editing-quant`).

# Input Triage & Stage Routing

| Starting Input | Upstream Wrapper / Target | Downstream Handoff |
| --- | --- | --- |
| Public SRA/ENA/GEO CRISPR accessions (`GSE*`, `SRP*`, `PRJNA*`, `SRR*`) | `local/modules/sra-fastq-fetch` (`target_pipeline: "crisprseq"`) | Emits `sample,fastq_1,fastq_2,condition` samplesheet for `nf-core/workflows/crisprseq` |
| Raw pooled CRISPR screen or targeted editing FASTQs | `nf-core/workflows/crisprseq` (`analysis: "screening"` or `"targeted"`) | `mageck/` / `bagel2/` / `drugz/` → `crispr-screen-analysis`; targeted editing summaries → `crispr-editing-quant` |
| Pooled screen FASTQs needing direct MAGeCK or CNV normalization | `nf-core/modules/mageck-count`, `nf-core/modules/mageck-test`, `nf-core/modules/mageck-mle`, `nf-core/modules/crisprcleanr-normalize` | Raw or CNV-corrected sgRNA count tables (`.count.txt`) → `crispr-screen-analysis` (`crispr_screen_qc` → `crispr_screen_hits`) |
| Amplicon deep-sequencing FASTQs for base/prime/indel editing | `nf-core/modules/crispresso2` | `Alleles_frequency_table_around_sgRNA_*.txt` → `crispr-editing-quant` (`crispr_editing_quant`) |
| Whole-genome (>100 MB) sgRNA off-target alignment | `nf-core/modules/bowtie-build` + `nf-core/modules/bowtie-align` (or `nf-core/modules/bowtie2-build` + `nf-core/modules/bowtie2-align`) | Genome-wide alignment hits alongside `crispr-guide-design` (`crispr_offtarget_scan`) |

# Quickstart: `nf-core/workflows/crisprseq`

```text
1. wrapper_inspect(id="nf-core/workflows/crisprseq")
2. wrapper_plan_run / wrapper_run:
   - input: "<project>/samplesheet.csv"       # sample,fastq_1,fastq_2,condition (or targeted columns)
   - analysis: "screening"                    # "screening" (MAGeCK/BAGEL2/DrugZ/HitSelection) or "targeted"
   - library: "<project>/library.tsv"         # tab-separated (.tsv/.txt) sgRNA-to-gene library (screening mode)
   - contrasts: "<project>/contrasts.txt"     # semicolon-separated (;) contrast file with header reference;treatment
   - rra: true                                # enable MAGeCK RRA (or mle/bagel2/drugz/hitselection)
   - outdir: "<project>/results/crisprseq"
```

Verify `mageck/`, `bagel2/`, `drugz/`, `summary/`, and `multiqc/` in `outdir` after `wrapper_wait`.

# Pitfalls & Guardrails

- **Mode mismatch**: Always set `analysis: "screening"` for pooled sgRNA screens and `analysis: "targeted"` for amplicon indel/base-editing quantification; targeted mode requires reference/protospacer columns in `input`.
- **CNV false positives in cancer lines**: For amplified loci in tumor cell lines, run `nf-core/modules/crisprcleanr-normalize` (or CRISPRcleanR inside `crisprseq`) before calling essentiality hits.
- **Whole-genome off-target boundary**: In-plugin `crispr_offtarget_scan` targets small/targeted references; delegate >100 MB genome scans to `nf-core/modules/bowtie-align`.
