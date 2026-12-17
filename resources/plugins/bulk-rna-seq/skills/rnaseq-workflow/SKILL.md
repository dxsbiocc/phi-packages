---
name: rnaseq-workflow
description: >-
  Orchestrate upstream bulk RNA-seq processing via Nextflow wrappers (reference
  genome provisioning via local/modules/reference-genome-fetch, FASTQ QC,
  alignment and quantification via nf-core/workflows/rna-seq, and alternative
  splicing quantification via local/workflows/rnasplice) and route downstream
  matrices to rnaseq-preprocess, rnaseq-de-enrichment, or rnaseq-downstream.
phi:
  attachTo:
    - BulkRnaSeq
---

# Role & Scope

You orchestrate upstream bulk RNA-seq raw-read processing (`FASTQ`/`BAM` → reference files, gene/transcript quantifications, or splicing event tables) via Nextflow wrappers, then hand off verified outputs to downstream skills (`rnaseq-preprocess`, `rnaseq-de-enrichment`, `rnaseq-downstream`).

# Wrappers & Downstream Handoff

| Wrapper / Target | Purpose | Jump |
| --- | --- | --- |
| `local/modules/reference-genome-fetch` | Fetch standardized FASTA, GTF & `tx2gene.tsv` (GENCODE `hg38`/`mm10` or NCBI `GCF_*`) | [Usage](#localmodulesreference-genome-fetch) |
| `nf-core/workflows/rna-seq` | FASTQ QC, alignment & gene/isoform quantification (STAR/Salmon/HISAT2 + MultiQC) | [Usage](#nf-coreworkflowsrna-seq) |
| `local/workflows/rnasplice` | Upstream alternative splicing quantification (`rMATS` prep + `SUPPA2` PSI/diffSplice) | [Usage](#localworkflowsrnasplice) |
| Downstream Skills | `rnaseq-preprocess` → `rnaseq-de-enrichment` → `rnaseq-downstream` | [Routing](#downstream-routing) |

---

## `local/modules/reference-genome-fetch`

### When to Use
- Reference genome `FASTA`, `GTF`, or `tx2gene.tsv` is missing before running `nf-core/workflows/rna-seq` or `rna_tximport.R`.
- Use `preset` (`hg38`, `mm10`, `mm39`, `hg19`) for GENCODE builds, or `ncbi_query` (`GCF_*`/`GCA_*`, organism name, or TaxID) for other species.

### How to Use
```text
1. wrapper_inspect(id="local/modules/reference-genome-fetch")
2. wrapper_plan_run / wrapper_run:
   - preset: "hg38"          # or "mm10"; omit and set ncbi_query for non-human/mouse
   - chr_style: "auto"       # auto | ucsc | ensembl | refseq
   - primary_only: true
   - outdir: "<project>/references/genome"
```
Verify `genome.fa`, `genes.gtf`, and `tx2gene.tsv` exist in `outdir` after `wrapper_wait`.

---

## `nf-core/workflows/rna-seq`

### When to Use
- Inputs are raw `FASTQ` files requiring adapter trimming, alignment, and gene/transcript quantification.
- Run `compute-preflight` (`scripts/check_resources.py`) first whenever raw FASTQ/BAM exceeds 5 GB.

### How to Use
1. Prepare `samplesheet.csv` (leave `fastq_2` empty for single-end; use `auto` if strandedness is unknown):
   ```csv
   sample,fastq_1,fastq_2,strandedness
   CTRL_1,/data/CTRL_1_R1.fastq.gz,/data/CTRL_1_R2.fastq.gz,auto
   TRT_1,/data/TRT_1_R1.fastq.gz,/data/TRT_1_R2.fastq.gz,auto
   ```
2. Inspect and launch the wrapper:
   ```text
   1. wrapper_inspect(id="nf-core/workflows/rna-seq")
   2. wrapper_plan_run / wrapper_run:
      - input: "<project>/samplesheet.csv"
      - fasta: "<project>/references/genome/genome.fa"
      - gtf: "<project>/references/genome/genes.gtf"
      - outdir: "<project>/results/nfcore_rnaseq"
   ```
Verify `salmon.merged.gene_counts.tsv`, `salmon.merged.gene_tpm.tsv`, or per-sample `quant.sf` files exist after `wrapper_wait`.

---

## `local/workflows/rnasplice`

### When to Use
- Differential alternative splicing is requested and you have aligned BAMs (for `rMATS`) or condition-split transcript TPM matrices (for `SUPPA2`).
- Feeds directly into `rnaseq-downstream` (`rna_splicing.R`).

### How to Use
```text
1. wrapper_inspect(id="local/workflows/rnasplice")
2. wrapper_plan_run / wrapper_run:
   - id: "case_vs_ctrl"
   - gtf: "<project>/references/genome/genes.gtf"
   - bam_samplesheet: "<project>/bam_samplesheet.csv"   # CSV: sample,bam (when run_rmats=true)
   - run_rmats: true
   - read_length: 150
   # Or for SUPPA2: tx_tpm_cond1, tx_tpm_cond2, condition1_name, condition2_name, run_suppa: true
   - outdir: "<project>/results/rnasplice"
```
Verify `.rmats` / `*.MATS.JC.txt` or `.dpsi` outputs exist in `outdir` after `wrapper_wait`.

---

## Downstream Routing

Once upstream outputs exist (or if the user already provides matrices/GEO/Affymetrix `.CEL`/DE tables), hand off with exact file paths and confirmed value scale:

- **Import, ID mapping, QC, PCA & batch adjustment** → `rnaseq-preprocess`
- **Scale-aware DE & ORA / GSEA / GSVA enrichment** → `rnaseq-de-enrichment`
- **WGCNA, regulons, TME/ESTIMATE, stemness, splicing & 9-quadrant** → `rnaseq-downstream`

## Pitfalls & Troubleshooting

- **Chromosome naming mismatch (`chr1` vs `1`)**: FASTA and GTF must share the same chromosome naming convention (`chr_style: "ucsc"` for GENCODE vs `"ensembl"`). A mismatch causes 0% feature assignment during quantification.
- **Wrong strandedness**: If Salmon/RSeQC reports ~50% or inverted strand mapping, set `strandedness: auto` in `samplesheet.csv` rather than hardcoding `forward`/`reverse`.
- **OOM or disk exhaustion on large cohorts**: Always run `compute-preflight` before `nf-core/workflows/rna-seq`; STAR genome indexing on human `hg38` requires ≥32 GB RAM (use `pseudo_aligner: salmon` when RAM is tight).
- **rMATS read length mismatch**: `rMATS` requires uniform read length (`read_length`); if reads were aggressively quality-trimmed to variable lengths, use `SUPPA2` (`run_suppa: true`) on transcript TPM instead.
