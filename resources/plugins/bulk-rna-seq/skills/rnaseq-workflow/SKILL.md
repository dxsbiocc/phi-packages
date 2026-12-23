---
name: rnaseq-workflow
description: >-
  Orchestrate upstream bulk RNA-seq processing via Nextflow wrappers (public
  FASTQ downloading via local/modules/sra-fastq-fetch or
  nf-core/workflows/fetchngs, reference genome provisioning via
  local/modules/reference-genome-fetch, alignment and quantification via
  nf-core/workflows/rna-seq, and splicing quantification via
  local/workflows/rnasplice) and route downstream matrices to rnaseq-preprocess,
  rnaseq-de-enrichment, or rnaseq-downstream.
phi:
  attachTo:
    - BulkRnaSeq
---

# Role & Scope

You orchestrate upstream bulk RNA-seq raw-read processing (`Accession` → `FASTQ`/`BAM` → reference files, gene/transcript quantifications, or splicing event tables) via Nextflow wrappers, then hand off verified outputs to downstream skills (`rnaseq-preprocess`, `rnaseq-de-enrichment`, `rnaseq-downstream`).

# Wrappers & Downstream Handoff

| Wrapper / Target | Purpose | Jump |
| --- | --- | --- |
| `local/modules/sra-fastq-fetch` | Resumable multi-mirror (`ENA HTTPS → AWS S3 ODP → NCBI`) FASTQ download for `GSE`/`SRP`/`PRJNA`/`SRR` with `rnaseq`-compliant `samplesheet.csv` | [Usage](#stage-0-public-fastq-download) |
| `nf-core/workflows/fetchngs` | Per-run HPC fan-out download for large cohorts, `--skip_download` metadata previews, custom `--sample_names`, or dbGaP (`--dbgap_key`) | [Usage](#stage-0-public-fastq-download) |
| `local/modules/reference-genome-fetch` | Fetch standardized FASTA, GTF & `tx2gene.tsv` (GENCODE `hg38`/`mm10` or NCBI `GCF_*`) | [Usage](#localmodulesreference-genome-fetch) |
| `nf-core/workflows/rna-seq` | FASTQ QC, alignment & gene/isoform quantification (STAR/Salmon/HISAT2 + MultiQC) | [Usage](#nf-coreworkflowsrna-seq) |
| `nf-core/workflows/smrnaseq` | Small RNA-seq & miRNA quantification (fastp, optional UMI dedup, miRBase/MirGeneDB, mirtop isomiRs, miRTrace, miRDeep2) | [Usage](#nf-coreworkflowssmrnaseq) |
| `nf-core/workflows/nanoseq` | Oxford Nanopore (ONT) long-read cDNA/directRNA/DNA alignment, Bambu/StringTie2 isoform counts, JAFFAL fusions, and xPore/m6Anet RNA modifications | [Usage](#nf-coreworkflowsnanoseq) |
| `nf-core/workflows/rnafusion` | Bulk short-read RNA-seq gene fusion discovery and visualization (Arriba, STAR-Fusion, FusionCatcher, Pizzly, Squid + FusionInspector/FusionReport) | [Usage](#nf-coreworkflowsrnafusion) |
| `local/workflows/rnasplice` | Upstream alternative splicing quantification (`rMATS` prep + `SUPPA2` PSI/diffSplice) | [Usage](#localworkflowsrnasplice) |
| Downstream Skills | `rnaseq-preprocess` → `rnaseq-de-enrichment` → `rnaseq-downstream` | [Routing](#downstream-routing) |

---

## Stage 0: Public FASTQ Download

### When to Use
- The user provides public accessions (`GSE*`, `GSM*`, `PRJNA*`, `SRP*`, `SRX*`, `SRR*`, `ERR*`, `DRR*`) and needs raw `FASTQ.gz` reads rather than processed GEO Series Matrix tables (`rna_geo_import.R`).
- **Default local / poor-network route (`local/modules/sra-fastq-fetch`)**: automatic three-mirror failover, HTTP `Range` resume, direct `GSE*` expansion, and direct `target_pipeline: "rnaseq"` `samplesheet.csv` emission.
- **HPC / large-cohort / dbGaP route (`nf-core/workflows/fetchngs`)**: per-run Slurm fan-out, `--skip_download: true` dry-run metadata verification, `--sample_names` renaming templates, or controlled-access `--dbgap_key` (`cart.jwt`).

### How to Use
```text
# Option A: Resumable multi-mirror fetch (local / small-to-medium cohorts)
1. wrapper_inspect(id="local/modules/sra-fastq-fetch")
2. wrapper_plan_run / wrapper_run:
   - accessions: "GSE123456"        # or comma-separated SRR/GSM/PRJNA, or accessions_file
   - target_pipeline: "rnaseq"      # emits sample,fastq_1,fastq_2,strandedness with resolved paths
   - strandedness: "auto"
   - sample_id_by: "sample"         # groups multi-lane technical replicates by biological sample
   - outdir: "<project>/data/fastq"

# Option B: nf-core/fetchngs v2.0.0 (HPC cohorts / metadata preview / dbGaP)
1. wrapper_inspect(id="nf-core/workflows/fetchngs")
2. wrapper_plan_run / wrapper_run:
   - input: "<project>/ids.csv"     # one accession per line
   - nf_core_pipeline: "rnaseq"
   - nf_core_rnaseq_strandedness: "auto"
   - outdir: "<project>/data/fetchngs"
```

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
1. Use the `samplesheet.csv` emitted by Stage 0 (`<project>/data/fastq/samplesheet.csv` or `<project>/data/fetchngs/ngs/samplesheet/samplesheet.csv`), or prepare one manually (leave `fastq_2` empty for single-end; use `auto` if strandedness is unknown):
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

## `nf-core/workflows/smrnaseq`

### When to Use
- Inputs are small RNA-seq / miRNA-seq `FASTQ` files requiring adapter trimming, optional UMI deduplication (`with_umi: true`), miRBase or MirGeneDB mature/hairpin quantification, `mirtop` isomiR matrices, `miRTrace` QC, or `miRDeep2` novel miRNA discovery.

### How to Use
```text
1. wrapper_inspect(id="nf-core/workflows/smrnaseq")
2. wrapper_plan_run / wrapper_run:
   - input: "<project>/samplesheet.csv"      # columns: sample,fastq_1 (optional fastq_2)
   - fasta: "<project>/references/genome/genome.fa"
   - mirtrace_species: "hsa"                 # 3-letter species code (hsa, mmu, rno, ...)
   - outdir: "<project>/results/nfcore_smrnaseq"
   # Optional library-kit profiles: illumina, nextflex, nextflex_v4, qiaseq, cats
```
Verify `mirna_quant/mirtop/mirna.tsv` (features × samples raw counts, ready for `rnaseq-de-enrichment` DESeq2/edgeR) and `mirtrace/` QC reports after `wrapper_wait`. **Matrix orientation & scale warning**: `mirna_quant/edger_qc/mature_counts.csv` is written **transposed** (samples × miRNAs via `write.csv(t(data))`) and must be transposed back before DESeq2/edgeR; never pass `mature_normalized_CPM.txt` or `mature_logtpm.csv` (which is `log10(CPM + 0.001)`, not true TPM) as raw counts.

---

## `nf-core/workflows/nanoseq`

### When to Use
- Inputs are Oxford Nanopore (ONT) long-read `cDNA` or `directRNA` (or `DNA`) FASTQ/BAM files requiring `minimap2`/`graphmap2` spliced alignment, `Bambu` or `StringTie2` full-length isoform quantification + DESeq2/DEXSeq, `JAFFAL` RNA fusion calling, or `Nanopolish`/`xPore`/`m6Anet` directRNA modification detection.

### How to Use
```text
1. wrapper_inspect(id="nf-core/workflows/nanoseq")
2. wrapper_plan_run / wrapper_run:
   - input: "<project>/samplesheet.csv"      # 6 columns: group,replicate,barcode,input_file,fasta,gtf
   - protocol: "cDNA"                        # 'DNA', 'cDNA', or 'directRNA'
   - skip_demultiplexing: true               # set false + barcode_kit + input_path for multiplexed reads
   - quantification_method: "bambu"          # 'bambu' or 'stringtie2' (DNA requires skip_quantification: true)
   - outdir: "<project>/results/nfcore_nanoseq"
```
Verify `bambu/counts_gene.txt`, `bambu/counts_transcript.txt`, `bambu/extended_annotations.gtf` (or `stringtie2/featureCounts/*`), `jaffal/*`, `rna_modifications/*`, and `multiqc/*/multiqc_report.html` after `wrapper_wait`. **Matrix & scope warnings**: (1) `bambu/counts_gene.txt` (`GENEID\t<sample>...`) and `bambu/counts_transcript.txt` (`TXNAME\tGENEID\t<sample>...`, **two** leading ID columns) contain **floating-point EM expected counts**, not pre-rounded integers—always `round()` counts to integers (and drop the extra `GENEID` column for transcript-level matrices) before passing them to `rnaseq-preprocess` / `rnaseq-de-enrichment` (DESeq2/edgeR). (2) `rna_modifications/{nanopolish,xpore,m6anet}` reports **directRNA epitranscriptomic m6A** calls—do **not** route these outputs into `plugin:methylation`, which is strictly for DNA 5mC CpG methylation (`Bismark`/`MethylDackel`/Illumina arrays).

---

## `nf-core/workflows/rnafusion`

### When to Use
- Gene fusion detection is requested on bulk short-read RNA-seq FASTQs (cancer fusion discovery, chimeric transcript validation).

### How to Use
```text
1. wrapper_inspect(id="nf-core/workflows/rnafusion")
2. wrapper_plan_run / wrapper_run:
   - input: "<project>/samplesheet.csv"              # CSV: sample,fastq_1,fastq_2,strandedness
   - tools: "arriba,starfusion"                      # required: comma-delimited callers (e.g. arriba,starfusion,fusioncatcher)
   - genomes_base: "<project>/references/rnafusion"  # local reference bundle (recommended for offline/HPC runs)
   - outdir: "<project>/results/rnafusion"
```
Verify consensus fusion reports and caller outputs in `outdir` after `wrapper_wait`.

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
