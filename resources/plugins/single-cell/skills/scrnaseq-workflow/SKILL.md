---
name: scrnaseq-workflow
description: >-
  Orchestrate upstream single-cell RNA-seq raw-read processing via Nextflow
  wrappers (public 10x/SRA FASTQ downloading via local/modules/sra-fastq-fetch
  or nf-core/workflows/fetchngs, reference genome provisioning via
  local/modules/reference-genome-fetch, and FASTQ alignment/UMI quantification
  via nf-core/workflows/scrnaseq) and route count matrices or .h5ad objects to
  scrnaseq-preprocess, scrnaseq-annotation-dge, or scrnaseq-downstream.
phi:
  attachTo:
    - SingleCell
---

# Role & Scope

You orchestrate upstream scRNA-seq raw-read processing (`Accession` → `FASTQ` → reference genome + 10x / STARsolo / Cell Ranger UMI count matrices or `.h5ad`) via Nextflow wrappers, then hand off verified outputs to the three focused Scanpy skills (`scrnaseq-preprocess`, `scrnaseq-annotation-dge`, `scrnaseq-downstream`).

# Wrappers & Downstream Handoff

| Wrapper / Target | Purpose | Jump |
| --- | --- | --- |
| `local/modules/sra-fastq-fetch` | Resumable multi-mirror 10x/SRA FASTQ download (`include_technical: true`, automatic 8–10 bp `I1` index-read skip, `scrnaseq` `samplesheet.csv`) | [Usage](#stage-0-public-single-cell-fastq-download) |
| `nf-core/workflows/fetchngs` | Per-run HPC fan-out download (`download_method: "sratools"` for 3-file 10x runs, `--skip_download` preview, or `--dbgap_key`) | [Usage](#stage-0-public-single-cell-fastq-download) |
| `local/modules/reference-genome-fetch` | Fetch standardized FASTA & GTF (GENCODE `hg38`/`mm10` or NCBI `GCF_*`) | [Usage](#localmodulesreference-genome-fetch) |
| `nf-core/workflows/scrnaseq` | FASTQ QC, barcode/UMI processing & alignment (`STARsolo`, `Cell Ranger`, `alevin-fry`, `kallisto`) | [Usage](#nf-coreworkflowsscrnaseq) |
| Downstream Skills | `scrnaseq-preprocess` → `scrnaseq-annotation-dge` → `scrnaseq-downstream` | [Routing](#downstream-routing) |

---

## Stage 0: Public Single-Cell FASTQ Download

### When to Use
- Starting from public `GSE*`, `GSM*`, `PRJNA*`, `SRP*`, or `SRR*` accessions where raw 10x/Drop-seq/Smart-seq `FASTQ.gz` reads are required.
- Prefer `local/modules/sra-fastq-fetch` for 10x Chromium SRA runs: it passes `--include-technical` during `.sra` conversion and automatically skips short `≤14 bp` `I1` sample-index files so `fastq_1` (barcode + UMI `R1`) and `fastq_2` (cDNA `R2`) pair accurately. Use `nf-core/workflows/fetchngs` (`download_method: "sratools"`) for large HPC Slurm cohorts or dbGaP datasets.

### How to Use
```text
1. wrapper_inspect(id="local/modules/sra-fastq-fetch")
2. wrapper_plan_run / wrapper_run:
   - accessions: "GSE123456"
   - target_pipeline: "scrnaseq"
   - include_technical: true
   - sample_id_by: "sample"
   - outdir: "<project>/data/fastq"
```

---

## `local/modules/reference-genome-fetch`

### When to Use
- Reference genome `FASTA` or `GTF` is missing before running `nf-core/workflows/scrnaseq`.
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
Verify `genome.fa` and `genes.gtf` exist in `outdir` after `wrapper_wait`.

---

## `nf-core/workflows/scrnaseq`

### When to Use
- Inputs are raw single-cell `FASTQ` files (10x Chromium v2/v3, Smart-seq, Drop-seq, etc.) requiring barcode extraction, UMI deduplication, alignment, and cell-by-gene count matrix generation.
- Run `compute-preflight` (`scripts/check_resources.py`) first whenever raw FASTQ exceeds 5 GB.

### How to Use
1. Use the `samplesheet.csv` emitted by Stage 0 (`<project>/data/fastq/samplesheet.csv`) or prepare `samplesheet.csv` manually:
   ```csv
   sample,fastq_1,fastq_2,expected_cells
   CTRL_1,/data/CTRL_1_R1.fastq.gz,/data/CTRL_1_R2.fastq.gz,5000
   TRT_1,/data/TRT_1_R1.fastq.gz,/data/TRT_1_R2.fastq.gz,5000
   ```
2. Inspect and launch the wrapper:
   ```text
   1. wrapper_inspect(id="nf-core/workflows/scrnaseq")
   2. wrapper_plan_run / wrapper_run:
      - input: "<project>/samplesheet.csv"
      - fasta: "<project>/references/genome/genome.fa"
      - gtf: "<project>/references/genome/genes.gtf"
      - protocol: "10XV3"
      - aligner: "starsolo"
      - outdir: "<project>/results/nfcore_scrnaseq"
   ```
Verify filtered feature-barcode matrices (`filtered_feature_bc_matrix/` or `*.h5ad`) exist after `wrapper_wait`.

---

## Downstream Routing

Once count matrices or `.h5ad` files exist, hand off with exact file paths, species (`^MT-` human vs `^mt-` mouse), and metadata column names (`sample_col`, `batch_key`, `condition_col`):

- **Inspection, QC, Scrublet doublets, cell cycle, DimRed, Harmony/ComBat integration & Leiden clustering** (NBIS Labs 01–04) → `scrnaseq-preprocess`
- **Cluster markers, condition DGE, marker-panel/ingest cell typing, gene-set scoring/ORA & MSigDB/OmniPath fetching** (NBIS Labs 05–06) → `scrnaseq-annotation-dge`
- **PAGA/DPT trajectory, pseudobulk DE handoff, replicate composition DA, L-R communication & TF regulons** (NBIS Lab 07 + systems downstream) → `scrnaseq-downstream`
