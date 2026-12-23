---
name: scatac-workflow
description: >-
  Orchestrate upstream single-cell ATAC-seq raw-read processing and genome
  reference provisioning via wrappers (local/modules/reference-genome-fetch,
  nf-core/modules/cellrangeratac-count) and route fragment files, peak matrices, or
  .h5ad objects to scatac-preprocess, scatac-peaks-annotation, or
  scatac-regulatory.
phi:
  attachTo:
    - SingleCellAtac
---

# Role & Scope

You orchestrate upstream scATAC-seq reference provisioning (`FASTA`, `GTF`, `chrom.sizes`) and raw `FASTQ` alignment (`fragments.tsv.gz` / peak matrices) via wrappers, then hand off verified outputs to the three focused SnapATAC2 skills (`scatac-preprocess`, `scatac-peaks-annotation`, `scatac-regulatory`).

# Wrappers & Downstream Handoff

| Wrapper / Target | Purpose | Jump |
| --- | --- | --- |
| `local/modules/reference-genome-fetch` | Fetch aligned `genome.fa`, `.fai`, `chrom.sizes`, and `genes.gtf` (`hg38`/`mm10` or NCBI `GCF_*`) | [Usage](#localmodulesreference-genome-fetch) |
| `nf-core/modules/cellrangeratac-count` | 10x Cell Ranger ATAC `FASTQ` alignment, barcode processing & `fragments.tsv.gz` generation (plus `nf-core/modules/cellrangeratac-mkref` / `nf-core/modules/cellrangeratac-mkfastq`) | [Usage](#nf-coremodulescellrangeratac-count) |
| Downstream Skills | `scatac-preprocess` → `scatac-peaks-annotation` → `scatac-regulatory` | [Routing](#downstream-routing) |

---

## `local/modules/reference-genome-fetch`

### When to Use
- Reference genome `FASTA` (required for `scatac_motif.py`), `GTF` (for TSSe and gene activity), or `chrom.sizes` is missing locally.

### How to Use
```text
1. wrapper_inspect(id="local/modules/reference-genome-fetch")
2. wrapper_plan_run / wrapper_run:
   - preset: "hg38"          # or "mm10"; omit and set ncbi_query for non-human/mouse
   - chr_style: "auto"
   - primary_only: true
   - outdir: "<project>/references/genome"
```
Verify `genome.fa`, `chrom.sizes`, and `genes.gtf` exist in `outdir` after `wrapper_wait`.

---

## `nf-core/modules/cellrangeratac-count`

### When to Use
- Inputs are raw 10x Chromium scATAC `FASTQ` files requiring alignment and `fragments.tsv.gz` generation.
- Run `compute-preflight` (`scripts/check_resources.py`) first whenever raw `FASTQ` exceeds 5 GB.

### How to Use
```text
1. wrapper_inspect(id="nf-core/modules/cellrangeratac-count")
2. wrapper_plan_run / wrapper_run with FASTQ directory, Cell Ranger ATAC reference, and outdir.
```
Verify `fragments.tsv.gz` (and `.tbi` index) exists after `wrapper_wait`.

---

## Downstream Routing

Once `fragments.tsv.gz`, peak matrices, or `.h5ad` objects exist, hand off with exact file paths, confirmed genome build (`hg38`/`mm10`), and batch/sample columns:

- **Import, TSSe/fragment QC, Scrublet doublets, tile matrix, spectral embedding, Leiden & Harmony/MNN integration** → `scatac-preprocess`
- **Per-cluster MACS3 peaks, consensus peak matrix, DAR markers, gene activity & scRNA label transfer** → `scatac-peaks-annotation`
- **TF motif enrichment, chromVAR-style TF deviations & cis peak-to-gene linkage** → `scatac-regulatory`
