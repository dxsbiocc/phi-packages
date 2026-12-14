---
name: chromatin-preprocess
description: >-
  Bulk ChIP-seq, CUT&Tag, and CUT&RUN preprocessing in R/Bioconductor: input
  triage and DiffBind DBA inspection (chip_inspect), per-sample FRiP and
  replicate overlap QC with ENCODE v2 blacklist filtering (chip_qc),
  reproducible consensus peakset construction with UpSet plot (chip_consensus),
  and summarizeOverlaps read counting with CPM/RPKM normalization (chip_count).
phi:
  environment: plugin:chromatin-profiling
  tools: ./tools.yaml
  attachTo:
    - ChromatinProfiling
---

# Role & Scope

Inspect bulk chromatin profiling inputs, audit enrichment quality (FRiP and replicate overlap), remove ENCODE blacklist artifacts, build a reproducible consensus peakset, and generate a counted affinity matrix for downstream differential binding and annotation. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard diagnostic and preprocessing scripts directly from the plugin. Whenever custom sample parsing or project-specific logic is needed, copy the script and `../../../lib/_common.R` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.R <skill_dir>/../../../lib/_common.R <project>/scripts/`), adapt the workspace copy, and never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `chip_inspect.R` | Triage peaks, DiffBind sample sheets, count matrices, BAMs, bigWigs, or `.rds` | [Usage](#chip_inspectr) |
| `chip_qc.R` | Compute per-sample FRiP, pairwise replicate peak overlap, and ENCODE blacklist filtering | [Usage](#chip_qcr) |
| `chip_consensus.R` | Build reproducible consensus peakset (`min_occupancy`) + overlap UpSet plot | [Usage](#chip_consensusr) |
| `chip_count.R` | Count reads over consensus peaks (`summarizeOverlaps` Union) + CPM/RPKM normalization | [Usage](#chip_countr) |

---

## `chip_inspect.R`

### When to Use
- Always run first on unfamiliar inputs to classify the input type (`peaks-dir`, `narrowpeak`, `broadpeak`, `bed`, `sample-sheet`, `count-table`, `bam-dir`, `bigwig`, `saved-object`, `annotation`), verify `.bai` index presence, and check sample sheet columns/conditions.

### How to Use
```bash
Rscript ./scripts/chip_inspect.R \
  --input data/samplesheet.csv \
  --output results/dba_init.rds
```
Verify `kind`, `samples`, `shape`, and `candidate_steps` in stdout JSON.

---

## `chip_qc.R`

### When to Use
- Run on peaks + indexed BAMs (or a DiffBind sample sheet with `Peaks` and `bamReads`) to measure FRiP and pairwise replicate overlap before building a consensus.
- Pass `--genome hg38` or `--genome mm10` to apply the inlined ENCODE v2 blacklist, or `--blacklist path/to/blacklist.bed` for another genome build.

### How to Use
```bash
Rscript ./scripts/chip_qc.R \
  --input data/samplesheet.csv \
  --genome hg38 \
  --paired_end true \
  --output results/qc_peaks.rds
```
Verify per-sample `frip` (ENCODE TF ChIP ideally > 1%; CUT&Tag typically higher), `reproducibility.replicate_pairs`, and `blacklist_removed`.

---

## `chip_consensus.R`

### When to Use
- Build the shared genomic region universe across samples by disjoining peaks, retaining intervals present in at least `--min_occupancy` samples (default `2`), and merging adjacent kept intervals.

### How to Use
```bash
Rscript ./scripts/chip_consensus.R \
  --input data/peaks_dir \
  --genome hg38 \
  --min_occupancy 2 \
  --output results/consensus.rds \
  --figures_dir results/figures
```
Verify `n_consensus`, `occupancy_per_sample`, `consensus.bed`, `occupancy.csv`, and `peak-upset.png`.

---

## `chip_count.R`

### When to Use
- Count aligned fragments over the consensus peakset (`summarizeOverlaps`, Union mode) and compute exploratory library-size CPM (`libsize`) or `rpkm` normalized matrices.
- When given a DiffBind sample sheet, also populates the DBA object via `DiffBind::dba.count`.

### How to Use
```bash
Rscript ./scripts/chip_count.R \
  --input data/samplesheet.csv \
  --genome hg38 \
  --min_occupancy 2 \
  --normalize_method libsize \
  --output results/counted_dba.rds
```
Verify `n_peaks`, `n_samples`, `library_sizes`, `counts.csv`, and `normalized_counts.csv`.

---

# Pitfalls & Troubleshooting

- **Genome-specific blacklists**: Never pass `--genome hg38` on mouse (`mm10`) data; passing the wrong build silently removes wrong loci. For non-hg38/mm10 genomes, supply `--blacklist custom.bed`.
- **Missing `.bai` indexes**: `chip_qc.R` and `chip_count.R` require coordinate-sorted, indexed BAMs (`.bai` beside each `.bam`). Run `samtools index` upstream before counting.
- **Overlap fraction is not IDR**: `chip_qc.R` reports pairwise peak overlap as a transparent reproducibility proxy; formal IDR (`idr`) is not bundled in this R environment.
- **Do not feed normalized counts to differential tests**: `normalized_counts.csv` is for PCA and exploration only; DESeq2, edgeR, and csaw normalize raw counts internally.
