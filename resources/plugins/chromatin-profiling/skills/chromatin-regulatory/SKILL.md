---
name: chromatin-regulatory
description: >-
  Bulk chromatin cis-regulatory analysis in R/Bioconductor: GC-matched known
  transcription factor motif enrichment using Biostrings PWM scanning and
  one-sided Fisher exact tests (chip_motif), and ROSE super-enhancer stitching
  with optional TSS exclusion and tangent-inflection SE vs TE ranking
  (chip_super_enhancer).
phi:
  environment: plugin:chromatin-profiling
  tools: ./tools.yaml
  attachTo:
    - ChromatinProfiling
---

# Role & Scope

Perform downstream cis-regulatory element analysis on called or differential chromatin peaks: known transcription factor motif enrichment against a GC-matched genomic background (`chip_motif.R`) and Young-lab ROSE super-enhancer calling (`chip_super_enhancer.R`). Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard scripts directly from the plugin. Whenever custom motif panels, specialized background matching, or bespoke figures are needed, copy the script and `../../../lib/_common.R` into `<project>/scripts/`, adapt the workspace copy, and never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `chip_motif.R` | Both-strand `Biostrings::PWM` TF motif enrichment vs 5-bin GC-matched background | [Usage](#chip_motifr) |
| `chip_super_enhancer.R` | ROSE enhancer stitching (12.5 kb), TSS exclusion & tangent inflection SE vs TE calling | [Usage](#chip_super_enhancerr) |

---

## `chip_motif.R`

### When to Use
- Identify enriched known TF binding motifs inside called peaks or differential binding regions using a reference genome FASTA (`--fasta`).
- Uses the curated 20-TF vertebrate JASPAR core PFM panel by default, or any user-supplied `.jaspar`/`.pfm`/MEME motif file via `--motifs_file`.

### How to Use
```bash
Rscript ./scripts/chip_motif.R \
  --input results/diff_peaks.bed \
  --fasta ref/genome.fa \
  --window 200 --min_score 80% --fdr 0.05 \
  --motif_output results/motif_enrichment.tsv \
  --figures_dir results/figures
```
Verify `n_peaks_scanned`, `n_background`, `n_significant`, `top_motifs`, and `motif-enrichment-dotplot.png`.

---

## `chip_super_enhancer.R`

### When to Use
- Identify Super-Enhancers (SE) vs Typical Enhancers (TE) from H3K27ac, BRD4, or MED1 enhancer peaks.
- Provide `--gtf`, `--txdb`, or `--tss_bed` to exclude promoter peaks within `±tss_exclude_bp` (default `2500` bp) before stitching constituent enhancers within `stitch_distance` (default `12500` bp).

### How to Use
```bash
Rscript ./scripts/chip_super_enhancer.R \
  --input data/H3K27ac.narrowPeak \
  --gtf ref/genes.gtf \
  --stitch_distance 12500 --tss_exclude_bp 2500 \
  --se_output results/super_enhancers.tsv \
  --figures_dir results/figures
```
Verify `n_super_enhancers`, `n_typical_enhancers`, `signal_cutoff`, `super_enhancers.tsv`, `super_enhancers.bed`, and `super-enhancer-hockeystick.png`.

---

# Pitfalls & Troubleshooting

- **Motif enrichment is sequence prediction, not confirmed in vivo TF binding**: Never claim a PWM hit proves physical TF occupancy without orthogonal ChIP/CUT&RUN or footprinting evidence. The built-in library is a curated 20-TF vertebrate core JASPAR panel; pass `--motifs_file` with a full JASPAR/MEME library for comprehensive screening.
- **Chromosome naming mismatch**: Ensure peak `seqnames` (`chr1` vs `1`) match FASTA headers before running `chip_motif.R`.
- **De novo motif discovery**: `chip_motif.R` performs known-motif PWM enrichment; de novo discovery (`HOMER`, `MEME-ChIP`) is external.
- **ROSE TSS exclusion & signal column**: Classic ROSE stitches within 12.5 kb and excludes promoter peaks within ±2.5 kb of annotated TSS; omitting `--gtf`/`--txdb`/`--tss_bed` skips promoter exclusion (disclosed in `notes`). `narrowPeak`/`broadPeak` carry `signalValue` or `score`; plain 3-column BED files fall back to peak width weighting, which is also noted in `notes` and should be disclosed.
