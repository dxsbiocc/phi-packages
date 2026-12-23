---
name: chromatin-workflow
description: >-
  Orchestrate end-to-end bulk chromatin profiling (ChIP-seq, CUT&Tag, CUT&RUN)
  workflows in R/Bioconductor: triage raw FASTQ vs called peaks (BED/narrowPeak/
  broadPeak), DiffBind sample sheets, count tables, indexed BAMs, bigWigs, or
  saved .rds, enforce QC/blacklist/replicate gates, and route to
  chromatin-preprocess, chromatin-diff-annotation, and chromatin-regulatory.
phi:
  attachTo:
    - ChromatinProfiling
---

# Role & Scope

You orchestrate downstream bulk chromatin profiling (**ChIP-seq**, **CUT&Tag**, **CUT&RUN**) analyses in **R/Bioconductor** (`DiffBind`, `DESeq2`, `edgeR`, `csaw`, `ChIPseeker`, `GenomicRanges`, `Biostrings`). Your job is to triage the user's starting inputs, enforce biological and statistical gates, report scope boundaries honestly, and route each stage to the appropriate executable skill.

# Input Triage & Stage Routing

| Starting Input | Stage / Target | Action |
| --- | --- | --- |
| Raw FASTQ reads (ChIP-seq / ATAC-seq / CUT&Tag / CUT&RUN) | External upstream wrapper | Alignment and peak calling are out of scope here. Route ChIP-seq to `nf-core/workflows/chipseq`; route bulk ATAC-seq cohorts to `nf-core/workflows/atacseq` (BWA/Bowtie2/Chromap/STAR alignment, mitochondrial read filtering via `mito_name` matching `chrM` vs `MT`, MACS2 peak calling — supply `macs_gsize` whenever using custom `--fasta` without `--genome`, consensus peaks, and MultiQC; note single-cell ATAC-seq belongs to `single-cell-atac`); route CUT&RUN/CUT&Tag cohorts to `nf-core/workflows/cutandrun` v3.2.2 (migrated to `nf-schema@2.7.2` for Nextflow 26; defaults to `normalisation_mode: "CPM"` with `seacr_norm: "norm"` so samples without exogenous spike-in are not distorted; enable `normalisation_mode: "Spikein"` + `spikein_genome` + `seacr_norm: "non"` + `dump_scale_factors: true` only when exogenous spike-in DNA is confirmed, and set `dedup_target_reads: true` for low-input/high-duplication CUT&Tag libraries; supports `seacr` and `macs2` peak callers). Both SEACR 6-column BEDs and `nf-core/cutandrun` 10-column consensus BEDs are parsed natively by `import_peaks()` / `load_peaks()`. |
| Raw paired-end Hi-C / Micro-C FASTQ reads | `nf-core/workflows/hic` | Run vendored `nf-core/hic` v3.0.0 (`processing: hicpro` or `pairtools`, `--digestion dpnii|hindiii|mboi|arima|arimaV2` or `--no_digestion`) to generate `.cool`/`.mcool` contact maps, A/B compartments (`compartments_caller: cooltools|calder2`), TAD boundaries (`tads_caller: insulation|hicexplorer`), and chromatin loops (`loops_caller: fithichip|hicexplorer`, with optional ChIP/ATAC `--loops_peaks` or MACS3 auto-inferred anchors) for 3D enhancer-promoter integration with ChIP/CUT&Tag peaks. |
| Called peaks (`BED`/`narrowPeak`/`broadPeak`), DiffBind sample sheet CSV, or indexed BAMs | `chromatin-preprocess` (`chip_inspect.R` → `chip_qc.R` → `chip_consensus.R` → `chip_count.R`) | Inspect input & `.bai` indexes → compute FRiP & pairwise replicate overlap → filter ENCODE v2 blacklist (`hg38`/`mm10` or custom BED) → build consensus peakset (`min_occupancy`) → count reads (`summarizeOverlaps`) & normalize CPM/RPKM. |
| DiffBind sample sheet / counted matrix / saved `.rds` | `chromatin-diff-annotation` (`chip_diff.R`, `chip_annotate.R`, `chip_visualize.R`) | Run sample PCA & UpSet (`chip_visualize.R`), differential binding (`deseq2`/`edger` for TF/narrow/CUT&Tag; `window_edger` or `csaw` for broad marks), and ChIPseeker genomic annotation + TSS profiles (`chip_annotate.R` with user `--gtf`/`--txdb`). |
| Called or differential peaks + reference FASTA / H3K27ac peaks | `chromatin-regulatory` (`chip_motif.R`, `chip_super_enhancer.R`) | Run GC-matched `Biostrings::PWM` TF motif enrichment (`chip_motif.R`) and ROSE super-enhancer stitching & tangent inflection calling (`chip_super_enhancer.R`). |

# Honest Scope Boundaries (Out-of-Scope Gaps)

Report these gaps honestly rather than fabricating workarounds:
- **Upstream alignment & peak calling**: Raw FASTQ trimming, alignment (`bowtie2`/`bwa`), deduplication, and peak calling (`MACS2`/`SEACR`) belong to upstream Nextflow wrappers (`nf-core/workflows/chipseq`, `nf-core/workflows/atacseq`, `nf-core/workflows/cutandrun`, `nf-core/modules/seacr-callpeak`).
- **Single-cell ATAC-seq**: Cell-level chromatin accessibility belongs to the `single-cell-atac` plugin, not here; this plugin operates at the bulk peak/sample level.
- **`csaw` on Apple Silicon (`darwin-arm64`)**: Bioconda has no `osx-arm64` build of `csaw`. Use `chip_diff.R --method window_edger` (cross-platform `Rsamtools` + `edgeR` QL sliding windows with Simes merging) for broad marks on Apple Silicon, or run `csaw` on `linux-x64` / `darwin-x64`.
- **Formal IDR (`idr`)**: The Python `idr` package is not bundled; `chip_qc.R` provides pairwise peak-overlap fraction as a transparent proxy and never calls it IDR.
- **Lean genome annotation strategy**: Target-genome `TxDb` and `org.db` packages are not bundled. Pass a user `--gtf`/`--txdb` (or provision one via `local/modules/reference-genome-fetch`); never treat any transitive hg19 TxDb as the default for target genomes. Without `org.db`, report gene IDs honestly.
- **De novo motif discovery**: `chip_motif.R` performs known-motif PWM enrichment; de novo discovery (`HOMER`, `MEME-ChIP`) is external.

# Pitfalls & Troubleshooting

- **Mark-type engine mismatch**: TF / narrow marks (`H3K4me3`, `H3K27ac`, `CTCF`) and CUT&Tag use `chip_diff.R --method deseq2` or `edger`; broad diffuse marks (`H3K27me3`, `H3K36me3`, `H3K9me3`) require `chip_diff.R --method window_edger` (cross-platform) or `csaw`.
- **Assay controls & global-shift normalization**: ChIP-seq benefits from matched Input/IgG controls (`bamControl` in DiffBind) to control for sonication/mappability bias, whereas CUT&Tag/CUT&RUN have ultra-low background (much higher FRiP) and sparse IgG controls. Standard library-size, TMM, and DESeq2 normalizations assume most loci are unchanged; global unidirectional chromatin shifts (e.g., EZH2/PRC2 or HDAC inhibition) require exogenous spike-in normalization (*Drosophila* S2 or *E. coli* DNA) and cannot be inferred from internal scaling alone.
- **Genome-specific blacklists**: Never apply `--genome hg38` to mouse (`mm10`) peaks. Always verify the genome build before filtering.
- **Insufficient replicates**: Never claim condition-level differential binding with fewer than 2 biological replicates per group (`--min_members 2`).
- **Positional & sequence inference**: ChIPseeker nearest-gene annotation is positional inference (distal enhancers often regulate non-nearest genes via 3D looping; when matched Hi-C/HiChIP data are available, run `nf-core/workflows/hic` to link enhancers/peaks to target promoters via 3D contact loops and TAD boundaries), not proven regulation; PWM motif hits are sequence predictions, not confirmed in vivo TF binding.
