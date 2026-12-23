# chromatin-profiling

Bulk chromatin profiling (**ChIP-seq**, **CUT&Tag**, **CUT&RUN**) downstream analysis plugin in **R/Bioconductor** (`plugin:chromatin-profiling`, tool prefix `chip_`). Operates at the **bulk peak/sample** level (single-cell ATAC-seq belongs to `single-cell-atac`) starting from called peaks (`BED`/`narrowPeak`/`broadPeak`), DiffBind sample sheets, count tables, indexed BAMs, bigWigs, or saved `.rds` objects.

## Architecture (4 Focused Skills)

- `skills/chromatin-workflow`: Pure orchestrator skill (input triage, mark-type engine selection, QC/annotation gates, honest scope boundaries).
- `skills/chromatin-preprocess`: Input inspection (`chip_inspect.R`), FRiP & replicate overlap QC with ENCODE v2 blacklist filtering (`chip_qc.R`), consensus peakset + UpSet (`chip_consensus.R`), and `summarizeOverlaps` read counting + CPM/RPKM normalization (`chip_count.R`).
- `skills/chromatin-diff-annotation`: Differential binding via DiffBind (`deseq2`/`edger`), `csaw` (`linux-x64`/`darwin-x64`), and cross-platform `window_edger` (`chip_diff.R`), spike-in calibrated differential binding (`chip_spikein_diff.R`), ChIPseeker genomic annotation & TSS coverage profiles (`chip_annotate.R`), and log-normalized sample PCA & UpSet (`chip_visualize.R`).
- `skills/chromatin-regulatory`: GC-matched `Biostrings::PWM` known TF motif enrichment (`chip_motif.R`) and ROSE super-enhancer stitching & tangent-inflection calling (`chip_super_enhancer.R`).
- `lib/_common.R`: Shared CLI parsing, JSON envelope & `.phi-artifact.json` provenance sidecars, inlined ENCODE v2 `hg38`/`mm10` blacklists, and reusable peak/BAM/consensus/counting helpers.

## Environment

- `environments/environment.yml`: Conda/Bioconda spec (`name: chromatin-profiling`, R 4.5 + DiffBind, csaw [darwin-x64/linux-x64], ChIPseeker, DESeq2, edgeR, GenomicRanges, GenomicAlignments, Rsamtools, rtracklayer, GenomicFeatures, txdbmaker, Biostrings, ComplexHeatmap, ggplot2, ragg, ggupset).
- `environments/r.yaml`: Unified `phi-r` spec (`r: "4.5.3"`, `bioconductor: "3.22"`, `platforms: [darwin-arm64, win-x64]`, immutable Posit Package Manager snapshot `2026-12-01` + `dl.omicsagent.cn/r-gapfill`).

## Scope Boundaries

- **Upstream alignment & peak calling** belong to `nf-core/workflows/chipseq`, `nf-core/workflows/cutandrun`, or `nf-core/modules/seacr-callpeak`.
- **Broad marks on Apple Silicon (`darwin-arm64`)**: `csaw` has no `osx-arm64` bioconda build; use `chip_diff.R --method window_edger` for cross-platform sliding-window differential binding.
- **Lean genome annotation**: Target-genome `TxDb` and `org.db` are not bundled; pass `--gtf` or `--txdb` (or provision via `local/modules/reference-genome-fetch`).
- **IDR & de novo motifs**: Pairwise overlap fraction is a transparent proxy (not formal IDR); `chip_motif.R` performs known-motif PWM scanning rather than de novo discovery.
