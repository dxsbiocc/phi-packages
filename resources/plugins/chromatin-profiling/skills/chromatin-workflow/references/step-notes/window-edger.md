# Cross-Platform Sliding-Window Differential Chromatin (`window_edger`)

## Principle

Peak-free sliding-window differential binding implemented natively with
`Rsamtools` + `GenomicRanges` + `edgeR` quasi-likelihood (QL):

1. Tiles reference chromosomes from BAM headers (`window_width`, default 2,000 bp for broad marks like H3K27me3/H3K36me3) and optionally removes blacklist overlaps.
2. Counts fragments directly from indexed BAMs and filters low-background windows.
3. Normalizes with TMM (`edgeR::calcNormFactors`), fits `glmQLFit` + `glmQLFTest`, merges adjacent windows, and combines window $p$-values via Simes' method + BH FDR.

## When to use

- **Broad marks (`H3K27me3`, `H3K9me3`, `H3K36me3`) on Apple Silicon (`darwin-arm64`)**: `csaw` has no `osx-arm64` bioconda build, so `chip_diff --method window_edger` provides a zero-dependency cross-platform replacement without leaving `plugin:chromatin-profiling`.
- **Peakless / threshold-free comparisons**: avoids merging asymmetric peaks into overly wide consensus intervals.
