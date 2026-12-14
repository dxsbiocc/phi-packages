# Changelog — chromatin-profiling

## 1.0.0 (2026-12-14)

- Refactored `chromatin-profiling` into the strict R/Bioconductor 4-skill architecture matching `bulk-rna-seq` and `metabolomics`:
  - `skills/chromatin-workflow`: pure orchestrator skill (no scripts, no `tools.yaml`, no `phi.environment`).
  - `skills/chromatin-preprocess`: `chip_inspect.R`, `chip_qc.R`, `chip_consensus.R`, `chip_count.R` with `tools.yaml`.
  - `skills/chromatin-diff-annotation`: `chip_diff.R`, `chip_annotate.R`, `chip_visualize.R` with `tools.yaml`.
  - `skills/chromatin-regulatory`: `chip_motif.R`, `chip_super_enhancer.R` with `tools.yaml`.
- Consolidated shared helpers and inlined ENCODE v2 `hg38`/`mm10` blacklists into `lib/_common.R`.
- Flattened environment specs to `environments/environment.yml` and `environments/r.yaml` pinned to the unified `phi-r` triplet (`r: "4.5.3"`, `bioconductor: "3.22"`, CRAN snapshot `2026-12-01`).
- Removed legacy fragment library (`assets/fragments/`), report adapters (`scripts/reports/`), `build_notebook.py`, `_fragments.R`, and `env_probe.R`.

## 0.4.0 (2026-12-09)

- Rename the private environment to the plugin's full name (`chip` → `chromatin-profiling`); skills and agents now reference `plugin:chromatin-profiling`.

## 0.3.1 (2026-12-08)

- Redesign plugin `icon.svg` with a unified transparent-background style and visualization-plugin palette for light/dark mode consistency.

## 0.3.0 (2026-11-28)

- Added cross-platform sliding-window broad-mark differential engine `chip_diff --method window_edger` (`Rsamtools + GenomicRanges + edgeR` QL + Simes region merging).
- Added TF motif enrichment tool `chip_motif` (`Biostrings::PWM` both-strand scanning + 5-bin GC-matched background + one-sided Fisher exact test + curated 20-TF JASPAR core PFM panel).

## 0.2.0 (2026-11-27)

- Added ROSE super-enhancer calling (`chip_super_enhancer`) with optional TSS exclusion, 12.5 kb stitching, and normalized tangent inflection ranking.

## 0.1.0 (2026-11-20)

- Initial release of bulk ChIP-seq / CUT&Tag / CUT&RUN downstream R/Bioconductor plugin.
