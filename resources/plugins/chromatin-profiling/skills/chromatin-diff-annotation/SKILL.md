---
name: chromatin-diff-annotation
description: >-
  Bulk ChIP-seq, CUT&Tag, and CUT&RUN differential binding, genomic annotation,
  and exploratory visualization in R/Bioconductor: DiffBind (DESeq2/edgeR),
  csaw, and cross-platform Rsamtools+edgeR QL sliding windows (chip_diff),
  ChIPseeker genomic feature distribution and TSS coverage profiles
  (chip_annotate), and log-normalized sample PCA / peak UpSet plots
  (chip_visualize).
phi:
  environment: plugin:chromatin-profiling
  tools: ./tools.yaml
  attachTo:
    - ChromatinProfiling
---

# Role & Scope

Quantify differential chromatin binding between biological conditions (narrow/TF peaks via DiffBind DESeq2/edgeR, or broad/diffuse domains via `window_edger` / `csaw`), annotate peaks to genomic features and TSS profiles via ChIPseeker using user-provided target-genome references, and inspect sample structure via PCA and UpSet plots. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard scripts directly from the plugin. Whenever custom contrast matrices, multi-factor designs, or bespoke figures are needed, copy the script and `../../lib/_common.R` into `<project>/scripts/`, adapt the workspace copy, and never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `chip_diff.R` | Differential binding via DiffBind (`deseq2`/`edger`), `csaw`, or cross-platform `window_edger` | [Usage](#chip_diffr) |
| `chip_annotate.R` | ChIPseeker genomic feature annotation, nearest-gene TSS distance, TSS profile & heatmap | [Usage](#chip_annotater) |
| `chip_spikein_diff.R` | Exogenous spike-in ChIP-Rx / CUT&RUN / CUT&Tag differential binding (`edgeR` QL + TMM global-shift audit) | [Usage](#chip_spikein_diffr) |
| `chip_visualize.R` | Sample PCA on log2-normalized peak counts and peak-overlap UpSet plot | [Usage](#chip_visualizer) |

---

## `chip_diff.R`

### When to Use
- **TF / narrow marks (H3K4me3, H3K27ac, CTCF) and CUT&Tag**: use `--method deseq2` (conservative default) or `--method edger` (more sensitive with few replicates).
- **Broad histone marks (H3K27me3, H3K36me3, H3K9me3)**: use `--method window_edger` (cross-platform `Rsamtools` + `edgeR` QL sliding windows with Simes region merging; works on Apple Silicon, macOS, Linux, and Windows) or `--method csaw` (available on `linux-x64` / `darwin-x64`).

### How to Use
```bash
# Narrow-mark / TF differential binding (DiffBind + DESeq2)
Rscript ./scripts/chip_diff.R \
  --input data/samplesheet.csv \
  --method deseq2 \
  --genome hg38 \
  --fdr 0.05 --lfc 1.0 \
  --output results/diff_dba.rds \
  --figures_dir results/figures

# Broad-mark sliding-window differential binding (cross-platform)
Rscript ./scripts/chip_diff.R \
  --input data/samplesheet.csv \
  --method window_edger \
  --window_width 2000 --window_spacing 2000 \
  --fdr 0.05 \
  --output results/diff_windows.rds \
  --figures_dir results/figures
```
Verify `method`, `n_tested` / `n_regions`, `n_significant`, `table`, and MA plot in stdout JSON.

---

## `chip_annotate.R`

### When to Use
- Annotate called peaks, consensus peaks, or differential regions to promoters, exons, introns, and intergenic regions, and generate TSS coverage profiles + peak heatmaps.
- **Lean annotation strategy**: always pass `--gtf genes.gtf` or `--txdb genome.sqlite`. Never rely on any bundled hg19 TxDb as a default for target genomes.

### How to Use
```bash
Rscript ./scripts/chip_annotate.R \
  --input results/consensus.rds \
  --gtf ref/genes.gtf \
  --tss_upstream 3000 --tss_downstream 3000 \
  --output results/annotated.rds \
  --figures_dir results/figures
```
Verify `n_peaks`, `annotation_source`, `feature_distribution`, `gene_symbols`, and `annotation.csv`.

---

## `chip_visualize.R`

### When to Use
- Inspect whether PC1/PC2 separates biological conditions or tracks batch/depth nuisances, and visualize shared vs sample-private peaks with an UpSet plot.

### How to Use
```bash
Rscript ./scripts/chip_visualize.R \
  --input results/counts.csv \
  --sample_sheet data/samplesheet.csv \
  --normalize_method libsize \
  --figures_dir results/figures
```
Verify `pca.variance_explained` and `sample-pca.png` (and `peak-upset.png` when running from peaks + BAMs / sample sheet rather than a pre-computed count table).

---

# Pitfalls & Troubleshooting

- **Choosing the wrong engine for broad marks**: Peak-based DiffBind can split or miss diffuse changes in H3K27me3/H3K36me3/H3K9me3. Use `--method window_edger` (cross-platform) or `--method csaw` (`linux-x64`/`darwin-x64`).
- **Global shifts & spike-in normalization**: DiffBind (DESeq2/edgeR), `window_edger` (TMM), and `csaw` assume balanced changes across most loci; for global unidirectional depletion/gain (e.g., EZH2/PRC2 or HDAC inhibitor treatment), run `chip_spikein_diff.R` with exogenous spike-in read counts or precomputed ChIP-Rx scale factors (which also runs an internal TMM audit to quantify `global_lfc_shift` and `n_sign_flipped_by_tmm`).

---

## `chip_spikein_diff.R`

### When to Use
- Global unidirectional chromatin shifts (e.g., EZH2/PRC2, HDAC, BET, or KDM inhibition) where exogenous spike-in chromatin (*Drosophila* S2 ChIP-Rx or *E. coli* CUT&RUN/CUT&Tag) was added.

### How to Use
```bash
Rscript ./scripts/chip_spikein_diff.R \
  --counts results/peak_counts.tsv \
  --metadata data/sample_metadata.tsv \
  --sample_col sample --group_col condition \
  --spikein_col spikein_reads --spikein_mode reads \
  --case Drug --control DMSO \
  --fdr 0.05 --lfc 0.5 \
  --output_dir results/spikein_diff
```
Verify `global_lfc_shift`, `n_gained_spikein`, `n_lost_spikein`, `n_sign_flipped_by_tmm`, `n_rescued_by_spikein`, and `spikein_vs_tmm_ma.png` in stdout JSON.
- **Missing replicates**: Differential binding requires at least `--min_members 2` biological replicates per condition; never make condition-level claims from $n=1$.
- **Annotation is positional inference**: ChIPseeker nearest-gene assignment does not prove causal enhancer-gene regulation (distal enhancers frequently loop to non-nearest promoters; 3D chromatin/eQTL/CRISPR evidence is required). Report missing `org.db` gene symbols honestly rather than guessing.
