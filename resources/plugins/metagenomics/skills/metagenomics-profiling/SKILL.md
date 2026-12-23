---
name: metagenomics-profiling
description: >-
  Downstream microbiome & metagenomic profiling in R/Bioconductor: project
  inspection, Kraken2/Bracken/MetaPhlAn report merging, Bioconductor decontam
  reagent decontamination, vegan/phyloseq alpha & beta diversity with marginal
  adonis2 PERMANOVA and betadisper PERMDISP, compositionally-aware MaAsLin2 /
  ANCOM-BC2 / ALDEx2 differential abundance, HUMAnN3 normalization, CLR igraph
  Zi-Pi keystone networks, leak-free ranger/pROC biomarker classification, and
  EasyMicrobiome-style composition plots.
phi:
  environment: plugin:metagenomics
  tools: ./tools.yaml
  attachTo:
    - Metagenomics
---

# Role & Scope

Execute **downstream** statistical & ecological microbiome analysis in R/Bioconductor (`plugin:metagenomics`). Full CLI flags live in [tools.yaml](tools.yaml); per-tool methodological notes live in [references/README.md](references/README.md).

> **Heavy Analysis Boundary (Use Wrappers)**: Public SRA/ENA/GEO ingestion (`local/modules/sra-fastq-fetch`, `nf-core/workflows/fetchngs`), raw FASTQ QC & host removal (`local/modules/kneaddata`), multi-classifier shotgun profiling (`nf-core/workflows/taxprofiler`), single-tool read classification (`nf-core/modules/kraken2-kraken2`, `nf-core/modules/metaphlan-metaphlan`, `nf-core/modules/humann3-humann`), 16S denoising (`nf-core/workflows/ampliseq`), MAG recovery (`nf-core/workflows/mag`), and LEfSe cladograms (`local/modules/lefse-format`, `local/modules/lefse-run`, `local/modules/lefse-cladogram`) run via Nextflow wrappers in `metagenomics-workflow`, not inside this skill.

**Workspace rule**: Run scripts directly from the plugin for standard analyses. Whenever you need custom contrasts, custom taxonomy parsing, or standalone reproducible project scripts, copy the script + `../../lib/_common.R` into `<project>/scripts/`, adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `mg_inspect.R` | Scan project directory for TaxPasta/Kraken2/Bracken/MetaPhlAn/HUMAnN/ASV/MAG files & recommend route | [Usage](#mg_inspectr) |
| `mg_merge.R` | Merge or filter TaxPasta, Kraken2, Bracken, or MetaPhlAn reports into `taxa × sample` matrix (`D..S/T`) | [Usage](#mg_merger) |
| `mg_decontam.R` | Bioconductor `decontam::isContaminant()` reagent/blank contaminant removal | [Usage](#mg_decontamr) |
| `mg_diversity.R` | Alpha/beta diversity (`vegan`), rarefaction diagnostic, PCoA/NMDS, `adonis2` & `betadisper` | [Usage](#mg_diversityr) |
| `mg_differential.R` | Compositionally-aware DA: **`Maaslin2`**, **`ANCOM-BC2`**, **`ALDEx2`**, or Wilcoxon/KW | [Usage](#mg_differentialr) |
| `mg_function.R` | HUMAnN3 pathway/gene-family normalization (`cpm`/`relab`) & stratified/unstratified split | [Usage](#mg_functionr) |
| `mg_network.R` | CLR Spearman co-occurrence network, `igraph` Louvain modules & **Zi-Pi keystone taxa** | [Usage](#mg_networkr) |
| `mg_classify.R` | Leak-free stratified CV Random Forest (`ranger`) + `pROC` DeLong 95% CI AUROC | [Usage](#mg_classifyr) |
| `mg_plot.R` | Top-N stacked composition barplots (per-sample & group mean) + clustered log10 heatmap | [Usage](#mg_plotr) |

---

## `mg_inspect.R`

### When to Use
- Start here on any unfamiliar microbiome directory to detect FASTQs, `nf-core/taxprofiler` TaxPasta tables, Kraken2/Bracken/MetaPhlAn/HUMAnN reports, ASV tables, trees, or MAG outputs.

### How to Use
```bash
Rscript ./scripts/mg_inspect.R --input_dir data/ --max_depth 3
```

---

## `mg_merge.R`

### When to Use
- Merge per-sample Kraken2, Bracken, or MetaPhlAn reports—or extract a single taxonomic rank (`D/K/P/C/O/F/G/S/T`) from an `nf-core/taxprofiler` TaxPasta table—into a clean `taxa × sample` matrix.

### How to Use
```bash
Rscript ./scripts/mg_merge.R \
  --input_dir results/taxprofiler/taxpasta --format auto --rank S \
  --output_dir results/merged
```

---

## `mg_decontam.R`

### When to Use
- Low-biomass samples or 16S/shotgun cohorts with extraction/PCR negative controls (`--neg_col`) and/or DNA concentration (`--conc_col`).

### How to Use
```bash
Rscript ./scripts/mg_decontam.R \
  --input results/merged/merged_kraken2_S.tsv --metadata data/samples.tsv \
  --method prevalence --neg_col is_blank --threshold 0.1 \
  --output_dir results/decontam
```

---

## `mg_diversity.R`

### When to Use
- Compute alpha diversity (Observed, Chao1, Shannon, Simpson, Pielou), beta diversity (`bray`, `jaccard`, or compositional `aitchison`), PCoA/NMDS, marginal `vegan::adonis2` PERMANOVA (adjusting `--covariates`), and `vegan::betadisper` PERMDISP. Pass `--run_rarefaction true` on integer counts for depth diagnostics only.

### How to Use
```bash
Rscript ./scripts/mg_diversity.R \
  --input data/species_counts.tsv --metadata data/samples.tsv \
  --group_col disease --covariates age,bmi,batch \
  --beta_metric bray --ordination pcoa --run_rarefaction true \
  --output_dir results/diversity
```

---

## `mg_differential.R`

### When to Use
- Gold-standard compositionally-aware differential abundance:
  - **`--method maaslin2`** (default): works on relative abundance or counts, supports `--covariates` and `--random_effects` (e.g. longitudinal `subject_id`).
  - **`--method ancombc2`**: bias-corrected log-fold changes on integer counts with `--covariates`.
  - **`--method aldex2`**: Dirichlet-multinomial CLR Monte Carlo testing on 2-group integer counts.

### How to Use
```bash
Rscript ./scripts/mg_differential.R \
  --input data/species_counts.tsv --metadata data/samples.tsv \
  --group_col disease --covariates age,sex --method ancombc2 \
  --min_prevalence 0.1 --fdr_cutoff 0.05 \
  --output_dir results/differential
```

---

## `mg_function.R`

### When to Use
- Normalize HUMAnN3 `pathabundance` or `genefamilies` tables (`--norm cpm` or `relab`) and split unstratified vs species-stratified rows before passing unstratified pathways to `mg_differential.R`.

### How to Use
```bash
Rscript ./scripts/mg_function.R \
  --input data/humann_pathabundance.tsv --norm cpm --drop_unmapped true \
  --output_dir results/function
```

---

## `mg_network.R`

### When to Use
- Build a CLR-transformed Spearman co-occurrence network with BH FDR control, `igraph` Louvain community modularity, and **Zi-Pi keystone taxa** classification (`network_hub`, `module_hub`, `connector`).

### How to Use
```bash
Rscript ./scripts/mg_network.R \
  --input data/species_counts.tsv --min_prevalence 0.2 --min_abs_r 0.4 \
  --output_dir results/network
```

---

## `mg_classify.R`

### When to Use
- Train a leak-free stratified k-fold CV Random Forest (`ranger`) binary biomarker classifier (in-fold CLR) and evaluate AUROC with DeLong 95% CI (`pROC`).

### How to Use
```bash
Rscript ./scripts/mg_classify.R \
  --input data/species_counts.tsv --metadata data/samples.tsv \
  --group_col disease --folds 5 --num_trees 500 \
  --output_dir results/classify
```

---

## `mg_plot.R`

### When to Use
- Generate publication-grade Top-N stacked composition barplots (per-sample faceted by group + group-mean) and a clustered `log10` abundance heatmap.

### How to Use
```bash
Rscript ./scripts/mg_plot.R \
  --input data/genus_counts.tsv --metadata data/samples.tsv \
  --group_col disease --top_n 12 --heatmap_n 30 \
  --output_dir results/composition
```

---

## `hurdle_da` (`mg_hurdle_da.R`)

### When to Use
- Decompose sparse microbiome associations into **Differential Prevalence** (logistic hurdle, presence/absence) and **Conditional Positive Abundance** (log2 linear model on positive samples with MaAsLin 3 median-coefficient compositionality correction; Nickols et al., *Nature Methods* 2026).

### How to Use
```bash
Rscript ./scripts/mg_hurdle_da.R \
  --input data/genus_counts.tsv --metadata data/samples.tsv \
  --group_col disease --case IBD --control Healthy \
  --covariates age,sex --min_prevalence 0.1 --fdr_cutoff 0.05 \
  --output_dir results/hurdle_da
```

---

# Pitfalls & Troubleshooting

- **Value-kind discipline**: Never mix Kraken2 counts and MetaPhlAn relative abundances. Use `--method maaslin2` (not `ancombc2`/`aldex2`) on MetaPhlAn relative abundances, and never run `--run_rarefaction true` on relative tables.
- **Rarefaction is diagnostic only**: Never feed rarefied tables into `mg_differential.R` or `mg_network.R`.
- **PERMANOVA vs PERMDISP**: Always report `permdisp.pvalue` alongside significant `permanova.group_pvalue`; if both are `< 0.05`, disclose unequal group dispersion.
