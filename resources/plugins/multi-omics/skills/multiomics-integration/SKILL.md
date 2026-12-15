---
name: multiomics-integration
description: >-
  Downstream multi-omics integration in R/Bioconductor: two-block vegan
  Procrustes/Mantel & covariate-adjusted Partial Spearman networks,
  FactoMineR MFA unsupervised latent factors, mixOmics DIABLO supervised
  biomarker panels, MOFA2 HDF5 downstream interpretation (variance explained,
  covariates, weights, factor GSEA), and cross-omics fgsea pathway
  meta-enrichment. Offloads heavy MOFA+ (mofapy2) training to the
  local/modules/mofa2-train Nextflow wrapper.
phi:
  environment: plugin:multi-omics
  tools: ./tools.yaml
  attachTo:
    - MultiOmics
---

# Role & Scope

Perform **lightweight-to-medium downstream** cross-omics statistical integration in R/Bioconductor (`plugin:multi-omics`): two-block coupling (`mo_pair_assoc.R`), unsupervised MFA (`mo_factor_integration.R`), supervised DIABLO (`mo_diablo.R`), downstream interpretation of pre-trained MOFA2 HDF5 models (`mo_mofa_downstream.R`), and cross-omics pathway meta-enrichment (`mo_pathway_integration.R`). Full CLI flags live in [tools.yaml](tools.yaml).

## Heavy Analysis Offloading (Wrappers vs Plugin)

Heavy, containerized, multi-hour, or GPU-accelerated multi-omics computation **must NOT run inside this plugin**; invoke the corresponding Nextflow wrapper first and pass its output into the downstream R scripts here:

| Heavy Task | Where It Runs (Wrapper) | Downstream Handoff |
| --- | --- | --- |
| **Bayesian MOFA+ (`mofapy2`) model training** (missing/partial views, multi-group cohorts, high-dim matrices, GPU mode) | `local/modules/mofa2-train` (`wrapper_inspect` → `wrapper_run`) | Pass `<outdir>/mofa2/mofa2.mofa2.hdf5` → `mo_mofa_downstream.R` |
| **Upstream raw multi-omics quantification** (FASTQ, BAM, MS raw, WGBS, metagenome reads) | `nf-core/workflows/rna-seq`, `quantms`, `methylseq`, `sarek`, `mag`, `ampliseq` | Normalize in single-omics plugins → `multiomics-preprocess` → here |
| **Single-cell deep-learning multi-omics** (`TotalVI`, `MultiVI`, `scGLUE`, large GPU VAEs) | External GPU container / dedicated single-cell workflow (never in `plugin:multi-omics`) | Export latent embeddings / pseudobulk matrices → downstream interpretation |

**Workspace rule**: Run scripts directly from the plugin for standard analyses. Whenever you need custom design matrices, custom gene sets, or standalone reproducible project scripts, copy the script + `../../lib/_common.R` into `<project>/scripts/`, adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools & Wrappers

| Tool / Wrapper | Purpose | Jump |
| --- | --- | --- |
| `local/modules/mofa2-train` *(wrapper)* | Heavy containerized MOFA+ (`mofapy2`) training with missing-view & multi-group/GPU support → `.hdf5` | [Usage](#localmodulesmofa2-train-wrapper) |
| `mo_mofa_downstream.R` | Lightweight R `MOFA2::load_model()` on `.hdf5`: $R^2$, covariate correlation, top weights & factor GSEA | [Usage](#mo_mofa_downstreamr) |
| `mo_pair_assoc.R` | `vegan::protest` Procrustes, `vegan::mantel`, covariate-adjusted Partial Spearman network & `igraph` hubs | [Usage](#mo_pair_assocr) |
| `mo_factor_integration.R` | Unsupervised block-balanced `FactoMineR::MFA` ($1/\sigma_1$ scaling), per-block $R^2$ & top loadings | [Usage](#mo_factor_integrationr) |
| `mo_diablo.R` | Supervised sparse `mixOmics::block.splsda` (DIABLO), M-fold CV BER, biomarker panel & Circos plot | [Usage](#mo_diablor) |
| `mo_pathway_integration.R` | Per-modality `fgseaMultilevel` + directional Stouffer / Fisher multi-omics pathway meta-enrichment | [Usage](#mo_pathway_integrationr) |
| `mo_fusion_eval.R` | Zero-leakage repeated CV benchmark comparing Single-Omics vs Early vs Late stacking with paired DeLong/Wilcoxon incremental value tests | [Usage](#mo_fusion_evalr) |

---

## `local/modules/mofa2-train` *(wrapper)*

### When to Use
- Cohort has **partial/missing views** (not all samples assayed in every modality), **multiple sample groups** (multi-group MOFA+), non-Gaussian likelihoods (`poisson`/`bernoulli`), or large feature sets requiring containerized/GPU `mofapy2` variational inference.

### How to Use
1. Prepare `views_sheet.csv`:
   ```csv
   view,path,likelihood
   rna,data/rna_vst.tsv,gaussian
   protein,data/prot_log2.tsv,gaussian
   methylation,data/meth_mval.tsv,gaussian
   ```
2. Run via Nextflow wrapper tools:
   ```text
   1. wrapper_inspect(id="local/modules/mofa2-train")
   2. wrapper_plan_run / wrapper_run:
      - views_sheet: "<project>/views_sheet.csv"
      - metadata: "<project>/data/samples.tsv"     # optional (for multi-group)
      - group_col: "cohort"                        # optional
      - num_factors: 10
      - convergence_mode: "medium"                 # fast | medium | slow
      - scale_views: true
      - gpu_mode: false                            # set true on GPU nodes
      - outdir: "<project>/results/mofa2_train"
   ```
3. Pass `<project>/results/mofa2_train/mofa2/mofa2.mofa2.hdf5` to `mo_mofa_downstream.R`.

---

## `mo_mofa_downstream.R`

### When to Use
- Immediately after `local/modules/mofa2-train` finishes (or whenever the user supplies a pre-trained MOFA2 `.hdf5` model) to inspect variance explained ($R^2$), correlate latent factors with clinical covariates, extract top weights, and run Hallmark GSEA on factor weights.

### How to Use
```bash
Rscript ./scripts/mo_mofa_downstream.R \
  --model_hdf5 results/mofa2_train/mofa2/mofa2.mofa2.hdf5 \
  --metadata data/samples.tsv --covariates stage,age,response \
  --gsea_view rna --species "Homo sapiens" \
  --output_dir results/mofa2_downstream
```

---

## `mo_pair_assoc.R`

### When to Use
- Run on two matched-sample omics matrices ($\ge 6$ shared samples; $\ge 15$ recommended for stable partial correlations), such as microbiome $\times$ metabolome or transcriptome $\times$ metabolome.
- Pass `--transform_x clr` for compositional relative abundances and `--covariates` (e.g. `group,age,bmi`) to avoid group-driven correlation hairballs.

### How to Use
```bash
Rscript ./scripts/mo_pair_assoc.R \
  --matrix_x data/microbiome_rel.tsv --matrix_y data/metabolome_log2.tsv \
  --name_x Microbiome --name_y Metabolome \
  --transform_x clr --transform_y none \
  --metadata data/samples.tsv --group_col group --covariates group,age \
  --permutations 999 \
  --output_dir results/pair_assoc
```

---

## `mo_factor_integration.R`

### When to Use
- Lightweight complete-case unsupervised joint factor decomposition across $K \ge 2$ matched-sample modalities using `FactoMineR::MFA` ($1/\sigma_1(X_k)$ block-inertia normalization). Ideal for fast exploration when all samples have complete views.

### How to Use
```bash
Rscript ./scripts/mo_factor_integration.R \
  --matrices rna=data/rna_norm.tsv,protein=data/prot_log2.tsv,microbiome=data/taxa_rel.tsv \
  --transforms rna=zscore,protein=zscore,microbiome=clr \
  --metadata data/samples.tsv --group_col group \
  --n_factors 5 \
  --output_dir results/mfa
```

---

## `mo_diablo.R`

### When to Use
- **Supervised** multi-omics classification and multi-block biomarker discovery across $K \ge 2$ modalities when a categorical outcome (`--group_col`, e.g., responder vs non-responder, tumor subtype) is known ($\ge 10$ shared samples).

### How to Use
```bash
Rscript ./scripts/mo_diablo.R \
  --matrices rna=data/rna_norm.tsv,protein=data/prot_log2.tsv,metabolome=data/metab_log2.tsv \
  --metadata data/samples.tsv --group_col response \
  --ncomp 2 --keep_x 25 --design_weight 0.1 --folds 5 --nrepeat 5 \
  --output_dir results/diablo
```

---

## `mo_pathway_integration.R`

### When to Use
- When you already have ranked single-omics DE tables (e.g., RNA DE + Proteomics DE + Methylation gene-level summary) and want to identify **concordant vs modality-specific biological pathways** via per-modality `fgseaMultilevel` + Stouffer/Fisher meta-analysis.

### How to Use
```bash
Rscript ./scripts/mo_pathway_integration.R \
  --de_tables rna=results/rna/de_results.tsv,protein=results/prot/de_results.tsv \
  --species "Homo sapiens" --category H --meta_method stouffer \
  --output_dir results/pathway_integration
```

---

## `mo_fusion_eval.R`

### When to Use
- Whenever you need rigorous proof of **incremental predictive value** from combining 2+ omics modalities over the best single omics: compares each Single-Omics model vs Early block-scaled concatenation vs Late inner-CV stacking under zero-leakage repeated stratified $K$-fold CV with paired DeLong ($\Delta\text{AUC}$) or paired Wilcoxon/bootstrap ($\Delta R^2$) tests.

### How to Use
```bash
Rscript ./scripts/mo_fusion_eval.R \
  --matrices rna=data/rna_norm.tsv,protein=data/prot_log2.tsv \
  --metadata data/samples.tsv --outcome_col response \
  --folds 5 --repeats 5 \
  --output_dir results/fusion_eval
```

---

# Pitfalls & Troubleshooting

- **Do not run MOFA+ training inside R**: Never call `MOFA2::run_mofa()` inside the plugin (avoids fragile `reticulate`/`basilisk` Python builds and OOM). Always train via `local/modules/mofa2-train` and inspect the `.hdf5` with `mo_mofa_downstream.R`.
- **Group-driven correlation hairballs**: In `mo_pair_assoc.R`, always include `--covariates <group_col>` when testing within-group cross-omics coupling; otherwise case–control mean shifts create thousands of spurious edges.
- **DIABLO overfitting on small $N$**: Always report `cv_weighted_ber` from `mixOmics::perf()`; if `BER > 0.35`, reduce `--keep_x` or warn that the supervised signature lacks predictive generalization.
- **Non-significant global coupling**: When both `procrustes.pvalue > 0.05` and `mantel.pvalue > 0.05`, disclose explicitly that global multivariate geometry does not couple significantly.
