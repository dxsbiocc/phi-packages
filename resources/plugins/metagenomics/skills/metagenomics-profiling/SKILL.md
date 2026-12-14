---
name: metagenomics-profiling
description: >-
  Downstream analysis of read-based metagenomic profiles: inspect Kraken2 /
  Bracken / MetaPhlAn / MPA / HUMAnN reports, merge them into a taxa x sample
  matrix, check sequencing depth with rarefaction curves, compute alpha/beta
  diversity with PCoA, PERMANOVA, PERMDISP and per-covariate PERMANOVA, run
  non-parametric or CLR multivariable differential abundance, build Spearman
  co-occurrence networks, train leak-free CV biomarker classifiers, normalize/
  regroup functional tables, and plot composition barplots and heatmaps.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - Metagenomics
---

# Role & Scope

Own the deterministic downstream chain of read-based metagenomic profiling: reports → abundance matrix → rarefaction / alpha & beta diversity / differential abundance / CLR multivariable modeling / Spearman co-occurrence networks / cross-validated biomarker classification / functional tables / composition figures. Upstream read classification (`fastp`, `kneaddata`, `kraken2`, `bracken`, `metaphlan`, `humann3`) runs through wrappers, not here. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard/diagnostic steps directly from the plugin. When custom logic is needed, copy the script and `../../../lib/_common.py` into `<project>/scripts/`, adapt the copy, and never edit plugin files.

Before acting on unfamiliar inputs, read [references/analysis-playbook.md](references/analysis-playbook.md) (per-step notes live in [references/step-notes/](references/step-notes/) and provenance in [references/maintainers/source-map.md](references/maintainers/source-map.md)).

# Tools

| Tool | Purpose |
| --- | --- |
| `project_inspect.py` (`mg_inspect`) | Identify Kraken2/Bracken/MetaPhlAn/MPA/HUMAnN/matrix files and MAG-route inputs; list ready follow-up steps |
| `merge_profiles.py` (`mg_merge`) | Merge per-sample reports into a `taxa × sample` matrix at rank `D/K/P/C/O/F/G/S/T` (`T` = MetaPhlAn SGB strain level) |
| `rarefaction.py` (`mg_rarefaction`) | Seeded without-replacement rarefaction curves on integer counts (depth adequacy check only) |
| `diversity.py` (`mg_diversity`) | Alpha diversity, Bray-Curtis, PCoA, PERMANOVA, PERMDISP, and `--covariates` per-covariate (univariate) PERMANOVA |
| `differential.py` (`mg_differential`) | Two-group Mann-Whitney U (`log2FC` + effect size `r`) or multi-group Kruskal-Wallis + BH FDR + volcano |
| `multivariable.py` (`mg_multivariable`) | Compositionally-aware CLR + OLS multivariable DA adjusting for exposure + confounding covariates + BH FDR |
| `function_table.py` (`mg_function`) | HUMAnN-style normalization (`relative`/`cpm`), mapping regrouping, and stratified/unstratified splitting |
| `network.py` (`mg_network`) | Spearman co-occurrence network with prevalence filter, BH FDR control, hub ranking, and network plot |
| `classify.py` (`mg_classify`) | Leak-free stratified k-fold CV binary classification (in-fold `log1p`/z-score, `mRMR`/`mannwhitney`, L2 logistic) + ROC |
| `plot_composition.py` (`mg_plot`) | Top-N stacked barplots (per-sample and group means) and clustered/log10 heatmaps |

# Execution Chain

```
reports ──mg_merge──▶ matrix ──┬─ mg_rarefaction   (depth adequacy, counts only)
                               ├─ mg_diversity     (alpha, Bray-Curtis, PCoA, PERMANOVA, PERMDISP, covariates)
                               ├─ mg_differential  (Wilcoxon/KW + BH FDR, volcano)
                               ├─ mg_multivariable (CLR linear models adjusting for exposure + confounders + BH FDR)
                               ├─ mg_network       (Spearman co-occurrence network + hubs)
                               ├─ mg_classify      (in-fold mRMR + L2 logistic CV + ROC/AUROC)
                               ├─ mg_plot          (barplot / heatmap, optional clustering)
                               └─ (via lefse + graphlan wrappers for cladograms)
HUMAnN tables ──mg_function──▶ normalized / regrouped / unstratified
                               ──┬─ mg_differential (values=relative)
                                 ├─ mg_classify / mg_diversity / mg_plot
MetaPhlAn rank T ──mg_merge──▶ SGB matrix + sgb_species (strain-level view)
```

# Pitfalls & Troubleshooting

- **One matrix, one value kind**: Never mix Kraken2 counts and MetaPhlAn relative abundances in one matrix. Pass `--values relative` on MetaPhlAn output so Observed/Chao1 are skipped.
- **MetaPhlAn normalization consistency**: Keep `--unknown_estimation` and database version identical across all samples in a cohort.
- **Rarefaction is not normalization**: Run `rarefaction.py` on integer counts only to check depth adequacy; never feed rarefied data to `differential.py` or `multivariable.py`.
- **PERMANOVA vs PERMDISP**: Check `permdisp` whenever `permanova` is significant (`p < 0.05`) and disclose unequal dispersion if both are significant.
- **Compute preflight**: For large cohorts (> 50 samples or > 5 GB reports/FASTQ), check RAM/disk/CPU before launching upstream wrappers.
- **Honest gaps**: Empirical-Bayes `ANCOM-BC2`/`MaAsLin 3` (R), LEfSe cladograms (`lefse` + `graphlan` wrappers), and Krona charts (`krona` wrapper) remain outside this skill.
