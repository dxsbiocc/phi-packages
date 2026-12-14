---
name: metagenomics-workflow
description: >-
  Orchestrate end-to-end microbiome downstream workflows across three routes:
  triage raw FASTQ reads vs read-based profiling reports (Kraken2/Bracken/
  MetaPhlAn/HUMAnN) vs assembly/MAG outputs (QUAST/CheckM/GTDB-Tk/CoverM/dRep/
  Prokka/eggNOG/AMRFinderPlus/antiSMASH/gapseq/SBML) vs 16S/ITS amplicon ASV
  tables and rooted trees, enforce database/value-kind/scale gates, and route
  to metagenomics-profiling, metagenomics-mag, or metagenomics-amplicon.
phi:
  attachTo:
    - Metagenomics
---

# Role & Scope

You orchestrate end-to-end microbiome and metagenomics analyses across three deterministic downstream routes sharing `phi:base@1` (`pandas`/`numpy`/`scipy`/`matplotlib`). Heavy upstream read processing (QC, host depletion, classification, denoising, assembly, binning, CheckM2, GTDB-Tk, dRep, CoverM, Prokka/eggNOG, AMRFinderPlus/ABRicate/RGI/antiSMASH) runs through Phi wrappers (`wrapper_search` → `wrapper_inspect` → `wrapper_plan_run` → `wrapper_run`), while this plugin's scripts handle deterministic downstream statistics, quality grading, and reporting.

# Input Triage & Stage Routing

| Starting Input | Stage / Target | Action |
| --- | --- | --- |
| Raw shotgun FASTQ reads | External wrapper prerequisite | Confirm database paths & disk space first (Kraken2 tens of GB, MetaPhlAn/HUMAnN several GB, GTDB 80+ GB). Run `fastp`/`kneaddata` → `kraken2`+`bracken` or `metaphlan`+`humann3` (for profiling) or `nf-core/mag` / stepwise assemblers & binners (for MAGs). |
| Raw 16S / ITS amplicon FASTQ reads | External wrapper prerequisite | Verify sequenced hypervariable region (e.g. V3–V4 vs V4) matches the taxonomy classifier, then run `nf-core/ampliseq` wrapper to export ASV counts, taxonomy, and a rooted Newick tree. |
| Unfamiliar directory or mixed reports | `metagenomics-profiling` (`project_inspect.py`) | Run `mg_inspect` first to identify Kraken2/Bracken/MetaPhlAn/MPA/HUMAnN/matrix files as well as QUAST, CheckM, Prokka/Prodigal/eggNOG, and Newick trees. |
| Kraken2 / Bracken / MetaPhlAn / MPA / HUMAnN reports or abundance matrices | `metagenomics-profiling` | Merge (`merge_profiles.py`) → depth check (`rarefaction.py`, counts only) → alpha/beta/PCoA/PERMANOVA/PERMDISP/covariates (`diversity.py`) → Wilcoxon/KW (`differential.py`) or CLR+OLS covariate DA (`multivariable.py`) → functional normalization/regrouping (`function_table.py`) → Spearman networks (`network.py`), CV biomarker classification (`classify.py`), and barplots/heatmaps (`plot_composition.py`). |
| QUAST, CheckM/CheckM2, bin FASTAs, GTDB-Tk, CoverM, dRep, Prokka/Prodigal/eggNOG, AMR/BGC, gapseq/SBML | `metagenomics-mag` | Assembly QC (`assembly_stats.py`) → MIMAG tiering (`bin_qc.py`) → bin filtering (`bin_filter.py`) → joined MAG table (`mag_table.py`) → gene/KO/COG & MIMAG rRNA/tRNA evidence (`mag_function.py`) → AMR/virulence/BGC traits (`mag_traits.py`) → KEGG/gapseq/SBML metabolism (`mag_metabolism.py`) → GTDB patristic tree distances (`mag_tree.py`). |
| 16S / ITS ASV count table + rooted Newick tree | `metagenomics-amplicon` (+ `metagenomics-profiling`) | Compute exact Weighted & Unweighted UniFrac, PCoA, PERMANOVA, and PERMDISP (`amplicon_unifrac.py`), then hand ASV/genus count matrices to `metagenomics-profiling` for rarefaction, differential abundance, networks, and plots. |

The read-based and assembly/MAG routes complement each other on the same shotgun dataset: start with `metagenomics-profiling` for fast composition/differential answers, and only trigger assembly/MAG when the user needs genome recovery, novel species/strains, or MAG-resolved traits/metabolism.

# Honest Scope Boundaries (Out-of-Scope Gaps)

Report these gaps honestly rather than fabricating workarounds:
- **Upstream read processing & annotation**: QC, host removal, classification, assembly, binning, CheckM2, GTDB-Tk, dRep, CoverM, Prokka/eggNOG, AMRFinderPlus/ABRicate/RGI, and antiSMASH must run through wrappers — never recreate them in plugin scripts.
- **Database disk & consent gate**: Never silently download large databases (GTDB ~80+ GB, Kraken2 tens of GB, MetaPhlAn/HUMAnN several GB); verify disk space and obtain explicit user consent first.
- **Viromes & pangenomes**: Dedicated viral pipelines (`genomad`/`checkv`, `virsorter2`/`dramv`) and pangenome suites (`roary`/`panaroo`) have no dedicated plugin scripts; route via wrappers and report the boundary.
- **R-only differential models & external renderers**: Empirical-Bayes `ANCOM-BC2` / `MaAsLin 3` (R), LEfSe cladograms (`lefse` + `graphlan` wrappers), Krona charts (`krona` wrapper), and phylogenetic tree rendering remain outside `phi:base@1`.
- **Sequence homology vs phenotype**: `mg_mag_traits` and `mg_mag_metabolism` summarize sequence-based predictions from upstream wrappers, not phenotypic antimicrobial resistance or active metabolite production.

# Pitfalls & Troubleshooting

- **Value-kind mixing**: Never combine integer read counts (Kraken2/Bracken) and relative abundances (MetaPhlAn) in one matrix. Pass `--values relative` on MetaPhlAn tables so Observed/Chao1 are skipped, and never run `rarefaction.py` on relative abundances.
- **Rarefaction misuse**: Rarefaction (`rarefaction.py`) is strictly a sequencing-depth diagnostic; never feed rarefied tables into `differential.py` or `multivariable.py`.
- **MetaPhlAn normalization drift**: Keep `--unknown_estimation` and database version identical across all samples in a cohort.
- **PERMANOVA vs PERMDISP**: Whenever PERMANOVA is significant (`p < 0.05`), check PERMDISP; if dispersion also differs significantly, report that separation may partly reflect unequal variance.
- **MIMAG HQ caveat**: Completeness >90% and contamination <5% alone are not strict MIMAG HQ without 5S/16S/23S rRNA and ≥18 tRNAs (check prediction-level structural evidence via `mag_function.py`).
- **Paired 16S + shotgun studies**: Keep 16S ASV/genus matrices and shotgun species matrices separate and compare ecological conclusions rather than merging counts across assays.
