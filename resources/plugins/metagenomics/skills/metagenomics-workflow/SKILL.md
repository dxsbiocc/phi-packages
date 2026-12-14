---
name: metagenomics-workflow
description: >-
  Orchestrate heavy upstream microbiome & metagenomics processing via Nextflow
  wrappers (nf-core/workflows/ampliseq, nf-core/workflows/mag,
  local/modules/kneaddata, nf-core/modules/kraken2, metaphlan, humann3,
  checkm2, drep, local/modules/lefse, virsorter2, dramv) and route downstream
  outputs to metagenomics-profiling, metagenomics-amplicon, or metagenomics-mag.
phi:
  attachTo:
    - Metagenomics
---

# Role & Scope

Orchestrate **heavy upstream** microbiome processing through Phi Nextflow wrappers (`wrapper_inspect` → `wrapper_plan_run` → `wrapper_run` → `wrapper_wait`), and hand off verified matrices, trees, or MAG summaries to the **downstream R/Bioconductor** skills (`metagenomics-profiling`, `metagenomics-amplicon`, `metagenomics-mag`).

> **Heavy vs Downstream Boundary**: Never run raw FASTQ QC, host depletion, taxonomic read classification, DADA2 denoising, metagenome assembly/binning, CheckM2, GTDB-Tk, dRep, or virome mining inside `plugin:metagenomics`. Always dispatch those to the wrappers below.

# Upstream Wrappers & Downstream Handoff

| Task / Raw Input | Nextflow Wrapper | Downstream Skill Handoff |
| --- | --- | --- |
| 16S / 18S / ITS amplicon FASTQs | `nf-core/workflows/ampliseq` | ASV count table + rooted tree → `metagenomics-amplicon` (`mg_unifrac.R`) & `metagenomics-profiling` |
| Shotgun host decontamination | `local/modules/kneaddata` | Host-depleted FASTQs → `kraken2` / `metaphlan` / `humann3` / `nf-core/workflows/mag` |
| Shotgun read-based taxonomy & function | `nf-core/modules/kraken2`, `nf-core/modules/metaphlan`, `nf-core/modules/humann3` | Reports / pathway tables → `metagenomics-profiling` (`mg_merge.R` → `mg_diversity.R` / `mg_differential.R`) |
| Shotgun assembly, binning & MAG recovery | `nf-core/workflows/mag`, `nf-core/modules/checkm2`, `nf-core/modules/drep` | QUAST/CheckM2/GTDB-Tk/CoverM/dRep/eggNOG/tree → `metagenomics-mag` |
| LEfSe cladograms & virome mining | `local/modules/lefse`, `local/modules/virsorter2`, `local/modules/dramv` | External wrapper outputs (report alongside downstream tables) |

# Database & Compute Gates

- **Confirm disk space & user consent first**: Large reference databases (GTDB-Tk ~80+ GB, Kraken2 standard ~50+ GB, MetaPhlAn/HUMAnN ~20+ GB) must not be downloaded silently.
- **Amplicon hypervariable region check**: Verify primer region (V3–V4 vs V4 vs full-length 16S) before running `nf-core/workflows/ampliseq`.
- **Read-based before MAG assembly**: On shotgun data, run read-based profiling (`metagenomics-profiling`) first for fast community & differential answers; trigger `nf-core/workflows/mag` only when genome recovery or MAG-resolved traits are required.
