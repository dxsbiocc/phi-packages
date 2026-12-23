---
name: metagenomics-mag
description: >-
  Downstream MAG (Metagenome-Assembled Genome) analysis in R/Bioconductor:
  QUAST assembly & CheckM2 MIMAG quality tiering + bin filtering, unified
  CheckM2/GTDB-Tk/CoverM/dRep master table, eggNOG KO matrix & Prokka MIMAG
  rRNA/tRNA structural verification, AMR/virulence & KEGG metabolic module
  completeness heatmaps, and GTDB-Tk patristic distances + ggtree visualization.
phi:
  environment: plugin:metagenomics
  tools: ./tools.yaml
  attachTo:
    - Metagenomics
---

# Role & Scope

Execute **downstream** MAG quality grading, master table integration, functional/metabolic trait summarization, and GTDB phylogenetic tree analysis (`ape` + `ggtree`) in R/Bioconductor (`plugin:metagenomics`). Full CLI flags live in [tools.yaml](tools.yaml); per-tool methodological notes live in [references/README.md](references/README.md).

> **Heavy Upstream Boundary (Use Wrappers)**: Metagenome assembly (`MEGAHIT`/`SPAdes`), binning (`MetaBAT2`/`MaxBin2`/`CONCOCT`/`DAS Tool`), `CheckM2`, `dRep`, `GTDB-Tk`, `CoverM`, `Prokka`, `eggNOG-mapper`, `AMRFinderPlus`/`ABRicate`/`RGI`, `AMPcombi2`, and `antiSMASH`/`DeepBGC`/`GECCO` are heavy compute tasks that run via **`nf-core/workflows/mag`**, **`nf-core/workflows/funcscan`**, **`nf-core/modules/checkm2-predict`**, and **`nf-core/modules/drep-dereplicate`** (documented in `metagenomics-workflow`), never inside this plugin.

**Workspace rule**: Run scripts directly from the plugin for standard MAG downstream reporting. For custom KEGG module sets or custom `ggtree` ring annotations, copy the script + `../../lib/_common.R` into `<project>/scripts/`, adapt it, and run the workspace copy. Never edit plugin files.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `mg_mag_qc.R` | QUAST + CheckM2 MIMAG quality tiering (`HQ_candidate`/`MQ`/`LQ`) + bin FASTA filter | [Usage](#mg_mag_qcr) |
| `mg_mag_table.R` | Join CheckM2 + GTDB-Tk taxonomy + CoverM abundance + dRep clusters + phylum plot | [Usage](#mg_mag_tabler) |
| `mg_mag_function.R` | eggNOG `bin × KO` matrix + Prokka GFF3 MIMAG 5S/16S/23S rRNA & ≥18 tRNA check | [Usage](#mg_mag_functionr) |
| `mg_mag_traits.R` | AMRFinderPlus/ABRicate gene matrix + core KEGG metabolic module completeness heatmap | [Usage](#mg_mag_traitsr) |
| `mg_mag_tree.R` | GTDB-Tk `classify.tree` patristic distances (`ape`), nearest refs & `ggtree` circular tree | [Usage](#mg_mag_treer) |

---

## `mg_mag_qc.R`

### When to Use
- Grade CheckM2/CheckM quality tables into MIMAG tiers (`HQ_candidate` >90/<5, `MQ` ≥50/<10, `LQ`), summarize QUAST reports, and optionally filter passing bin FASTAs for downstream `dRep`/`GTDB-Tk`.

### How to Use
```bash
Rscript ./scripts/mg_mag_qc.R \
  --checkm results/checkm2/quality_report.tsv \
  --quast results/quast/report.tsv \
  --bins_dir results/bins --min_completeness 50 --max_contamination 10 \
  --output_dir results/mag_qc
```

---

## `mg_mag_table.R`

### When to Use
- Merge MAG QC, GTDB-Tk taxonomy, CoverM abundance, and dRep cluster IDs into a unified publication table and phylum barplot.

### How to Use
```bash
Rscript ./scripts/mg_mag_table.R \
  --qc_table results/mag_qc/mag_mimag_qc.tsv \
  --gtdb results/gtdbtk/gtdbtk.bac120.summary.tsv \
  --coverm results/coverm/abundances.tsv \
  --drep results/drep/data_tables/Cdb.csv \
  --output_dir results/mag_table
```

---

## `mg_mag_function.R`

### When to Use
- Build a `KO × MAG` matrix from eggNOG-mapper outputs and verify strict MIMAG HQ structural criteria (5S/16S/23S rRNA + ≥18 tRNAs) from Prokka `.gff` files.

### How to Use
```bash
Rscript ./scripts/mg_mag_function.R \
  --eggnog_dir results/eggnog --gff_dir results/prokka \
  --output_dir results/mag_function
```

---

## `mg_mag_traits.R`

### When to Use
- Summarize AMR/virulence gene presence (`AMRFinderPlus`/`ABRicate`, including upstream `nf-core/workflows/funcscan` outputs under `arg/amrfinderplus/`, `arg/abricate/`, `reports/hamronization_summarize/`, and `reports/combgc/`) and compute core microbial KEGG metabolic module completeness (glycolysis, TCA, butyrate/propionate, nitrogen/sulfur cycling, B12).

### How to Use
```bash
Rscript ./scripts/mg_mag_traits.R \
  --ko_matrix results/mag_function/mag_ko_matrix.tsv \
  --amr_table results/amrfinder/combined_amr.tsv \
  --output_dir results/mag_traits
```

---

## `mg_mag_tree.R`

### When to Use
- Compute pairwise patristic distances, find nearest GTDB references (`ape`), and render a circular phylogenetic tree (`ggtree`) from GTDB-Tk `classify.tree`.

### How to Use
```bash
Rscript ./scripts/mg_mag_tree.R \
  --tree results/gtdbtk/gtdbtk.bac120.classify.tree \
  --output_dir results/mag_tree
```

---

# Pitfalls & Troubleshooting

- **Strict MIMAG HQ caveat**: Completeness >90% and contamination <5% alone is `HQ_candidate`; strict MIMAG HQ requires 5S/16S/23S rRNA and ≥18 tRNAs verified via `mg_mag_function.R`.
- **Homology vs phenotype**: `mg_mag_traits.R` summarizes sequence-homology predictions, not phenotypic antimicrobial resistance or active metabolite secretion.
