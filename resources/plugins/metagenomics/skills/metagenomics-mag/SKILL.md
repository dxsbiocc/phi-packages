---
name: metagenomics-mag
description: >-
  Downstream analysis of metagenome assembly and MAGs: QUAST assembly
  statistics (N50/L50), CheckM/CheckM2 MIMAG quality tiering, bin filtering,
  joined MAG table (GTDB-Tk + CoverM abundance + dRep clusters), Prokka /
  Prodigal / eggNOG gene, KO/COG and rRNA/tRNA summaries, AMR/virulence/BGC
  trait aggregation, KEGG/gapseq/SBML metabolic completeness, and GTDB-tree
  patristic distances.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - Metagenomics
---

# Role & Scope

Own the deterministic downstream chain of metagenome assembly and MAG recovery: QUAST stats → MIMAG quality grading → bin filtering → joined MAG table → gene/KO/COG annotation summaries → AMR/virulence/BGC traits → metabolic completeness & GEM stats → GTDB patristic tree distances. Heavy upstream computation (`nf-core/mag` or stepwise `megahit`/`spades` → `metabat2`/`maxbin2`/`concoct` → `dastool` → `checkm2` → `drep` / `gtdbtk` / `coverm` / `prokka` / `eggnogmapper` / `amrfinderplus` / `abricate` / `rgi` / `antismash`) runs through wrappers, not here. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard steps directly from the plugin. When custom logic is needed, copy the script and `../../../lib/_common.py` into `<project>/scripts/`, adapt the copy, and never edit plugin files.

Before acting on unfamiliar inputs, read [references/analysis-playbook.md](references/analysis-playbook.md) (per-tool notes live in [references/step-notes/](references/step-notes/) and provenance in [references/maintainers/source-map.md](references/maintainers/source-map.md)).

# Tools

| Tool | Purpose |
| --- | --- |
| `assembly_stats.py` (`mg_assembly_stats`) | QUAST `report.tsv` → contigs, total length, N50/N75, L50/L75, GC% per assembly (`>=0 bp` rows) |
| `bin_qc.py` (`mg_bin_qc`) | CheckM2/CheckM quality table → MIMAG tiers (HQ >90/<5, MQ ≥50/<10) + scatter plot |
| `bin_filter.py` (`mg_bin_filter`) | Copy passing bin FASTAs into a clean output set + `manifest.tsv` (default MQ floor 50/10) |
| `mag_table.py` (`mg_mag_table`) | Left-join quality + GTDB-Tk taxonomy + CoverM abundance (low-fraction masking + optional normalization) + dRep clusters |
| `mag_function.py` (`mg_mag_function`) | Prokka/Prodigal/eggNOG → gene counts, prediction-level MIMAG rRNA/tRNA evidence, `bin × KO` and `bin × COG` matrices |
| `mag_traits.py` (`mg_mag_traits`) | Aggregate AMRFinderPlus, ABRicate (AMR/VFDB), RGI/CARD, and antiSMASH JSON → traits summary + AMR/BGC matrices |
| `mag_metabolism.py` (`mg_mag_metabolism`) | Core KEGG module / custom `--module_map` / `gapseq` completeness + CarveMe/gapseq SBML GEM complexity + heatmap |
| `mag_tree.py` (`mg_mag_tree`) | Pure-Python Newick parsing of GTDB `classify.tree` → pairwise patristic distance matrix + nearest GTDB reference |

# Execution Chain

```
QUAST report ──mg_assembly_stats──▶ decide: bin this assembly?
bin quality  ──mg_bin_qc──────────▶ tiers + scatter ──▶ choose thresholds
bin FASTAs + quality ──mg_bin_filter──▶ clean set + manifest
   clean set ──(dRep / GTDB-Tk / CoverM wrappers)──▶ summaries
quality + gtdb + coverm + drep ──mg_mag_table──▶ mag-table.tsv + phylum plot
   clean set ──(prokka / prodigal / eggnogmapper wrappers)──▶ annotations
prokka + prodigal + eggnog ──mg_mag_function──▶ gene counts + KO/COG matrices
ko_matrix / gapseq / sbml   ──mg_mag_metabolism──▶ KEGG module completeness + GEM stats + heatmap
amrfinder / abricate / rgi / antismash ──mg_mag_traits──▶ MAG AMR/virulence/BGC matrix + overview plot
GTDB classify.tree (+ summary) ──mg_mag_tree──▶ patristic distances + nearest refs
```

# Pitfalls & Troubleshooting

- **Strict MIMAG HQ caveat**: Completeness >90% and contamination <5% alone are not full MIMAG HQ without 5S/16S/23S rRNA and ≥18 tRNAs. Disclose this caveat in every report; `mag_function.py` checks Prokka's prediction-level rRNA/tRNA (`mimag_structural_pass`).
- **dRep & CoverM after `nf-core/mag`**: `dRep` and `CoverM` are separate wrappers after `nf-core/mag` 5.5.0; run them on the `bin_filter.py` clean bin set.
- **Database disk & consent gate**: GTDB-Tk (~80+ GB) and CheckM2 require large local databases; confirm disk space and user consent before launching wrappers that download them.
- **Homology vs phenotype**: `mag_traits.py` and `mag_metabolism.py` report sequence-based predictions from upstream wrappers, not phenotypic resistance or active metabolite secretion.
- **Tree rendering out of scope**: `mag_tree.py` computes exact patristic distances and nearest GTDB references; visual tree rendering is external.
