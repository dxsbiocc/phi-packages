---
name: immuno-workflow
description: >-
  Orchestrate downstream immunoinformatics workflows in Python: inspect
  AIRR/MiXCR/10x VDJ repertoires, compute clonal diversity and V/J usage,
  track longitudinal/cross-tissue clonotypes, summarize HLA typing cohorts,
  and prioritize somatic neoantigens; route to immuno-repertoire-qc,
  immuno-clonotype-tracking, and immuno-hla-neoantigen.
phi:
  attachTo:
    - Immunoinformatics
---

# Role & Scope

You orchestrate TCR/BCR immune repertoire analysis, longitudinal clonotype tracking, HLA cohort summarization, and neoantigen prioritization workflows in Python (`phi:base@1`). Read [references/analysis-playbook.md](references/analysis-playbook.md) for detailed statistical definitions, methodological gates, and reporting thresholds.

# Input Triage & Stage Routing

| Starting Input / Analysis Goal | Stage / Target | Action |
| --- | --- | --- |
| Inspect and validate AIRR/MiXCR/10x VDJ immune repertoire tables (productive fraction, chain composition, CDR3 length, V/J gene usage) and compute Shannon/Simpson/Chao1/D50 clonality and Hill diversity spectra | `immuno-repertoire-qc` (`imm_repertoire_inspect.py`, `imm_diversity.py`) | Inspect and validate AIRR/MiXCR/10x VDJ immune repertoire tables (productive fraction, chain composition, CDR3 length, V/J gene usage) and compute Shannon/Simpson/Chao1/D50 clonality and Hill diversity spectra. |
| Track shared, expanded, and contracted TCR/BCR clonotypes across longitudinal timepoints or tissues with Morisita-Horn/Jaccard overlap and Fisher exact expansion tests | `immuno-clonotype-tracking` (`imm_clonotype_tracking.py`) | Track shared, expanded, and contracted TCR/BCR clonotypes across longitudinal timepoints or tissues with Morisita-Horn/Jaccard overlap and Fisher exact expansion tests. |
| Summarize 2-field/4-digit HLA-I/II typing cohorts (allele frequencies, homozygosity, HED/supertype metrics) and prioritize somatic neoantigen peptides by MHC presentation, agretopicity, expression, clonality, and self-similarity | `immuno-hla-neoantigen` (`imm_hla_summary.py`, `imm_neoantigen_prioritize.py`) | Summarize 2-field/4-digit HLA-I/II typing cohorts (allele frequencies, homozygosity, HED/supertype metrics) and prioritize somatic neoantigen peptides by MHC presentation, agretopicity, expression, clonality, and self-similarity. |

# Honest Scope Boundaries (Out-of-Scope Gaps)

Report these gaps honestly rather than fabricating workarounds:
- Raw FASTQ VDJ assembly (`MiXCR`/`TRUST4`) and BAM HLA typing (`OptiType`/`HLA-HD`) belong in upstream wrappers (`nf-core/airrflow`).

# Pitfalls & Troubleshooting

- Always run `imm_repertoire_inspect.py` first to verify AIRR column mapping and productive-chain ratios.
