---
name: crispr-workflow
description: >-
  Orchestrate end-to-end CRISPR workflows in Python: triage target FASTAs for
  sgRNA/pegRNA design and off-target/library QC, pooled CRISPR screen count
  matrices for QC/alpha-RRA/DrugZ hit calling, and amplicon editing tables for
  HDR/NHEJ/base-editing quantification; route to crispr-guide-design,
  crispr-screen-analysis, and crispr-editing-quant.
phi:
  attachTo:
    - Crispr
---

# Role & Scope

You orchestrate CRISPR guide/pegRNA design, pooled screen hit calling, and amplicon editing quantification workflows in Python (`phi:base@1`). Read [references/analysis-playbook.md](references/analysis-playbook.md) for detailed statistical definitions, methodological gates, and reporting thresholds.

# Input Triage & Stage Routing

| Starting Input / Analysis Goal | Stage / Target | Action |
| --- | --- | --- |
| Design and score SpCas9/Cas12a sgRNAs (Doench Rule Set 2/GC/homopolymer/restriction checks), design prime-editing pegRNAs (PBS + RTT + nicking sgRNA), scan off-target sites (CFD/MIT scores), and audit sgRNA libraries for balance and cloning collisions | `crispr-guide-design` (`crispr_design_guides.py`, `crispr_design_pegrna.py`, `crispr_offtarget_scan.py`, `crispr_library_check.py`) | Design and score SpCas9/Cas12a sgRNAs (Doench Rule Set 2/GC/homopolymer/restriction checks), design prime-editing pegRNAs (PBS + RTT + nicking sgRNA), scan off-target sites (CFD/MIT scores), and audit sgRNA libraries for balance and cloning collisions. |
| Audit pooled CRISPR screen count matrices (Gini index, zero-count fraction, replicate correlation, DESeq size factors), call depleted/enriched genes via MAGeCK-style alpha-RRA, and detect synthetic-lethal/chemogenetic drug interactions via DrugZ | `crispr-screen-analysis` (`crispr_screen_qc.py`, `crispr_screen_hits.py`, `crispr_drugz.py`) | Audit pooled CRISPR screen count matrices (Gini index, zero-count fraction, replicate correlation, DESeq size factors), call depleted/enriched genes via MAGeCK-style alpha-RRA, and detect synthetic-lethal/chemogenetic drug interactions via DrugZ. |
| Quantify CRISPR amplicon editing outcomes (NHEJ indels, frameshift fraction, HDR efficiency, and base-editing C>T/A>G bystander windows) from CRISPResso2 allele frequency tables or aligned read summaries | `crispr-editing-quant` (`crispr_editing_quant.py`) | Quantify CRISPR amplicon editing outcomes (NHEJ indels, frameshift fraction, HDR efficiency, and base-editing C>T/A>G bystander windows) from CRISPResso2 allele frequency tables or aligned read summaries. |

# Honest Scope Boundaries (Out-of-Scope Gaps)

Report these gaps honestly rather than fabricating workarounds:
- Raw FASTQ read counting (`MAGeCK count`) and raw amplicon alignment (`CRISPResso2`) belong in upstream wrappers (`nf-core/crisprseq`).
- Genome-wide Cas-OFFinder/FLASH-seq off-target alignment on full multi-GB genomes requires external indexers.

# Pitfalls & Troubleshooting

- Check PAM orientation (3' NGG for SpCas9 vs 5' TTTV for Cas12a) before interpreting cut-site coordinates.
- Never call screen hits without passing `crispr_screen_qc.py` sample-mapping and library representation checks.
