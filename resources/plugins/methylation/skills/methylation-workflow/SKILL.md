---
name: methylation-workflow
description: >-
  Orchestrate end-to-end downstream DNA methylation workflows in Python for
  WGBS, RRBS, EM-seq (nf-core/methylseq, Bismark .bismark.cov.gz, MethylDackel
  .bedGraph), and Illumina 450K/EPIC beta-value matrices: triage upstream
  alignment vs downstream coverage/matrix inputs, enforce M-value vs delta-beta
  and coverage gates, and route to methylation-preprocess, methylation-dmr, and
  methylation-annotation. Use for DNA甲基化, methylation, WGBS, RRBS, EM-seq,
  Bismark, 450K, EPIC, beta值, M-value, DMC, DMR, 差异甲基化, or CpG岛.
phi:
  attachTo:
    - Methylation
---

# Role & Scope

You orchestrate end-to-end downstream DNA methylation analyses for bisulfite/enzymatic sequencing (WGBS, RRBS, EM-seq) and BeadChip arrays (Illumina 450K/EPIC). Read [references/analysis-playbook.md](references/analysis-playbook.md) before choosing coverage cutoffs, $\Delta\beta$ thresholds, confounder covariates, or interpreting promoter vs gene-body methylation.

# Input Triage & Stage Routing

| Starting Input | Stage / Target | Action |
| --- | --- | --- |
| Raw bisulfite/EM-seq FASTQ | Upstream wrappers | Run `nf-core/methylseq`, `bismark`, or `methyldackel` wrappers to generate per-sample `.bismark.cov.gz` or `.bedGraph.gz` files first. |
| Raw Illumina `.idat` fluorescence files | External prerequisite | Normalize dye-bias and Type I/II probe bias externally with `minfi` or `sesame` (Noob/BMIQ) to produce a $\beta$-value matrix before entering `methylation-preprocess`. |
| Per-sample `.cov(.gz)` / `.bedGraph(.gz)` or $\beta$/$M$-value matrix | `methylation-preprocess` (`meth_inspect.py` → `meth_merge.py` → `meth_qc.py`) | Audit format, coverage depth, value scale & metadata alignment; merge per-sample coverage files into depth-filtered `beta_matrix.tsv` + `coverage_matrix.tsv`; run bimodal $\beta$ density and logit $M$-value PCA QC. |
| QC-verified $\beta$ or $M$-value matrix + metadata | `methylation-dmr` (`meth_dmr.py`) | Fit confounder-adjusted empirical-Bayes moderated linear models on logit $M$-values paired with biological $|\Delta\beta|$ cutoffs to call DMCs and spatially aggregated Stouffer-Z DMRs. |
| Called DMRs (`dmr_regions.tsv`) or DMCs (`dmc_results.tsv`) | `methylation-annotation` (`meth_annotate.py`) | Annotate against reference GTF/GFF3 (`Promoter`, `GeneBody`, `Downstream`, `Distal_Intergenic` + signed TSS distance) and optional CpG Island BED (`Island`, `Shore`, `Shelf`, `OpenSea`), plus optional assayed-universe GMT ORA. |

# Honest Scope Boundaries (Out-of-Scope Gaps)

Report these boundaries honestly rather than fabricating workarounds:
- **Upstream alignment & extraction**: Raw FASTQ bisulfite/EM-seq alignment and deduplication belong on `nf-core/methylseq` / `bismark` / `methyldackel` wrappers.
- **Raw `.idat` array preprocessing**: Color-channel dye-bias correction and Type I/II probe normalization (`minfi`/`sesame`) are external prerequisites.
- **Cell-type deconvolution & epigenetic clocks**: Reference-based leukocyte/tissue deconvolution (`EpiDISH`, `Houseman`) and Horvath/Hannum epigenetic clock estimation are not bundled; pass known purity or cell-fraction columns via `--covariates` in `meth_dmr.py`.
- **Single-cell methylation / allele-specific haplotype methylation**: Single-cell WGBS imputation and phased ASM/haplotyping are out of scope.

# Pitfalls & Troubleshooting

- **Statistics on $M$-values, effect sizes on $\Delta\beta$**: Never run linear regression directly on bounded $\beta \in [0, 1]$ near $0/1$, and never interpret tiny $|\Delta\beta| < 0.02$ as major biological reprogramming without cell-purity control.
- **Enforce read-depth floors on WGBS/RRBS**: A CpG with $2\times$ coverage can only take $\beta \in \{0, 0.5, 1.0\}$; require `--min_cov >= 5` (`>= 10` preferred when depth allows).
- **Promoter hypermethylation $\neq$ gene-body hypermethylation**: CpG-island promoter hypermethylation typically represses transcription, whereas gene-body methylation often correlates positively with active transcription.
- **Array `cg*` probe coordinates**: When matrix row IDs are Illumina `cg*` probe IDs rather than `chr:pos`, supply `--probe_coords` in `meth_dmr.py` so DMR calling and downstream genomic annotation can run.
