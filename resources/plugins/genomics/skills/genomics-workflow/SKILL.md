---
name: genomics-workflow
description: >-
  Orchestrate end-to-end downstream somatic cancer genomics workflows in Python:
  triage raw FASTQs vs annotated VCFs (VEP CSQ, SnpEff ANN, ANNOVAR) vs GDC MAF
  cohorts, CBS/CNVkit or allele-specific CNV segments (ASCAT/Sequenza/FACETS),
  MSI tables, and purity/ploidy metadata; enforce TMB, SBS96, HRD/MSI, and CCF
  methodological gates; and route to genomics-preprocess,
  genomics-signatures-cnv, and genomics-evolution-pathways.
phi:
  attachTo:
    - Genomics
---

# Role & Scope

You orchestrate downstream somatic cancer genomics analyses in Python (`phi:base@1`). Your job is to triage the user's starting inputs, enforce strict clinical/statistical guardrails (callable capture size for TMB, trinucleotide context + reference matrix for SBS96, allele-specific segments for scarHRD, purity/CN disclosure for CCF), and route each stage to the appropriate executable skill.

# Input Triage & Stage Routing

| Starting Input | Stage / Target | Action |
| --- | --- | --- |
| Raw FASTQ / BAM / CRAM | Upstream wrapper (`nf-core/workflows/sarek` or `nf-core/workflows/oncoanalyser`) | Run `nf-core/workflows/sarek` (WES/WGS Mutect2/Strelka2 + VEP/SnpEff + CNVkit/ASCAT) or `nf-core/workflows/oncoanalyser` (clinical Hartwig WGS/WTS/targeted: BWA-MEM2/STAR, SAGE/PAVE, PURPLE purity/ploidy/CNV, ESVEE/LINX, CHORD HRD, SIGS, LILAC/NEO, CUPPA, ORANGE) via `wrapper_search` / `wrapper_run` first. |
| Public TCGA / GDC / cBioPortal / PDC cohort queries | MCP connector (`cancer-omics`) | Query public somatic cohorts, gene frequencies, or clinical evidence via `cancer-omics` MCP tools. |
| Annotated somatic VCF (`.vcf` / `.vcf.gz`, VEP `CSQ` / SnpEff `ANN` / ANNOVAR) | `genomics-preprocess` (`gen_vcf2maf.R` → `gen_inspect.R` → `gen_summary.R`) | Convert VCF to GDC MAF (pass `--ref_fasta` for 3-mer `Context`), audit MAF/clinical/CNV alignment, and generate cohort summary, Ti/Tv & waterfall oncoplot. |
| GDC MAF (`.maf` / `.maf.gz` / `.tsv`) + optional clinical metadata | `genomics-preprocess` (`gen_inspect.R` → `gen_summary.R`) | Always audit mandatory GDC columns, non-synonymous vs silent counts, VAF/depth coverage, `Context` presence, and sample overlap before downstream modeling. |
| MAF with `Context` / COSMIC SBS96 signatures | `genomics-signatures-cnv` (`gen_fetch_signatures.R` → `gen_signatures.R`) | Fetch/cache COSMIC v3.4/v3.3.1 SBS96 matrices (with user consent) and run `scipy.optimize.nnls` signature refitting with cosine similarity diagnostics. |
| CBS/CNVkit `.seg` or allele-specific CNV segments (`nMajor`/`nMinor`) + MSI table | `genomics-signatures-cnv` (`gen_cnv.R`, `gen_hrd_msi.R`) | Quantify per-sample Fraction Genome Altered (FGA) & recurrent chromosome alterations, or compute scarHRD (`HRD-LOH`, `TAI`, `LST`, `hrd_sum` vs cutoff 42) + MSI biomarker strata. |
| Inspected MAF + capture size (Mb), clinical groups, or purity/CN tables | `genomics-evolution-pathways` (`gen_tmb_ith.R`, `gen_interactions.R`, `gen_clonality.R`) | Compute FoCR TMB & CNV-aware MATH heterogeneity, pairwise co-occurrence/exclusivity + 10 Sanchez-Vega oncogenic pathways + cohort comparison, and CCF clonal/subclonal architecture + Williams $1/f$ neutral tail test. |

# Honest Scope Boundaries (Out-of-Scope Gaps)

Report these gaps honestly rather than fabricating workarounds:
- **Upstream alignment & variant calling**: Raw FASTQ/BAM alignment, duplicate marking, germline/somatic calling (Mutect2, Strelka2, SAGE), VEP/SnpEff/PAVE annotation, CNV/SV segmentation (CNVkit, ASCAT, FACETS, PURPLE, ESVEE/LINX), and BAM-level MSI/HRD calling (MSIsensor-pro, CHORD) belong in upstream wrappers (`nf-core/workflows/sarek` or `nf-core/workflows/oncoanalyser`), not this plugin.
- **De novo NMF signature extraction (`SigProfilerExtractor`)**: `gen_signatures.R` performs reference-based NNLS refitting (e.g. COSMIC v3.4) rather than de novo NMF discovery; if `Context` is absent, report the 6-class Ti/Tv fallback and never fabricate SBS96 exposures.
- **Clinical therapy actionability (AMP/ASCO/CAP Tier I)**: Recurrent driver mutations and Sanchez-Vega pathway hits are biological oncogenicity evidence, not automated clinical therapy recommendations; consult `cancer-omics` MCP or curated clinical tier tables.
- **Multi-region phylogenetic tree reconstruction (`PyClone-VI`, `CONIPHER`, `PhyloWGS`)**: `gen_clonality.R` estimates per-variant Binomial multiplicity MLE and CCF with Clopper-Pearson 95% CIs plus Williams $1/f$ neutrality per sample, not joint multi-sample clonal tree clustering.
- **Structural variant (SV) breakpoint & fusion calling**: Complex SV rearrangement signatures (`Manta`, `GRIDSS`, `Delly`) and RNA fusion callers are out of scope.

# Pitfalls & Troubleshooting

- **Never invent `capture_size_mb` for TMB**: WES (~35–50 Mb) and targeted panels (~0.5–3 Mb) have completely different denominators; confirm the assay's callable coding territory before running `gen_tmb_ith.R`.
- **Missing 3-mer `Context` for SBS96**: If starting from annotated VCF, pass `--ref_fasta` to `gen_vcf2maf.R` so `Context` is populated for `gen_signatures.R`.
- **CNV confounding in MATH**: Whenever a `.seg` file exists, pass `--seg` to `gen_tmb_ith.R` so variants inside copy-number altered segments (`|Segment_Mean| >= 0.2`) are excluded from VAF dispersion.
- **HRD/MSI modality disclosure**: `gen_hrd_msi.R` requires allele-specific copy numbers (`nMajor`/`nMinor` or `total_cn`/`minor_cn`) on the matching build (`hg38`/`hg19`); MAF indel ratios without an MSIsensor-pro/Mantis table are proxy surrogates (`MSI-H_proxy`/`MSS_proxy`) only.
- **Purity & copy-number assumptions in CCF**: Always disclose whether `gen_clonality.R` used measured `purity_table`/`segments` or `default_purity`/`default_cn` fallbacks.
