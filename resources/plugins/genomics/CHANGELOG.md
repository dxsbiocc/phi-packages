# Changelog — genomics

## 2.0.0 (2026-12-15)

- Migrated all somatic genomics scripts to the unified R 4.5 + Bioconductor 3.22 (`phi-r`) environment (`environments/r.yaml` and `environments/environment.yml`).
- Added somatic driver dN/dS positive-selection analysis (`gen_driver_dnds`).

## 1.0.0 (2026-12-14)

- Refactor `genomics` into the standard 4-skill omics plugin architecture (`genomics-workflow` orchestrator + `genomics-preprocess`, `genomics-signatures-cnv`, and `genomics-evolution-pathways` executable skills) with 1:1 `tools.yaml` specifications and per-skill `schemas/`.
- Extract shared Python utilities to `lib/_common.py` and update all 10 scripts (`gen_vcf2maf.py`, `gen_inspect.py`, `gen_summary.py`, `gen_fetch_signatures.py`, `gen_signatures.py`, `gen_cnv.py`, `gen_hrd_msi.py`, `gen_tmb_ith.py`, `gen_interactions.py`, `gen_clonality.py`) to resolve `lib/_common.py` cleanly, tag artifact provenance with the owning skill, and use explicit `encoding="utf-8"` for all text I/O.
- Bind `agents/Genomics.md` and executable skills to `phi:base@1` while keeping all existing scientific logic, CLI flags, JSON outputs, and schemas intact.

## 0.4.1 (2026-12-08)

- Redesign plugin `icon.svg` with a unified transparent-background style and visualization-plugin palette for light/dark mode consistency.

## 0.4.0 (2026-11-29)

- Add `gen_fetch_signatures`: downloads, validates (all 96 canonical pyrimidine trinucleotide channels), and SHA-256-caches official Sanger COSMIC v3.4 / v3.3.1 SBS96 mutational signature matrices (`GRCh38`, `GRCh37`, `mm10`), with optional `--exclude_artifacts` filtering (`SBS27`/`SBS43`/`SBS45`–`SBS60`/`SBS95`), for zero-friction `gen_signatures --ref_signatures` execution.

## 0.3.0 (2026-11-26)

- Add `gen_hrd_msi`: computes scarHRD/Marquard genomic scar Homologous Recombination Deficiency (`HRD-LOH`, `TAI`, `LST`, and `hrd_sum`) on hg38/hg19 autosomes from allele-specific CNV segments (ASCAT/Sequenza/FACETS/PURPLE), integrates MSIsensor-pro/Mantis `%` unstable sites or somatic MAF frameshift-indel/indel-to-SNV surrogates, and classifies therapeutic biomarker strata (`HRD_pos_MSS`, `MSI_H`, `HR_proficient_MSS`).
- Add `gen_clonality`: estimates per-variant Cancer Cell Fraction (`CCF`) with Binomial multiplicity MLE and Clopper-Pearson 95% confidence intervals under sample purity and local copy number, separates clonal vs subclonal driver mutations, and evaluates Williams et al. (2016) neutral tail linearity ($M(f) \propto 1/f$, $0.12 \le \text{VAF} \le 0.24$).

## 0.2.0 (2026-11-25)

- Add `gen_vcf2maf`: deterministic converter from VEP (`CSQ`), SnpEff (`ANN`), or ANNOVAR annotated somatic VCFs (`.vcf`/`.vcf.gz`, e.g. `nf-core/sarek` outputs) to GDC-compliant MAF tables, including canonical/severity transcript prioritization, Mutect2/Strelka2 VAF & depth extraction, and optional reference FASTA 3-mer `Context` extraction for downstream `gen_signatures` SBS96 refitting.
- Add contract-1.0.0 `.phi-artifact.json` descriptors and `artifacts` lists across all file-producing tools (`gen_vcf2maf`, `gen_summary`, `gen_tmb_ith`, `gen_interactions`, `gen_signatures`, `gen_cnv`) and update output JSON schemas.

## 0.1.0 (2026-11-24)

Initial release: pure conda-forge downstream somatic cancer genomics plugin
(`toolPrefix: gen`).

- `gen_inspect`: GDC MAF validation, non-synonymous/silent breakdown, VAF/depth
  QC, clinical alignment, and optional CNV `.seg` inspection.
- `gen_summary`: cohort variant summary, 6-class substitution spectrum & Ti/Tv,
  MAF summary dashboard, and waterfall oncoplot (`Multi_Hit`).
- `gen_tmb_ith`: FoCR-compliant TMB (explicit `capture_size_mb` + `min_vaf`)
  and Mroz/Rocco `MATH` intratumor heterogeneity score with optional CNV segment
  exclusion and clinical group testing.
- `gen_interactions`: pairwise Fisher co-occurrence/mutual exclusivity (+ BH
  FDR), Sanchez-Vega (Cell 2018) 10 canonical oncogenic pathways, and
  cohort/clinical-group differential mutation testing (Fisher + OR + forest
  plot).
- `gen_signatures`: SBS96 trinucleotide context spectrum and `scipy.optimize.nnls`
  reference signature refitting with cosine similarity diagnostics.
- `gen_cnv`: CBS/CNVkit `.seg` Fraction Genome Altered (FGA), recurrent gain/loss
  chromosome summaries, and clinical group comparison.
