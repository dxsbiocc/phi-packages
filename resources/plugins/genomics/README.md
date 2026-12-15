# genomics

Downstream somatic cancer genomics plugin (`2.0.0`, `toolPrefix: gen`, R 4.5 / Bioconductor 3.22 environment `plugin:genomics`, 4 skills, 11 tools).

## Architecture

- **`lib/_common.R`** — Shared MAF/CNV/clinical parsers, VAF normalization, SBS96 pyrimidine folding, Sanchez-Vega pathway & cancer driver catalogs, hg38/hg19 chromosome/centromere tables, BH FDR, and `.phi-artifact.json` provenance helpers.
- **`skills/genomics-workflow/`** — Orchestrator skill for input triage, stage routing, and scope boundaries.
- **`skills/genomics-preprocess/`** — VCF-to-MAF conversion, MAF/clinical/CNV inspection, and cohort summary/oncoplot tools (`gen_vcf2maf`, `gen_inspect`, `gen_summary`).
- **`skills/genomics-signatures-cnv/`** — COSMIC SBS96 fetch & NNLS signature refitting, CNV FGA profiling, and scarHRD/MSI biomarker stratification (`gen_fetch_signatures`, `gen_signatures`, `gen_cnv`, `gen_hrd_msi`).
- **`skills/genomics-evolution-pathways/`** — FoCR TMB & CNV-aware MATH heterogeneity, co-occurrence/exclusivity & Sanchez-Vega pathways, and CCF clonal architecture (`gen_tmb_ith`, `gen_interactions`, `gen_clonality`, `gen_driver_dnds`).

## Scope & Division of Work

- **Upstream (out of scope here)**: raw FASTQ alignment, duplicate marking, germline/somatic variant calling, VEP/SnpEff annotation, CNV segmentation, and BAM-level MSI site scanning (`nf-core/sarek`, Mutect2, Strelka2, VEP, CNVkit/ASCAT, MSIsensor-pro).
- **Live database queries**: GDC, cBioPortal, and PDC lookups run via the `cancer-omics` MCP connector.
- **This plugin (`gen_*`, 11 tools across 3 executable skills)**:
  - **`genomics-preprocess`**:
    - `gen_vcf2maf` — convert annotated somatic VCFs (`.vcf`/`.vcf.gz` from `nf-core/sarek` VEP `CSQ`, SnpEff `ANN`, or ANNOVAR) to GDC-compliant MAF tables with severity-prioritized transcript selection, VAF/depth extraction, and optional FASTA 3-mer `Context` extraction for SBS96 signatures.
    - `gen_inspect` — validate GDC MAF fields, non-synonymous/silent breakdown, VAF/depth coverage, clinical table alignment, and optional CNV `.seg` file.
    - `gen_summary` — cohort mutation summary, 6-class substitution spectrum and Ti/Tv ratio, top mutated genes, MAF summary dashboard, and waterfall oncoplot (`Multi_Hit` tracking).
  - **`genomics-signatures-cnv`**:
    - `gen_fetch_signatures` — download, validate (all 96 canonical pyrimidine channels), and SHA-256-cache official Sanger COSMIC v3.4 / v3.3.1 SBS96 mutational signature matrices (`GRCh38` / `GRCh37` / `mm10`, optional `--exclude_artifacts`) for `gen_signatures`.
    - `gen_signatures` — SBS96 trinucleotide spectrum extraction and `scipy.optimize.nnls` reference signature refitting (e.g. COSMIC v3.4) with cosine similarity evaluation; cleanly falls back to 6-class Ti/Tv with an explicit gap note when trinucleotide context is absent.
    - `gen_cnv` — CBS/CNVkit `.seg` parsing, per-sample Fraction Genome Altered (FGA), recurrent gain/loss chromosome/segment summary, and optional clinical group comparison.
    - `gen_hrd_msi` — scarHRD/Marquard genomic scar HRD scoring (`HRD-LOH`, `TAI`, `LST`, `hrd_sum` against clinical cutoff `42`) from allele-specific CNV segments (ASCAT/Sequenza/FACETS/PURPLE) combined with MSIsensor-pro / Mantis MSI tables or MAF indel/frameshift surrogates for biomarker stratification (`HRD_pos_MSS`, `MSI_H`, `HR_proficient_MSS`).
  - **`genomics-evolution-pathways`**:
    - `gen_tmb_ith` — FoCR-compliant TMB (`mutations / capture_size_mb` with explicit target territory and VAF/coding filters) and Mroz/Rocco `MATH` intratumor heterogeneity score (optionally excluding CNV-altered segments).
    - `gen_interactions` — pairwise Fisher's exact test for somatic co-occurrence/mutual exclusivity (+ BH FDR), Sanchez-Vega (Cell 2018) 10 canonical oncogenic signaling pathways, and cohort/clinical-group differential mutation testing (Fisher + OR).
    - `gen_clonality` — McGranahan/PyClone-inspired Cancer Cell Fraction (`CCF`) estimation with Binomial multiplicity MLE, Clopper-Pearson 95% CI, clonal vs subclonal driver attribution, and Williams et al. (2016) neutral subclonal tail ($M(f) \propto 1/f$) $R^2$ testing.
    - `gen_driver_dnds` — somatic driver positive-selection dN/dS analysis across coding mutations with BH FDR control.
