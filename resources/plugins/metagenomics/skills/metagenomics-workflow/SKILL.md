---
name: metagenomics-workflow
description: >-
  Orchestrate heavy upstream microbiome & metagenomics processing via Nextflow
  wrappers (public FASTQ ingestion via local/modules/sra-fastq-fetch or
  nf-core/workflows/fetchngs, multi-classifier shotgun profiling via
  nf-core/workflows/taxprofiler, amplicon denoising via
  nf-core/workflows/ampliseq, MAG assembly/binning via nf-core/workflows/mag,
  viral genome assembly/consensus/lineage surveillance via
  nf-core/workflows/viralrecon, plus kneaddata, kraken2, metaphlan, humann3,
  checkm2, drep, lefse, virsorter2, dramv) and route downstream outputs to
  metagenomics-profiling,
  metagenomics-amplicon, or metagenomics-mag.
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
| Public SRA / ENA / GEO / BioProject accessions (`GSE*`, `PRJNA*`, `SRP*`, `SRR*`) | `local/modules/sra-fastq-fetch` or `nf-core/workflows/fetchngs` | Verified `FASTQ.gz` + schema-compliant `samplesheet.csv` (`target_pipeline: "taxprofiler"` / `"ampliseq"` / `"mag"`) |
| Shotgun multi-classifier taxonomic profiling (short & long reads) | `nf-core/workflows/taxprofiler` | Standardized TaxPasta / Kraken2 / Bracken / MetaPhlAn / mOTUs / Sylph tables → `metagenomics-profiling` (`mg_merge.R` → `mg_diversity.R` / `mg_differential.R`) |
| 16S / 18S / ITS amplicon FASTQs | `nf-core/workflows/ampliseq` | ASV count table + rooted tree → `metagenomics-amplicon` (`mg_unifrac.R`) & `metagenomics-profiling` |
| Single-step shotgun host decontamination or functional profiling | `local/modules/kneaddata`, `nf-core/modules/kraken2-kraken2`, `nf-core/modules/metaphlan-metaphlan`, `nf-core/modules/humann3-humann` | Host-depleted FASTQs or single-tool pathway/taxon tables → `metagenomics-profiling` |
| Shotgun assembly, binning & MAG recovery | `nf-core/workflows/mag`, `nf-core/modules/checkm2-predict`, `nf-core/modules/drep-dereplicate` | QUAST/CheckM2/GTDB-Tk/CoverM/dRep/eggNOG/tree → `metagenomics-mag` |
| Metagenome / MAG functional screening (ARG, AMP, BGC) | `nf-core/workflows/funcscan` | AMRFinderPlus/ABRicate/RGI (`arg/`, `reports/hamronization_summarize/`), AMP (`reports/ampcombi2/`), BGC (`reports/combgc/`) → `metagenomics-mag` (`mg_mag_traits.R`) |
| Viral genome assembly, consensus calling & lineage/wastewater surveillance (Illumina & Nanopore) | `nf-core/workflows/viralrecon` | Viral BAMs, iVar/BCFtools/ARTIC VCFs, consensus FASTAs, SnpEff long tables, Pangolin/Nextclade lineage calls, Freyja demix proportions, and SPAdes/Unicycler/Minia assemblies |
| LEfSe cladograms & virome mining | `local/modules/lefse-format`, `local/modules/lefse-run`, `local/modules/lefse-cladogram`, `local/modules/virsorter2`, `local/modules/dramv` | External wrapper outputs (report alongside downstream tables) |

# Stage 0 → `nf-core/workflows/taxprofiler` Quickstart

1. **Fetch public shotgun reads** (if starting from accessions):
   - Local / multi-mirror resumable fetch: `local/modules/sra-fastq-fetch` with `target_pipeline: "taxprofiler"` (emits `sample,run_accession,instrument_platform,fastq_1,fastq_2,fasta` with normalized `taxprofiler` platform enums and empty `fastq_2` on ONT/PacBio long reads).
   - Large HPC cohort / `--skip_download` preview: `nf-core/workflows/fetchngs` with `nf_core_pipeline: "taxprofiler"`.
2. **Prepare `databases.csv`** (`tool,db_name,db_params,db_type,db_path`) pointing to user-confirmed local profiler databases (e.g. `kraken2`, `bracken`, `metaphlan`, `motus`, `sylph`), then launch `nf-core/workflows/taxprofiler` with `perform_shortread_qc: true`, `perform_runmerging: true`, and `run_profile_standardisation: true` (`standardisation_taxpasta_format: "tsv"`).
3. **Hand off to `metagenomics-profiling`**: filter or merge `${outdir}/taxpasta/*.tsv` (via `mg_merge.R --input_dir ${outdir}/taxpasta --format auto --rank S`, or pass single-rank Bracken/mOTUs TaxPasta tables directly) or per-sample Kraken2/Bracken/MetaPhlAn reports (`mg_merge.R`) into `mg_diversity.R`, `mg_differential.R`, and `mg_function.R`.

# Database & Compute Gates

- **Confirm disk space & user consent first**: Large reference databases (GTDB-Tk ~80+ GB, Kraken2 standard ~50+ GB, MetaPhlAn/HUMAnN ~20+ GB) must not be downloaded silently.
- **Bracken requires Kraken2**: When enabling `run_bracken: true` in `nf-core/workflows/taxprofiler`, always set `run_kraken2: true` and supply both `kraken2` and `bracken` rows in `databases.csv`.
- **Host removal requires FASTA**: When enabling `perform_shortread_hostremoval: true` or `perform_longread_hostremoval: true`, always provide `hostremoval_reference`.
- **Amplicon hypervariable region check**: Verify primer region (V3–V4 vs V4 vs full-length 16S) before running `nf-core/workflows/ampliseq`.
- **Read-based before MAG assembly**: On shotgun data, run read-based profiling (`nf-core/workflows/taxprofiler` → `metagenomics-profiling`) first for fast community & differential answers; trigger `nf-core/workflows/mag` only when genome recovery or MAG-resolved traits are required.
- **Viral surveillance (`nf-core/workflows/viralrecon`) gates**: Always specify `platform` (`illumina` or `nanopore`). For Illumina, `input` (`sample,fastq_1,fastq_2`, matching `sra-fastq-fetch --target_pipeline generic`) is required; for Nanopore, `fastq_dir` is required while `input` (`sample,barcode`) is optional and `barcode` must be an integer (`1` → `barcode01`, never `"barcode01"`). Never leave `primer_set`/`primer_set_version` silently defaulted to obsolete ARTIC V3 on modern SARS-CoV-2 amplicon cohorts—match the wet-lab scheme explicitly (e.g. `4.1` or `5.3.2`), and use R10.4.1 Dorado/Clair3 models rather than legacy R9.4.1 Medaka configs for current ONT runs. For offline runs, supply local `kraken2_db`, `nextclade_dataset`, and `freyja_barcodes`/`freyja_lineages` (or set `kraken2_assembly_host_filter: false` / `skip_freyja: true` / `skip_nextclade: true`).
