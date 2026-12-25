# Changelog

All notable changes to `phi-packages` are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this repository adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).
The `version` field in `package.json` is the single source of truth for wrapper package release versions published to the official Phi registry (`https://phi.omicsagent.cn/api/registry/`).

## [1.1.5] - 2026-12-25

### Fixed
- **Catalog & Release Script Validation (`scripts/prepare-catalog.mjs`, `scripts/release.mjs`)**: Added strict SemVer validation for CLI `--wrapper-version`, replaced locale-dependent prerelease sorting with standard SemVer prerelease comparison, and enforced non-empty release notes in `CHANGELOG.md` before cutting a release.
- **CI Guard Config Parser (`tests/test_wrapper_format.py`)**: Hardened `_parse_withname_blocks` to ignore braces inside comments (`//`, `/* ... */`) and quoted string literals.

## [1.1.4] - 2026-12-25

### Fixed
- **Subworkflow Chained-Step `ext.prefix` Preservation (41 subworkflows)**: Preserved upstream `tests/nextflow.config` `ext.prefix` disambiguation rules across all 41 remaining `subworkflows/nf-core/*` wrappers (including `bam_split_by_region`, `bam_dedup_stats_samtools_umitools`, `bam_tumor_only_somatic_variant_calling_gatk`, `faa_seqfu_seqkit`, `fastq_align_*`, `vcf_annotate_*`, `vcf_gather_bcftools`, `vcf_impute_*`, `mmseqs_fasta_cluster`, etc.), eliminating chained-step filename collisions across all 117 subworkflows.
- **Paired-End & Single-End Adaptive Reads Input (6 subworkflows)**: Upgraded `fastq_align_bwa`, `fastq_align_bowtie2`, `fastq_align_bwaaln`, `fastq_align_star`, `fastq_align_mapad`, and `fastq_fetch_clean_hostile` from bare `Channel.fromPath` to `.collect()`-based adaptive grouping so both single-end files (`single_end: true`) and paired-end globs (`[R1, R2]`, `single_end: false`) work out of the box.
- **Workflow Plugin Compatibility (`nf-core/smrnaseq`)**: Disabled the optional `nf-co2footprint@1.4.1` plugin in `workflows/nf-core/smrnaseq/nextflow.config` which is not resolvable in default Nextflow 26 plugin repositories.

### Added
- **CI Guard (`tests/test_wrapper_format.py`)**: Added `test_subworkflow_wrappers_preserve_upstream_ext_prefix` (22nd guard) to ensure future subworkflow updates never drop upstream `ext.prefix` disambiguation.
- **Workflows & Vertical Subworkflows GPU Verification**: Validated all 29 top-level workflows against Nextflow 26.04.6 `-profile singularity` (29/29 PASS) and verified 7 additional L2 real-container subworkflow runs (`bam_split_by_region`, `vcf_gather_bcftools`, `faa_seqfu_seqkit`, paired-end `fastq_align_bwa`, paired-end `fastq_align_bowtie2`, `bam_variant_calling_sort_freebayes_bcftools`, and `mmseqs_fasta_cluster`).

## [1.1.3] - 2026-12-25

### Fixed
- **Subworkflow Chained-Step Naming & Default Args Repair (5 subworkflows)**: Added missing `ext.prefix` disambiguation (and safe default `ext.args` where required) in `wrapper/nextflow.config` for `nf-core/bam_markduplicates_samtools`, `nf-core/fastq_preprocess_seqkit`, `nf-core/bam_subsampledepth_samtools`, `nf-core/bam_markduplicates_picard`, and `nf-core/bam_variant_calling_sort_freebayes_bcftools`, preventing input/output filename collisions across chained steps.
- **Workflow Expired Singularity Mirror Fallback (3 workflows)**: Enabled `ext.singularity_pull_docker_container = true` for `nf-core/nanoseq`, `nf-core/epitopeprediction`, and `nf-core/ampliseq` so Singularity/Apptainer avoids expired `containers.biocontainers.pro` TLS endpoints.
- **Release Script Hardening (`scripts/release.mjs`)**: Added CLI flag validation, strict semver increment enforcement, pre-bump CI guard rollback safety, and `git commit --only` scoping.

### Added
- **Expanded CI Guard (`tests/test_wrapper_format.py`)**: Extended `test_no_expired_biocontainers_pro_without_docker_fallback` to cover both `modules/` and `workflows/`.
- **Subworkflows L2 Real-Container Verification (13/13 PASS)**: Verified 13 multi-module subworkflows end-to-end in real Apptainer containers on GPU (`bam_sort_stats_samtools`, `bam_stats_samtools`, `fasta_bgzip_index_dict_samtools`, `fasta_clean_faidx`, `bedgraph_bedclip_bedgraphtobigwig`, `mafft_align`, `fastq_trim_fastp_fastqc`, `fastq_preprocess_seqkit`, `bam_markduplicates_samtools`, `bam_subsampledepth_samtools`, `bam_markduplicates_picard`, `fastq_align_bwa`, `fastq_align_bowtie2`).

## [1.1.2] - 2026-12-25

### Fixed
- **Wrapper Control-Byte & Parameter Declaration Repair (7 modules)**: Removed stray `\x01` control bytes and restored missing `params.args` / `params.outdir` declarations in `nf-core/macs2/callpeak`, `nf-core/macs3/callpeak`, `nf-core/genrich`, `nf-core/arcashla/extract`, `nf-core/sratools/fasterqdump`, `nf-core/samtools/fastq`, and `nf-core/samtools/collatefastq`.
- **DIA-NN Expired Singularity Mirror Fallback (2 modules)**: Enabled `ext.singularity_pull_docker_container = true` in `nf-core/diann` and `nf-core/diann/insilicolibrarygeneration` so Singularity/Apptainer pulls `docker.io/biocontainers/diann:v1.8.1_cv1` instead of the expired `containers.biocontainers.pro` TLS endpoint.
- **Comet Wrapper Contract (`nf-core/comet`)**: Marked `fasta` and `comet_params` as `required: true` in `wrapper/wrapper.yaml` to match upstream `main.nf` requirements.

### Added
- **Release Helper (`scripts/release.mjs`)**: Added `npm run release` (`node scripts/release.mjs <patch|minor|major|X.Y.Z> [--dry-run] [--tag]`) to validate semver, verify `CHANGELOG.md`, run CI guards, bump `package.json`, and create annotated release tags.
- **CI Guards (`tests/test_wrapper_format.py`)**:
  - `test_no_control_characters_in_wrapper_files`
  - `test_no_expired_biocontainers_pro_without_docker_fallback`
- **Vertical-Domain L2 Real-Container Verification (22/22 PASS)**: Verified 22 modules end-to-end in real containers across 9 domains (proteomics: `diann`, `diann/insilicolibrarygeneration`, `comet`; epigenomics: `macs2/callpeak`, `macs3/callpeak`, `deeptools/bamcoverage`, `genrich`, `homer/annotatepeaks`; immunoinformatics: `trust4`, `arcashla/extract`; phylogenetics/MSA: `mafft/align`, `clustalo/align`, `iqtree`; methylation: `bismark/genomepreparation`, `methyldackel/extract`; variant calling: `freebayes`, `gatk4/markduplicates`; transcriptomics: `stringtie/stringtie`, `gffread`; single-cell: `anndata/barcodes`; and `samtools/fastq`, `samtools/collatefastq`).

## [1.1.1] - 2026-12-25

### Fixed
- **Same-Extension Input/Output Overwrite & Collision Disambiguation (121 modules)**: Added `ext.prefix = { "${meta.id}.out" }` to all 121 module wrappers whose upstream process accepts and writes the same file extension directly via `${prefix}<ext>` (`.vcf.gz`, `.bam`, `.bed`, `.vcf`, `.fasta`/`.fa`, `.bed.gz`, `.h5ad`, `.bcf`, `.gtf`, etc.), preventing both upstream collision errors (28 modules) and silent Nextflow symlink truncation of source files (93 modules).
- **Paired-End Reads & `meta.single_end` Propagation (11 modules)**:
  - Fixed paired-end read grouping in `nf-core/hostile/clean`, `nf-core/pypolca/run`, `nf-core/deacon/filter`, and `nf-core/trust4` (also allowing `trust4` to run directly from `reads` without `bam`).
  - Added `params.single_end` propagation (`wrapper/main.nf` + `wrapper/wrapper.yaml`) to `nf-core/macs2/callpeak`, `nf-core/macs3/callpeak`, `nf-core/arcashla/extract`, `nf-core/genrich`, `nf-core/samtools/fastq`, `nf-core/samtools/collatefastq`, and `nf-core/sratools/fasterqdump`.

### Added
- **CI Guards (`tests/test_wrapper_format.py`)**:
  - `test_same_extension_direct_output_prefix_disambiguated`
  - `test_meta_single_end_and_list_reads_propagated`

## [1.1.0] - 2026-12-25

### Added
- **Unified `USAGE.md` contracts**: Added standardized `wrapper/USAGE.md` documentation across all 2,227 wrappers for deterministic Agent parameter injection.
- **3-Runtime Environment Coverage**: Expanded Conda, Docker, and Singularity/Apptainer profile coverage across all wrappers so hosts can select engines by probed capability priority.
- **Automated CI Guards** (`tests/test_wrapper_format.py`, `tests/test_plugin_workflow_alignment.py`, `tests/release-version.test.mjs`):
  - Enforced plugin/workflow registry ID alignment.
  - Guarded optional secondary `path` inputs against unconditional `Channel.fromPath(..., checkIfExists: true)` crashes.
  - Guarded upstream input/output filename collision assertions and direct FASTQ symlink overwrite risks with `ext.prefix`.
  - Guarded against unflattened `.collect()` paired with `groups.size()`.
  - Enforced `package.json` semver and `CHANGELOG.md` release entry parity.
- **Empirical L1 + L2 Verification**: Completed L1 verification across all 2,227 wrappers and 162/162 real-container L2 end-to-end runs covering short-read DNA/RNA/ChIP-seq, DIA proteomics, long-read (Nanopore/PacBio), metagenomics/microbial genomics, and single-cell/UMI domains.

### Changed
- **CUT&RUN Workflow Alignment**: Retired the custom `local/workflows/cutandrun` workflow and aligned `chromatin-profiling` to the official `nf-core/cutandrun` (3.2.2) workflow.
- **Registry Build Versioning**: Updated `scripts/prepare-catalog.mjs` to default `--wrapper-version` from `package.json`'s `version` field so existing Phi desktop clients automatically detect wrapper upgrades.

### Fixed
- **DIA-NN (`nf-core/modules/diann`)**: Filtered `ms_files` directory inputs to MS extensions (`.raw`/`.mzML`/`.wiff`/`.dia`/`.d`), auto-injected `--fasta-search --predictor` in library-free mode, and verified end-to-end on real DIA proteomics data.
- **Optional Secondary Inputs (219 modules / 372 inputs)**: Guarded optional secondary `path` inputs in `wrapper/main.nf` and marked them `required: false` in `wrapper.yaml` (including `clustalo/align`, `quast`, `mosdepth`, `mafft/align`, and `scripts/generate-wrappers.py`).
- **Input/Output Filename Collisions & Symlink Overwrites (104 modules)**: Added `ext.prefix` disambiguation to 94 modules with upstream collision guards (including `gffread`) and 10 direct-FASTQ-output modules (`rasusa`, `nanofilt`, `nanolyse`, `porechop/porechop`, `khmer/normalizebymedian`, `seqtk/mergepe`, `artic/guppyplex`, `fgumi/fastq`, `spring/decompress`, `wipertools/fastqgather`) to prevent Nextflow symlink truncation of source inputs.
- **Nextflow `.collect()` Flattening (5 modules)**: Changed `.collect()` to `.collect(flat: false)` in `racon`, `miniasm`, `resfinder/run`, `spaceranger/count`, and `t1k/run`.
- **Paired-End & Single-Cell Read Grouping**: Fixed `spades` (single-end `meta.single_end` + paired-end `fromFilePairs`) and `kallistobustools/count` (10x R1/R2 pairing via `fromFilePairs`), and added default `ext.args` for `faa_seqfu_seqkit`.

## [1.0.0] - 2026-10-08

### Added
- Initial public release of `phi-packages` containing standalone skills, MCP connectors, domain plugins, and 2,227 Nextflow wrapper adapters.
