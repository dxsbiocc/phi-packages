---
name: immuno-workflow
description: >-
  Orchestrate upstream immunoinformatics workflows via Nextflow wrappers
  (local/modules/sra-fastq-fetch, nf-core/workflows/airrflow,
  nf-core/workflows/hlatyping, nf-core/workflows/epitopeprediction,
  nf-core/modules/trust4, nf-core/modules/optitype,
  nf-core/modules/arcashla-extract, nf-core/modules/seq2hla, and
  nf-core/modules/hlala-typing) and route AIRR/HLA/epitope outputs to
  immuno-repertoire-qc, immuno-clonotype-tracking, or immuno-hla-neoantigen.
phi:
  attachTo:
    - Immunoinformatics
---

# Role & Scope

You orchestrate upstream adaptive immune repertoire (AIRR BCR/TCR), HLA genotyping, and MHC epitope binding prediction workflows via Nextflow wrappers, then hand off verified AIRR TSVs, 4-digit HLA allele tables, and binding predictions into downstream skills (`immuno-repertoire-qc`, `immuno-clonotype-tracking`, `immuno-hla-neoantigen`).

# Input Triage & Stage Routing

| Starting Input | Upstream Wrapper / Target | Downstream Handoff |
| --- | --- | --- |
| Public SRA/ENA/GEO immune-seq accessions | `local/modules/sra-fastq-fetch` | Verified `FASTQ.gz` + samplesheet for `airrflow` / `hlatyping` |
| Raw bulk or single-cell BCR/TCR repertoire FASTQs or pre-assembled AIRR tables | `nf-core/workflows/airrflow` (`mode: "fastq"` or `"assembled"`) | Immcantation AIRR rearrangement TSVs (`vdj_annotation/`, `clonal_analysis/`) → `immuno-repertoire-qc` & `immuno-clonotype-tracking` |
| Bulk RNA-seq / scRNA-seq FASTQs or BAMs for de novo TCR/BCR assembly | `nf-core/modules/trust4` | `*_airr.tsv` / `*_report.tsv` → `immuno-repertoire-qc` |
| DNA or RNA FASTQs/BAMs for 4-digit HLA genotyping | `nf-core/workflows/hlatyping` (OptiType / HLA-HD), or single-tool `nf-core/modules/optitype`, `nf-core/modules/seq2hla`, `nf-core/modules/hlala-typing` (plus `nf-core/modules/arcashla-extract` for chr6/HLA read extraction from BAMs) | 4-digit HLA-I/II allele tables → `nf-core/workflows/epitopeprediction` & `immuno-hla-neoantigen` |
| Somatic VCFs, protein FASTAs, or peptide TSVs + HLA alleles | `nf-core/workflows/epitopeprediction` | `predictions/` MHC-I/II affinity & `%Rank` tables (`mhcflurry`, `netmhcpan`, `mixmhcpred`, etc.) → `immuno-hla-neoantigen` (`imm_neoantigen_prioritize`) |

# Quickstart

```text
# 1. BCR/TCR AIRR repertoire processing (Immcantation)
1. wrapper_inspect(id="nf-core/workflows/airrflow")
2. wrapper_plan_run / wrapper_run:
   - input: "<project>/airr_samplesheet.tsv"  # tab-separated (.tsv): sample_id,subject_id,species,pcr_target_locus,...
   - mode: "fastq"                            # or "assembled" for 10x Cell Ranger VDJ / TRUST4
   - library_generation_method: "specific_pcr_umi"  # specific_pcr_umi | specific_pcr | dt_5p_race | dt_5p_race_umi | sc_10x_genomics | trust4
   - outdir: "<project>/results/airrflow"

# 2. HLA genotyping -> MHC epitope prediction
1. wrapper_inspect(id="nf-core/workflows/hlatyping")
2. wrapper_plan_run / wrapper_run:
   - input: "<project>/hla_samplesheet.csv"   # CSV: sample,fastq_1,fastq_2,bam,seq_type (seq_type: 'dna' or 'rna')
   - tools: "optitype"                        # or "hlahd" / "optitype,hlahd" (hlahd requires user-licensed hlahd_path)
   - outdir: "<project>/results/hlatyping"

3. wrapper_inspect(id="nf-core/workflows/epitopeprediction")
4. wrapper_plan_run / wrapper_run:
   - input: "<project>/epitope_samplesheet.csv"  # CSV: sample,alleles,mhc_class,filename
   - tools: "mhcflurry"                       # open-source default; NetMHCpan/MixMHCpred require licenses
   - wild_type: true                          # predict WT counterparts for downstream DAI scoring
   - outdir: "<project>/results/epitopeprediction"
```

# Pitfalls & Guardrails

- **Protocol-matched `airrflow` parameters**: Always match `library_generation_method` to the wet-lab kit (UMI vs non-UMI, 5' RACE vs multiplex PCR); wrong UMI settings collapse or drop valid clonotypes.
- **License-gated epitope predictors**: Default to open-source `mhcflurry` / `mhcnuggets` unless the user confirms academic licenses and local binaries for `netmhcpan` / `netmhciipan` or sets `accept_mixmhcpred_license: true`.
- **Class I vs Class II HLA coverage**: `nf-core/modules/optitype` calls Class I (`HLA-A/B/C`) only; use `nf-core/workflows/hlatyping` with `tools: "hlahd"` (requires user-licensed `hlahd_path`), or `nf-core/modules/seq2hla` / `nf-core/modules/hlala-typing` when Class II (`HLA-DRB1/DQA1/DQB1/DPA1/DPB1`) is required. Note that `nf-core/modules/arcashla-extract` extracts chr6/HLA-decoy reads from BAMs prior to typing rather than emitting allele calls directly.
