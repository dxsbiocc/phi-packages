---
name: immuno-hla-neoantigen
description: >-
  Summarize 2-field/4-digit HLA-I/II typing cohorts (allele frequencies,
  homozygosity, HED/supertype metrics) and prioritize somatic neoantigen
  peptides by MHC presentation, agretopicity, expression, clonality, and
  self-similarity.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - Immunoinformatics
---

# Role & Scope

Summarize 2-field/4-digit HLA-I/II typing cohorts (allele frequencies, homozygosity, HED/supertype metrics) and prioritize somatic neoantigen peptides by MHC presentation, agretopicity, expression, clonality, and self-similarity. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `imm_hla_summary.py` | Standardize OptiType/arcasHLA/seq2HLA/HLA-LA calls to 2-field alleles and compute HLA-I evolutionary divergence (HED) | [Usage](#imm_hla_summarypy) |
| `imm_neoantigen_prioritize.py` | Prioritize somatic neoantigens by MHC presentation, agretopicity (MT/WT ratio), clonality, and tumor expression | [Usage](#imm_neoantigen_prioritizepy) |

---

## `imm_hla_summary.py`

### When to Use
- Standardize OptiType, arcasHLA, seq2HLA, HLA-LA, and cohort HLA tables to 2-field (4-digit) alleles across Class I (HLA-A/B/C) and Class II (HLA-DRB1/DQB1/DPB1), flag Class I homozygosity, and compute approximate pocket-Grantham HLA Evolutionary Divergence (HED).
- **Upstream raw-read HLA genotyping**: When starting from raw DNA/RNA FASTQ or BAM files rather than called HLA tables, run the vendored `nf-core/workflows/hlatyping` v2.2.0 wrapper (`samplesheet.csv`: `sample,fastq_1,fastq_2,bam,seq_type` with `seq_type` in `dna|rna`; `tools: optitype` or `optitype,hlahd`) first, then pass its `optitype/*/*_result.tsv` outputs into `imm_hla_summary.py`. Note: `imm_hla_summary.py` parses OptiType `*_result.tsv` natively, whereas HLA-HD (`hlahd/<sample>/result/<sample>_final.result.txt`, headerless `locus\tallele1\tallele2`) must be reformatted into a wide/long cohort table (`sample,A1,A2,...,DRB1_1,DRB1_2` or `sample,allele`) before passing Class II calls into `imm_hla_summary.py`.

### How to Use
```bash
python ./scripts/imm_hla_summary.py \
  --hla_inputs <hla_inputs> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `imm_neoantigen_prioritize.py`

### When to Use
- Prioritize candidate neoantigens from upstream MHC binding predictions or somatic peptide tables (with built-in anchor-motif PSSM IC50 estimation), computing Differential Agretopicity Index (DAI), anchor vs TCR-contact mutation status, foreignness/hydropathy, TPM/VAF/CCF gates, and composite immunogenicity score (0..100).
- **Upstream MHC binding prediction (`nf-core/workflows/epitopeprediction` v3.2.0)**: When starting from somatic VCFs (from `sarek`/`oncoanalyser`), protein FASTAs, or raw peptide TSVs + patient HLA alleles (from `hlatyping`), run `nf-core/workflows/epitopeprediction` (`samplesheet.csv`: `sample,alleles,mhc_class,filename`; defaults to MIT-licensed `mhcflurry` with `wild_type: true` so WT counterparts are predicted alongside MT peptides for accurate DAI—note `netmhcpan`/`netmhciipan`/`mixmhcpred` require separate user-supplied academic/commercial licenses). Pass its long-format `predictions/<sample>.tsv` directly into `imm_neoantigen_prioritize.py`, which automatically converts `epitopeprediction`'s normalized `0..1` `BA` score back to nM IC50 (`50000 ** (1 - BA)`), preserves MHC-II heterodimers (e.g. `HLA-DPA1*01:03/DPB1*104:01`), matches `peptide_origin == WT` rows within the same `predictor` for DAI, and falls back to calibrated `%Rank`-to-IC50 conversion for rank-only predictors (`mixmhcpred`/`mixmhciipred` where `BA = NaN`).

### How to Use
```bash
python ./scripts/imm_neoantigen_prioritize.py \
  --candidates <candidates> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

# Pitfalls & Troubleshooting

- **2-field (4-digit) HLA resolution requirement**: Peptide-MHC binding depends on the peptide-binding groove (2-field resolution, e.g. `HLA-A*02:01`); flag 1-field calls as insufficient for reliable affinity prediction.
- **Agretopicity & self-tolerance**: Strong mutant MHC binding alone is insufficient—check the mutant-to-wildtype affinity ratio (agretopicity), clonal VAF/CCF, and RNA expression to prioritize truly immunogenic neoantigens.
- **Upstream MHC binding**: Generate peptide-MHC affinity predictions with NetMHCpan or MHCflurry before prioritizing neoantigens with `imm_neoantigen_prioritize.py`.
