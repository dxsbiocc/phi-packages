# nf-core/hlatyping

## Modes
- Default OptiType 4-digit Class I typing: Provide `input` CSV of DNA/RNA FASTQ or BAM files with `seqtype` (`dna` or `rna`).
- Multi-tool typing: Set `tools` to include `optitype` and/or `hlahd` (requires local `hlahd_path` binary).

## Built-in Flags
- Extracts HLA-region reads via Yara/BWA, runs integer linear programming (`solver='glpk'` or `'cbc'`) in OptiType, and reports 4-digit HLA-A/B/C alleles.
- Outputs per-sample allele TSVs and coverage plots in `outdir`.

## Common Pitfalls
- Mismatched `seqtype` (`dna` vs `rna`) severely degrades OptiType accuracy because reference transcripts differ from genomic HLA loci.
- BAM inputs must retain unmapped/HLA-region reads; heavily filtered BAMs miss polymorphic HLA alleles.
- `hlahd` is license-gated and will fail unless `hlahd_path` points to a pre-installed HLA-HD directory.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (100% Conda-capable for OptiType).
- Moderate resource footprint (8 CPUs, 16 GB RAM).
