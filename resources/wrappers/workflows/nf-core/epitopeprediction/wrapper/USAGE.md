# nf-core/epitopeprediction

## Modes
- Somatic VCF neoantigen mode: Provide `input` CSV pointing to somatic VCFs and patient HLA alleles; runs VEP/SnpEff -> peptide extraction -> MHC binding prediction.
- Direct peptide FASTA/TSV mode: Provide pre-extracted peptide tables with `peptide_col_name` and HLA alleles to skip variant annotation.
- Multi-predictor mode: Comma-separated `tools` (e.g. `mhcflurry,mhcnuggets,netmhcpan`).

## Built-in Flags
- Predicts MHC class I (`min_peptide_length_class1`..`max_peptide_length_class1`) and class II binding affinities/ranks across selected predictors.
- Supports `wild_type=true` to compare mutant vs wild-type binding and `wide_format_output=true` for wide summary tables.

## Common Pitfalls
- HLA allele nomenclature must follow standard 4-digit format (e.g. `HLA-A*02:01`, not `A0201`).
- `netmhcpan`/`netmhciipan` are license-restricted and require external binary paths; open-source `mhcflurry`/`mhcnuggets` run out of the box.
- VCF genome assembly must match the VEP cache version to avoid coordinate/transcript mismatches.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (100% Conda-capable for open-source predictors).
- Allocate >= 16 GB RAM for MHCflurry neural-network inference.
