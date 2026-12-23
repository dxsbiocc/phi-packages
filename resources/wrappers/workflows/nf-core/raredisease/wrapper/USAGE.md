# nf-core/raredisease

## Modes
- WGS/WES clinical germline (`analysis_type='wgs'` or `'wes'`): Provide family/singleton `input` CSV (`sample,lane,fastq_1,fastq_2,sex,phenotype,case_id,paternal_id,maternal_id`) and reference `fasta`/`fai`/`sequence_dictionary`.
- Mitochondrial analysis (`analysis_type='mito'`): Dedicated shifted-reference chrM calling.
- Caller & aligner selection: Choose `aligner` (`bwamem2`, `bwa`, `sentieon`) and `variant_caller` (`deepvariant`, `sentieon`, `gatk`).

## Built-in Flags
- Performs alignment, SNV/indel calling, SV (Manta/TIDDIT), repeat expansions (ExpansionHunter), mobile elements, VEP/RankScore clinical prioritization, and pedigree QC.
- Outputs annotated/ranked VCFs, BAM/CRAMs, and MultiQC report in `outdir`.

## Common Pitfalls
- `deepvariant` and `parabricks` callers require Docker/Singularity; open-source sub-paths work under Conda (134/137 processes).
- Pedigree IDs (`case_id`, `paternal_id`, `maternal_id`) and `sex`/`phenotype` codes must follow PLINK conventions (`1`=male, `2`=female, `1`=unaffected, `2`=affected).
- Clinical annotation requires pre-staged VEP cache, gnomAD, and CADD/ClinVar databases.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (134/137 processes Conda-capable; DeepVariant requires container).
- Allocate >= 64 GB RAM for WGS trio alignment and annotation.
