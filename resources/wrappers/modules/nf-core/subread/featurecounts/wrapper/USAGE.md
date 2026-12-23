# featureCounts

## Modes
- Gene-level counting (default): Supply aligned `bams` + `annotation` (GTF/GFF) and set `strandedness` (`unstranded`, `forward`, `reverse`).
- Paired-end fragment counting: Pass `-p --countReadPairs` in `args` for paired-end RNA-seq.
- Custom feature/attribute: Pass `-t exon -g gene_id` (or `-g gene_name`) in `args`.

## Built-in Flags
- Maps `strandedness` (`unstranded`->`-s 0`, `forward`->`-s 1`, `reverse`->`-s 2`) automatically.
- Outputs `*.featureCounts.tsv` and `*.featureCounts.tsv.summary`.

## Common Pitfalls
- Wrong `strandedness` (e.g. `forward` instead of `reverse` for Illumina TruSeq) drops assigned reads to <5%.
- Name-sorted BAMs are preferred for paired-end counting; coordinate-sorted BAMs force featureCounts to re-sort pairs internally.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::subread`).
- Fast and low-memory (4–8 CPUs, 4–8 GB RAM).
