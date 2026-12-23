# hisat2 align

## Modes
- Splice-aware RNA-seq alignment: Provide `reads`, pre-built HISAT2 `index` directory, and optional `splicesites` TSV.
- Strandedness via `args`: Pass `--rna-strandness RF` (reverse-stranded PE), `FR` (forward PE), `R`, or `F` (SE) for downstream StringTie/Cufflinks.

## Built-in Flags
- Runs `hisat2 -p $task.cpus` and converts alignment output to BAM alongside `*.hisat2.summary.log`.
- Pass `--dta` in `args` when assembling transcripts with StringTie.

## Common Pitfalls
- Omitting `--rna-strandness` for stranded libraries omits `XS` strand tags needed by StringTie.
- Ensure `index` contains `*.ht2` (or `*.ht2l`) files built with compatible HISAT2 version.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::hisat2` + `samtools`).
- Low memory footprint (~8–16 GB RAM for human genome).
