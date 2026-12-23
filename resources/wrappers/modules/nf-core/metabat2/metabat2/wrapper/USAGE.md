# metabat2 metabat2

## Modes
- Coverage-guided MAG binning (recommended): Supply assembled `fasta` contigs and `depth` TSV from `jgi_summarize_bam_contig_depths`.
- Sequence-composition-only binning: Omit `depth` when only contigs are available (lower binning resolution).
- Min contig length: Pass `-m 1500` (minimum allowed by MetaBAT2) or `-m 2500` (default) in `args`.

## Built-in Flags
- Runs `metabat2 -t $task.cpus` and emits gzipped bin FASTAs (`*.fa.gz`) plus unbinned/tooShort files.

## Common Pitfalls
- Passing `-m` < 1500 in `args` fails because MetaBAT2 enforces a hard 1500 bp lower bound.
- If no contigs pass length/depth thresholds, MetaBAT2 emits zero bins—check assembly N50 and depth table formatting.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::metabat2`).
- Moderate footprint (4–8 CPUs, 8–16 GB RAM).
