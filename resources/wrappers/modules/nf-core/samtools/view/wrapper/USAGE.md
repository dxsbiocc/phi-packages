# samtools view

## Modes
- Format conversion: Convert SAM/BAM/CRAM using `args` (`-b` BAM, `-C` CRAM with `fasta`, `-h` keep header).
- Filtering: Filter by MAPQ (`-q 30`), required flags (`-f 2` proper pairs), or excluded flags (`-F 2308` unmapped/secondary/supplementary) via `args`.
- Region subsetting: Provide `qname` or BED intervals in `args` (`-L regions.bed`).

## Built-in Flags
- Runs `samtools view --threads $task.cpus` with automatic reference `-T` when `fasta` is supplied.
- Writes `.bam`, `.cram`, or `.sam` based on `args` and output extension.

## Common Pitfalls
- Converting to/from CRAM without passing the matching `fasta` reference fails with MD5/reference mismatch errors.
- Passing `-c` (count only) instead of alignment output breaks mandatory BAM/CRAM output file expectations.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::samtools`).
- Fast streaming tool (4–8 CPUs, 4–8 GB RAM).
