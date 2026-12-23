# BWA-MEM align

## Modes
- Standard genomic alignment: Provide `reads` (SE or PE FASTQ), pre-built BWA `index` directory, and `fasta`.
- Sorted BAM/CRAM output: Set `sort_bam=true` to pipe directly through `samtools sort` instead of emitting unsorted BAM.

## Built-in Flags
- Runs `bwa mem -t $task.cpus` and pipes into `samtools view`/`samtools sort`.
- Pass read-group headers via `args` (e.g. `-R '@RG\tID:s1\tSM:s1\tPL:ILLUMINA'`) for GATK/Mutect2 compatibility.

## Common Pitfalls
- Omitting `@RG` read groups causes downstream GATK4/Picard tools to reject the BAM.
- Pass `-M` in `args` if downstream tools (older Picard/GATK) require shorter split hits marked as secondary.
- `index` must be the directory containing `.amb/.ann/.bwt/.pac/.sa` files, not a single file path.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::bwa` + `samtools`).
- Allocate >= 16 GB RAM and 8–16 CPUs for human WGS.
