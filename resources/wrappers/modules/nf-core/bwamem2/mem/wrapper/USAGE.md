# BWA-MEM2 align

## Modes
- High-speed genomic alignment: Drop-in accelerated replacement for `bwa/mem` using pre-built `bwa-mem2` index.
- Sorted output: Enable `sort_bam=true` for coordinate-sorted BAM/CRAM.

## Built-in Flags
- Runs `bwa-mem2 mem -t $task.cpus` and pipes to `samtools`.
- Pass `@RG` tags via `args` (`-R '@RG\tID:s1\tSM:s1\tPL:ILLUMINA'`) for variant calling workflows.

## Common Pitfalls
- `bwa-mem2` indices (`.0123`, `.bwt.2bit.64`) are NOT compatible with classic `bwa` indices—build with `bwamem2/index`.
- Peak RAM is ~3–4x higher than classic `bwa` (~16–32 GB for human GRCh38); under-allocating memory causes OOM kill (exit 137).

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::bwa-mem2` + `samtools`).
- Allocate >= 32 GB RAM for human genomes.
