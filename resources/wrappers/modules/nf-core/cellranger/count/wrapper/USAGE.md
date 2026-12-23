# cellranger count

## Modes
- **10x 3'/5' scRNA-seq counting**: Pass `fastqs` (directory of Illumina bcl2fastq/mkfastq FASTQs), `reference` (Cell Ranger transcriptome directory), and `outdir`. Pass extra flags such as `--create-bam=true` or `--expect-cells=10000` via `args`.

## Built-in Flags
- Already injected by `main.nf` (do NOT duplicate in `args`): `--id`, `--fastqs`, `--transcriptome`, `--sample`, `--localcores`, and `--localmem`.

## Common Pitfalls
- FASTQ filenames must follow Illumina naming (`<sample>_S1_L001_R1_001.fastq.gz`); renamed FASTQs cause `cellranger count` to find zero reads.
- Cell Ranger v8+ requires `--create-bam=true` or `--create-bam=false` in `args` when not defaulted by the pipeline.

## Runtime
- Container-only: requires `docker` or `singularity` (10x Genomics binaries are proprietary and unavailable on Bioconda).
- Allocate >= 8 CPUs and >= 32–64 GB RAM for human/mouse transcriptomes.
