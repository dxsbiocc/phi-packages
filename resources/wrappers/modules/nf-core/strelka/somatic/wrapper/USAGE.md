# Strelka somatic

## Modes
- Matched tumor/normal WGS somatic calling: Supply `bam_normal` + `.bai`, `bam_tumor` + `.bai`, `fasta` + `.fai`, and optional `manta_candidate_small_indels`.
- WES / targeted panel mode: Pass `--exome` in `args` (CRITICAL—disables WGS depth filters that otherwise filter out high-depth exome variants).

## Built-in Flags
- Configures and runs `configureStrelkaSomaticWorkflow.py` + `runWorkflow.py -m local -j $task.cpus`.
- Emits `*.somatic_snvs.vcf.gz` and `*.somatic_indels.vcf.gz` with tabix indices.

## Common Pitfalls
- Forgetting `--exome` in `args` on WES/targeted panels causes Strelka2 to mark true somatic calls as `HighDepth`.
- Passing Manta's `candidateSmallIndels.vcf.gz` significantly improves somatic indel sensitivity.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::strelka`).
- Fast and memory-efficient (8–16 CPUs, 8–16 GB RAM).
