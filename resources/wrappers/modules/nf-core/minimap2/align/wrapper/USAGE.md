# minimap2 align

## Modes
- Preset selection via `args` (CRITICAL): `-ax map-ont` (ONT DNA), `-ax map-hifi` (PacBio HiFi), `-ax splice` (ONT cDNA), `-ax splice -uf -k14` (ONT direct RNA), or `-ax sr` (short reads).
- BAM vs PAF output: Set `bam_format=true` for BAM output (plus `bam_index_extension` if indexing); otherwise emits PAF.

## Built-in Flags
- Runs `minimap2 -t $task.cpus` and pipes into `samtools sort` when `bam_format=true`.
- Supports `cigar_paf_format=true` (`-c`) and `cigar_bam=true` (`--cs`) toggles.

## Common Pitfalls
- Omitting `-x <preset>` in `args` uses default overlap parameters unsuitable for spliced RNA or noisy ONT reads.
- When `bam_format=true`, `-a` (SAM output) is required in `args` if overriding presets; without `-a`, minimap2 emits PAF and `samtools` fails.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::minimap2` + `samtools`).
- Allocate >= 16–32 GB RAM for human genome alignment.
