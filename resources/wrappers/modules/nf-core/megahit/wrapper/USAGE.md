# megahit

## Modes
- Standard metagenome assembly: Supply `reads1` (and `reads2` for PE) for fast, memory-efficient de Bruijn assembly.
- Complex soil/gut presets: Pass `--presets meta-large` (complex/high diversity) or `--presets meta-sensitive` in `args`.

## Built-in Flags
- Runs `megahit -t $task.cpus` and outputs compressed `*.contigs.fa.gz` and assembly logs.

## Common Pitfalls
- MEGAHIT aborts if its target output directory already exists; always run in a fresh work/run directory.
- Set `--min-contig-len 500` or `1000` in `args` if short contigs are not needed for downstream binning.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::megahit`).
- Much lower RAM than metaSPAdes; 16–64 GB RAM handles most shotgun metagenomes.
