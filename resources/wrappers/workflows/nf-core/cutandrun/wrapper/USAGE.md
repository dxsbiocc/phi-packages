# nf-core/cutandrun

## Modes
- Standard CUT&RUN / CUT&Tag with spike-in: Provide `input` CSV (`group,replicate,fastq_1,fastq_2,control`), target `fasta`/`gtf`, and `spikein_fasta` (e.g. E. coli or yeast).
- No-spike-in normalization: Set `normalisation_mode='CPM'` (or `'RPKM'`/`'BPM'`) when spike-in DNA was not added.
- Peak caller selection: Supports `peakcaller='seacr'` (default for sparse CUT&RUN) and/or `'macs2'`.

## Built-in Flags
- Runs FastQC, Trim Galore, dual Bowtie2 alignment (target + spike-in), spike-in scale-factor calculation, SEACR/MACS2 peak calling, consensus peaks, and heatmaps.
- Outputs calibrated bigWigs, peak BEDs, fragment-size distributions, and MultiQC report.

## Common Pitfalls
- Default `normalisation_mode='Spikein'` fails or produces zero-scaled tracks if `spikein_fasta` does not match the actual spike-in organism (or if no spike-in was used).
- Control group names in the `control` column must match an existing `group` name in `input` CSV.
- Pass pre-built `bowtie2` index directory when available to avoid rebuilding mammalian Bowtie2 indices each run.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (100% Conda-capable).
- Allocate >= 32 GB RAM if building Bowtie2 indices on the fly.
