# nf-core/methylseq

## Modes
- WGBS / RRBS methylation: Provide `input` CSV and reference (`fasta` or `genome`), choosing `aligner='bismark'` (default), `'bismark_hisat'`, or `'bwameth'`.
- EM-seq libraries: Set `em_seq=true` to apply enzymatic methyl-seq trimming presets.
- Full CpG context report: Enable `cytosine_report=true` for genome-wide CpG cytosine summaries.

## Built-in Flags
- Runs FastQC, Trim Galore, bisulfite-aware alignment, deduplication, methylation extraction (bedGraph/Bismark coverage), Qualimap, and MultiQC.
- Publishes methylation calls, M-bias plots, and alignment QC in `outdir`.

## Common Pitfalls
- Do NOT deduplicate RRBS or amplicon libraries (pass `--skip_deduplication` for RRBS) or valid reads at fixed restriction sites will be discarded.
- Bismark genome bisulfite-index preparation is slow; pass pre-built `--bismark_index` when reusing a genome.
- Check M-bias plots in MultiQC if methylation drops sharply at read ends (adjust 5'/3' clipping).

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (100% Conda-capable).
- Allocate >= 32 GB RAM for mammalian Bismark/bwa-meth alignment.
