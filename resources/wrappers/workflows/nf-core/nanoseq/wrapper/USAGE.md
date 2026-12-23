# nf-core/nanoseq

## Modes
- ONT DNA (`protocol='DNA'`): Genomic alignment (minimap2/GraphMap2), optional structural/small variant calling (`call_variants=true`).
- ONT cDNA (`protocol='cDNA'`) / direct RNA (`protocol='directRNA'`): Transcriptomic alignment, StringTie2/Bambu quantification, and m6Anet modification detection.

## Built-in Flags
- Supports optional demultiplexing (`barcode_kit`, or `skip_demultiplexing=true` for pre-demultiplexed FASTQs), alignment, QC (NanoPlot/PycoQC), and quantification.
- Publishes BAMs, count/isoform tables, variant VCFs, and MultiQC report in `outdir`.

## Common Pitfalls
- `protocol` (`DNA`, `cDNA`, `directRNA`) is mandatory and controls splice-aware alignment and downstream modules.
- For `directRNA`, set `stranded=true` and provide `gtf` matching `fasta`.
- Skip demultiplexing (`skip_demultiplexing=true`) when starting from already-basecalled per-sample FASTQs.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (50/52 processes Conda-capable).
- Allocate >= 32 GB RAM for human minimap2 + Bambu/variant calling.
