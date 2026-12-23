# nf-core/taxprofiler

## Modes
- Multi-classifier shotgun profiling: Provide `input` CSV (short and/or long reads) and `databases` CSV specifying classifier (`kraken2`, `bracken`, `metaphlan`, `centrifuge`, `kaiju`, `diamond`, `malt`, `motus`, `ganon`) and DB path.
- Preprocessing QC: Toggle `perform_shortread_qc` (`shortread_qc_tool`: `fastp`/`adapterremoval`), `perform_shortread_complexityfilter`, and host removal.

## Built-in Flags
- Harmonizes short- and long-read preprocessing, runs all configured taxonomic classifiers in parallel, standardizes outputs via Taxpasta, and generates MultiQC.
- Publishes per-tool and merged Taxpasta abundance tables in `outdir`.

## Common Pitfalls
- Every database listed in `databases` CSV must already exist at the specified path (or archive) accessible from compute nodes.
- For Bracken, the `databases` CSV must provide the matching Kraken2 database containing the `database<k>mers.kmer_distrib` file for your read length.
- Kraken2/Bracken standard databases require RAM >= database size (often 64–128 GB).

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (100% Conda-capable).
- Memory scales with the largest taxonomic database (16–128 GB RAM).
