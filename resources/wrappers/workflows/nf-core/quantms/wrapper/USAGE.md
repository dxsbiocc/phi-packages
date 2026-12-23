# nf-core/quantms

## Modes
- DDA-LFQ / DDA-TMT: Provide SDRF `input` TSV and protein `database` FASTA; set `search_engines` (e.g. `comet,msgf` or `sage`).
- DIA-LFQ: Provide SDRF specifying DIA acquisition to route through DIA-NN quantification + MSstats conversion.

## Built-in Flags
- Parses SDRF experimental design, generates decoy database, runs search engines + Percolator/MS2Rescore FDR control (`psm_level_fdr_cutoff`, `protein_level_fdr_cutoff`), and produces mzTab + MSstats/triqler tables.
- Publishes protein/peptide quantification matrices and MultiQC/pmultiqc reports in `outdir`.

## Common Pitfalls
- SDRF `input` must contain valid PRIDE/SDRF columns (`comment[data file]`, `comment[label]`, `factor value[...]`); malformed SDRFs fail at `sdrf_parsing`.
- Provide a target-only protein FASTA in `database` (decoy sequences are generated automatically; pre-decoyed FASTAs double-count decoys).
- Bruker `.d` conversion (`tdf2mzml`) requires Docker/Singularity; mzML inputs run under Conda (25/26 processes Conda-capable).

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (25/26 processes Conda-capable; `tdf2mzml` container-only).
- Allocate >= 32 GB RAM for large DDA/DIA cohorts and Percolator/ProteomicsLFQ.
