# nf-core/scrnaseq

## Modes
- Open-source alignment/quantification: Choose `aligner='starsolo'` (default), `'alevin'` (simpleaf), or `'kallisto'` with `protocol` (e.g. `10XV3`, `10XV2`, `auto`).
- 10x Cell Ranger mode: Choose `aligner='cellranger'`, `'cellrangerarc'`, or `'cellrangermulti'` (requires Docker/Singularity).

## Built-in Flags
- Builds or reuses transcriptome/genome indices, quantifies cell-by-gene matrices, converts outputs to AnnData `.h5ad` / Seurat-ready MTX, and runs MultiQC.
- Supports optional CellBender ambient-RNA removal.

## Common Pitfalls
- `protocol` (`10XV2`, `10XV3`, `10XV4`) must match the 10x chemistry (barcode + UMI length); wrong chemistry causes near-zero valid barcodes.
- For `aligner='cellranger'`, supply a pre-built `--cellranger_index` or provide both `fasta` and `gtf`.
- Cell Ranger aligners require Docker/Singularity; use `starsolo`, `alevin`, or `kallisto` when running under `conda`.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`starsolo`/`alevin`/`kallisto` 100% Conda-capable; `cellranger*` requires container).
- Allocate >= 32–64 GB RAM for human STARsolo/Cell Ranger runs.
