# DIA-NN

## Modes
- **Library-free quantification**: Pass `ms_files` (directory of `.raw`/`.mzML`/`.wiff`/`.dia`/`.d` or a single MS file) + `fasta` (omit `library`/`quant`). Set `args` to include `--fasta-search --predictor` (and optionally `--gen-spec-lib --reanalyse --matrices`); `--fasta-search --predictor` is auto-added if omitted.
- **Spectral-library quantification**: Pass `ms_files` + `library` (`.speclib`/`.tsv`) + optional `fasta` (for protein inference). Pass extra flags such as `--matrices --qvalue 0.01` via `args`.
- **Quant reuse (`--use-quant`)**: Pass `ms_file_names` (comma-separated basenames) + `quant` (directory of `.quant` files) + `library` (and optional `fasta`), omitting `ms_files`.

## Built-in Flags
- Already injected by `main.nf` (do NOT duplicate in `args`): `--f`, `--fasta`, `--lib`, `--threads`, `--out-lib`, `--out`, `--temp`, and `--use-quant` (when `quant` is provided).
- Executable inside the container is `diann` (not `dia-nn`).

## Common Pitfalls
- Omitting both `library` and `--fasta-search` causes DIA-NN to exit 0 with `WARNING: no spectral library provided, FASTA digest not enabled: nothing to do` and produce no `*.log.txt`, making Nextflow fail on missing output.
- Passing `--out` or `--out-lib` inside `args` collides with the wrapper's built-in output names and breaks output publishing.
- `ms_files` accepts either a directory (non-MS sibling files are filtered out automatically) or a single MS file / Bruker `.d` directory; no manual staging folder is needed.

## Runtime
- Container-only: requires `docker` or `singularity` (`conda` is blocked by the vendored module because DIA-NN has no Bioconda package).
- Default allocation is 8 CPUs / 16 GB RAM; increase memory for large human proteome library-free searches.
