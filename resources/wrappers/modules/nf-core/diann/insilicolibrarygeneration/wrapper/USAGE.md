# diann insilicolibrarygeneration

## Modes
- **In-silico spectral library prediction**: Pass `fasta` + `outdir`. Use `args` for digestion and modification rules (e.g., `--cut K*,R* --missed-cleavages 1 --min-pep-len 7 --max-pep-len 30 --var-mods 1 --var-mod UniMod:35,15.994915,M`).

## Built-in Flags
- Already injected by `main.nf` (do NOT duplicate in `args`): `--fasta`, `--fasta-search`, `--threads`, `--predictor`, and `--gen-spec-lib`.
- Executable inside the container is `diann` (not `dia-nn`).

## Common Pitfalls
- Do not pass `--out-lib` to redirect the predicted library outside the working directory, or Nextflow will fail to collect `*.predicted.speclib` and `*lib.log.txt`.
- Ensure the input FASTA has standard UniProt/NCBI headers when downstream quantification uses gene-level grouping (`--pg-level`).

## Runtime
- Container-only: requires `docker` or `singularity` (`conda` is not supported for DIA-NN).
- Deep-learning spectrum prediction is CPU/memory intensive; allocate sufficient memory for whole-proteome FASTAs.
