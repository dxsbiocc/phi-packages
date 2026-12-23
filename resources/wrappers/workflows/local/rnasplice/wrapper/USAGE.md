# Alternative Splicing Quantification Workflow

## Modes
- BAM-based event splicing (`run_rmats=true`): Provide `bam_samplesheet` and `gtf` with `read_length` to run rMATS-turbo.
- Transcript-TPM splicing (`run_suppa=true`): Provide `tx_tpm_cond1`, `tx_tpm_cond2`, and `gtf` for SUPPA2 `psiPerEvent` / `diffSplice`.
- Joint mode: Enable both `run_rmats=true` and `run_suppa=true` to cross-validate AS events across tools.

## Built-in Flags
- Composes vendored nf-core rMATS and SUPPA2 modules with consistent `condition1_name` vs `condition2_name` contrast labels.
- Writes event-level PSI and FDR tables under `outdir`.

## Common Pitfalls
- `read_length` must match the actual RNA-seq read length; passing a mismatched value breaks rMATS junction counting.
- GTF chromosome naming (`chr1` vs `1`) must match the BAM headers and transcript TPM IDs.
- SUPPA2 requires TPM-normalized transcript quantification (not raw counts).

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (100% Conda-capable).
- Allocate >= 16 GB RAM for human GTF + multi-replicate rMATS runs.
