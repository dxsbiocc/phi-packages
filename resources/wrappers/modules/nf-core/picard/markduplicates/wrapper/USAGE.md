# Picard MarkDuplicates

## Modes
- Mark duplicates (default, recommended): Tags optical/PCR duplicates with SAM flag `0x400` while retaining reads.
- Remove duplicates: Pass `--REMOVE_DUPLICATES true` in `args` if downstream tools ignore the duplicate flag.
- UMI-aware / patterned flowcell: Pass `--OPTICAL_DUPLICATE_PIXEL_DISTANCE 2500` in `args` for NovaSeq/HiSeq X.

## Built-in Flags
- Runs `picard MarkDuplicates` with JVM heap sized from `$task.memory` and emits marked BAM/CRAM + `*.metrics.txt`.

## Common Pitfalls
- Input BAM MUST be coordinate-sorted (or queryname-sorted) with valid `@RG` tags.
- Ensure `TMP_DIR` has ample scratch space for large WGS BAMs (defaults to task work directory).

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::picard`).
- Allocate >= 16–32 GB RAM for human WGS BAMs.
