# deepvariant rundeepvariant

## Modes
- Model type via `args` (REQUIRED): Pass `--model_type=WGS`, `--model_type=WES`, `--model_type=PACBIO`, `--model_type=ONT_R104`, or `--model_type=HYBRID_PACBIO_ILLUMINA`.
- gVCF output: Emits both `.vcf.gz` and `.g.vcf.gz` ready for joint genotyping (GLnexus).

## Built-in Flags
- Runs Google DeepVariant `run_deepvariant` end-to-end (`make_examples` -> `call_variants` -> `postprocess_variants`).
- Optionally restricts calling to `intervals` BED.

## Common Pitfalls
- Omitting `--model_type=...` or choosing the wrong sequencing technology model severely degrades variant precision/recall.
- Container-only tool (no Bioconda package); requires `singularity` or `docker` profile.
- Ensure `fasta` and `.fai` are staged in a readable directory mounted into the container.

## Runtime
- Requires `singularity` or `docker` profile (no Conda package upstream).
- Allocate 8–16 CPUs and >= 32 GB RAM (GPU image accelerates `call_variants`).
