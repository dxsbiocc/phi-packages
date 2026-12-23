# salmon quant

## Modes
- Mapping-based quantification (default): Supply FASTQ `reads` + Salmon `index` + `gtf` + `transcript_fasta`.
- Alignment-based quantification (`alignment_mode=true`): Supply transcriptome-aligned BAM in `reads` + `transcript_fasta` (no `index` needed).
- Library type: Set `lib_type='A'` (auto-detect, recommended) or explicit Salmon code (`ISR`, `ISF`, `IU`, `SR`, `SF`, `U`).

## Built-in Flags
- Wrapper forwards `args` to `salmon quant` and automatically configures paired-end vs single-end inputs.
- Pass `--gcBias --seqBias --validateMappings` via `args` for improved RNA-seq quantification accuracy.

## Common Pitfalls
- Forgetting `lib_type` or passing the wrong strandedness drops mapping rate dramatically; use `lib_type='A'` unless certain.
- Salmon index must be built with the same Salmon major version and transcriptome FASTA.
- Do NOT pass genomic BAMs to `alignment_mode=true`; Salmon requires transcriptome-coordinate BAMs (e.g. STAR `Aligned.toTranscriptome.out.bam`).

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::salmon`).
- Typical human sample uses 8 CPUs and 8–16 GB RAM.
