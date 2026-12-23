# nf-core/chipseq

## Modes
- Narrow TF ChIP-seq (default): Provide `input` CSV (`sample,fastq_1,fastq_2,replicate,antibody,control`) with matched IgG/input controls.
- Broad histone marks (H3K27me3, H3K36me3, H3K9me3): Enable `narrow_peak=false` (broad peak calling mode).
- Aligner selection: Choose `aligner` (`bwa`, `bowtie2`, `chromap`, or `star`).

## Built-in Flags
- Runs trimming, alignment, duplicate/blacklist filtering, MACS peak calling against matched controls, consensus peak merging, and annotation.
- Outputs peaks, bigWig tracks, FRiP/fingerprint QC, and MultiQC report in `outdir`.

## Common Pitfalls
- Every `control` value in `input` CSV must exactly match a `sample` name present in the same samplesheet.
- Set `macs_gsize` explicitly (e.g. `2.7e9` for human, `1.87e9` for mouse) whenever passing custom `fasta`/`gtf`.
- Single-end vs paired-end samples must have `fastq_2` left empty for single-end rows.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (100% Conda-capable).
- Allocate >= 32 GB RAM for mammalian alignment and index building.
