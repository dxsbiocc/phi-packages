# nf-core/atacseq

## Modes
- Standard ATAC-seq: Provide CSV `input` (`sample,fastq_1,fastq_2,replicate`) and reference (`fasta` + `gtf` or iGenomes `genome`).
- Peak calling mode: Narrow peaks by default (MACS2/MACS3); pass `--broad` only for broad chromatin accessibility studies.
- Aligner selection: Choose `aligner` (`bwa`, `bowtie2`, `chromap`, or `star`).

## Built-in Flags
- Performs adapter trimming, alignment, mitochondrial (`mito_name`) & blacklist filtering, duplicate marking, MACS peak calling, consensus peaks, and DESeq2/featureCounts QC.
- Generates bigWig coverage tracks, consensus peak BEDs, FRiP/TSS enrichment metrics, and MultiQC report.

## Common Pitfalls
- `mito_name` defaults to `chrM`; set `mito_name='MT'` for Ensembl-style FASTAs or mitochondrial reads will dominate peaks.
- Provide a genome `blacklist` BED (ENCODE) to prevent repetitive-region artifacts.
- MACS effective genome size (`macs_gsize`) is required when not using a built-in iGenomes key.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (100% Conda-capable).
- Allocate >= 32 GB RAM for mammalian genome indexing and alignment.
