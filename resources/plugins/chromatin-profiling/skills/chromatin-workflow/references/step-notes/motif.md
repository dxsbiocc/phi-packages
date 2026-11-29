# Transcription Factor Motif Enrichment (`chip_motif`)

## Principle

Scans centered regulatory/binding peaks (`motif_window`, default 200 bp around
peak summit/center) on both DNA strands using `Biostrings::PWM` log-odds scoring
against GC-matched genomic background windows (or an explicit control peakset):

1. Matches foreground vs background GC content across 5 quantile bins to prevent GC-rich promoter bias from masquerading as motif enrichment.
2. Tests over-representation with a one-sided Fisher exact test per motif and adjusts across all tested motifs with BH FDR.
3. Ships a curated 20-TF vertebrate JASPAR core PFM panel out of the box and accepts custom `.jaspar` / `.pfm` / MEME minimal motif files (`--motifs_file`).

## Pitfalls

- Ensure chromosome naming (`chr1` vs `1`) matches between peaks BED/TSV and reference FASTA.
- `chip_motif` tests known motif occurrence; for *de novo* motif discovery on thousands of peaks, run external HOMER/MEME in a project environment and pass the resulting `.meme`/`.jaspar` file here.
