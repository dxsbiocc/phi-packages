# nf-core/rnaseq

## Modes
- Standard STAR + Salmon (default): Provide `input` CSV (`sample,fastq_1,fastq_2,strandedness`) and `fasta` + `gtf` (or `genome`).
- Pseudo-alignment only: Pass `--pseudo_aligner salmon` (or `kallisto`) with `--skip_alignment` for fast quantification.
- rRNA removal: Enable `--remove_ribo_rna` with `ribo_database_manifest` for total-RNA libraries.

## Built-in Flags
- Runs Trim Galore/fastp, STAR/HISAT2 alignment, Salmon/RSEM quantification, Picard/RSeQC/Qualimap/DUPRADAR QC, bigWig tracks, and MultiQC.
- Publishes gene/transcript count and TPM matrices (`salmon.merged.gene_counts.tsv`, `salmon.merged.gene_tpm.tsv`) in `outdir`.

## Common Pitfalls
- Set `strandedness='auto'` in `input` CSV when library strandedness is unknown—forcing the wrong strandedness zeroes out gene counts.
- GTF and FASTA must come from the exact same genome build and chromosome naming convention (`chr1` vs `1`).
- STAR human genome indexing needs >= 32–40 GB RAM; supply pre-built `--star_index` on smaller machines.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (100% Conda-capable).
- Allocate >= 32–40 GB RAM for mammalian STAR indexing/alignment.
