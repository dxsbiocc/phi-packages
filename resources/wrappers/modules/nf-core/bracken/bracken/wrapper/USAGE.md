# Bracken

## Modes
- Species-level abundance re-estimation (default): Supply Kraken2 `report` and the SAME Kraken2 `database` directory (`-l S`, default).
- Other taxonomic ranks: Pass `-l G` (genus), `-l F` (family), or `-l P` (phylum) plus read length `-r 150` in `args`.

## Built-in Flags
- Runs `bracken -d <database> -i <report>` and outputs re-estimated abundance TSV and Bracken-style Kraken report.

## Common Pitfalls
- `-r <read_len>` MUST match an existing `database<read_len>mers.kmer_distrib` file inside `database` (typically 100 or 150), or Bracken exits with file-not-found.
- Always run Bracken against the exact same database used by Kraken2.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (`bioconda::bracken`).
- Very lightweight (1–2 CPUs, 2–4 GB RAM).
