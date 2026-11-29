# Gene Set Module Scoring (`sc_geneset`)

## Principle

Uses `Seurat::AddModuleScore()` on the joined RNA normalized `data` layer to
score each gene program relative to expression-matched control bins (`nbin`, `ctrl`),
then summarizes per-cluster differences using two-sided Wilcoxon tests and BH FDR.

## Pitfalls

- `nbin` and `ctrl` are automatically bounded for small feature subsets, though full genome-scale normalized assays give the cleanest control bins.
- Pass `--genesets_path` (`.gmt`, `.json`, or 2-column TSV) to score MSigDB Hallmark / KEGG / custom gene sets.
