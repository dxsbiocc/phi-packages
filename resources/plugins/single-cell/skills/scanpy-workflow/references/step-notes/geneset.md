# Single-Cell Gene Set Module Scoring & Marker ORA (`sc_py_geneset`)

## Principle

1. **Per-cell module scoring (`sc.tl.score_genes`)**: computes each gene set's mean normalized expression in `layers["lognorm"]` minus the mean expression of expression-matched control genes binned across genes (`n_bins`, `ctrl_size`).
2. **Cluster-level comparison**: tests each cluster/group against the rest via two-sided Mann-Whitney U + BH FDR and writes `cluster_geneset_scores.tsv` + `geneset-heatmap.png`.
3. **Optional marker ORA**: when `rank_genes_groups` exists (`sc_py_markers` was run), runs one-sided hypergeometric ORA across the top cluster markers against the expressed gene universe (`cluster_geneset_ora.tsv`).

## Pitfalls

- Always score the unscaled `lognorm` layer (never z-scored `adata.X`), because gene-set scoring compares average log-expression against background expression bins.
- Pass `--genesets_path` (`.gmt`, `.json`, or 2-column TSV) for Hallmark / Reactome / GO / custom signatures; the built-in 8-program starter panel is illustrative only.
