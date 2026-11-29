Purpose: partition tissue into recurring microenvironments (spatial niches) by
clustering units that share similar spatial neighbourhoods, and optionally track
niche proportion shifts across conditions or disease stages. Principle: builds a
row-normalized spatial aggregation operator (A + I)^hops on the spatial graph
(a pure-conda UTAG-style message-passing step), averages either local cell-type
composition (or deconvolution proportions) or lognorm expression, and clusters
the aggregated representation with Leiden. Interpretation: read the spatial
niche map alongside the niche composition heatmap to name each tissue domain
(e.g. tumour core, invasive margin, lymphoid follicle), and inspect
`differential_abundance` (`niche_differential_abundance.tsv`) when biological
replicates (`sample_column`) are available. With `>= 2` biological replicates in
`>= 2` conditions, `st_py_niche` tests replicate-level niche shifts via
propeller-style logit Empirical Bayes moderation and BH FDR; with fewer than two
replicates per condition, shifts are reported descriptively only. Pitfalls: niche
boundaries depend on the spatial graph, niche_hops, and niche_resolution;
composition mode inherits the accuracy of group_by or deconvolution.
