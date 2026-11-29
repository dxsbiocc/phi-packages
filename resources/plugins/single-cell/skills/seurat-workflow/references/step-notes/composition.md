# Differential Cell-Type Composition (`sc_composition`)

## Principle

Replicate-aware differential cell-type abundance testing (`propeller`-style,
Phipson et al. 2022). Never pool cells across donors into a naive Fisher/chi-squared
test — donors are the experimental unit, not individual cells.

1. Summarize per-replicate counts and proportions for each `sample_column` × `cluster_column`.
2. Transform fractions with `logit` or `asin` (`arcsin(sqrt(p))`).
3. Squeeze residual variance across cell types with Empirical Bayes moderation and report BH-adjusted FDR.

## Pitfalls

- Requires `>= 2` biological replicates in `>= 2` groups.
- Compositional proportions sum to 1 per sample, so large expansions in one lineage shift other relative fractions downward.
