# Differential Cell-Type Composition (`sc_py_composition`)

## Purpose

Test whether cell-type proportions shift reproducibly between experimental
conditions across biological replicates (`propeller`-style, Phipson et al. 2022).

## Why replicate-level testing matters

Treating individual cells from the same donor/sample in a 2×2 contingency table
commits **pseudoreplication**: thousands of correlated cells from one donor produce
artificially tiny $p$-values even when biological replicates disagree. Instead:

1. Compute each cell type's count and proportion **per biological replicate** (`sample_column`).
2. Variance-stabilize proportions with **logit** (default, `log((c + 0.5)/(N - c + 0.5))`) or **arcsin-sqrt** (`arcsin(sqrt(p))`).
3. Share variance information across cell types using Empirical Bayes moderation (`squeezeVar`), test across biological replicates, and control multiplicity with BH FDR.

## Interpretation & Pitfalls

- Requires **>= 2 biological replicates per condition** (skips with a clear message otherwise).
- Compositional closure: when one abundant population expands sharply, other populations' *relative fractions* necessarily dip; inspect both `log2_fold_prop` and absolute counts.
- Run after clustering/annotation so `cluster_column` (e.g., `cell_type` or `leiden`) reflects clean biological identities.
