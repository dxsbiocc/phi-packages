# Trajectory inference & PAGA cluster graph (R / Seurat)

## Purpose
Order cells along a continuous transcriptional transition using local-sigma Diffusion Maps and multiscale Diffusion Pseudotime (`dpt_pseudotime`), accompanied by a coarse PAGA cluster-connectivity graph (`paga_connectivities.tsv`).

## Principle
1. Constructs a local-scale Gaussian transition matrix on the PCA embedding without requiring external Python or `monocle3` dependencies.
2. Stores top non-trivial diffusion eigenvectors in the `"diffmap"` Seurat reduction and projects multiscale diffusion distances from the medoid cell of `root_cluster`.
3. Evaluates graph reachability via `igraph::distances` and quantifies observed vs expected k-NN edges across cluster pairs for the PAGA connectivity graph.

## Interpretation & Pitfalls
- Diffusion pseudotime is a **relative progression rank** (`[0, 1]`), never physical time.
- Always choose `root_cluster` from prior stem/progenitor biology rather than cluster numbering (`"0"`).
- Non-zero `unreachable_cells` means disconnected clusters do not share k-NN paths with the root.
