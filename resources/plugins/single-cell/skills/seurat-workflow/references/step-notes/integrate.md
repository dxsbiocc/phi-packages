# Multi-Sample Integration (`sc_integrate`)

## Principle

Uses Seurat v5/v6 native `IntegrateLayers` (`RPCAIntegration`, `CCAIntegration`,
or `JointPCAIntegration`) directly on batch-split RNA assay layers followed by
`JoinLayers()`, neighbor graph construction, clustering, and UMAP.

## Judging Integration

- **Batch entropy**: normalized k-NN Shannon entropy of batch labels (`0` = complete batch segregation, `1` = well-mixed across samples). Compare `batch_entropy_before` vs `batch_entropy_after` and inspect `integrate-before-after.png`.
- **Do not over-correct**: distinct cell types should remain separated even when shared populations mix across donors. Keep downstream marker testing and pseudobulk on unintegrated `RNA` counts/data layers, never integrated embeddings.
