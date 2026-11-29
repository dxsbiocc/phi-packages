# TF regulon activity inference (AUCell / ULM in R)

## Purpose
Score per-cell transcription factor regulon activity across single cells on the unscaled RNA `data` layer using either rank-based `AUCell` recovery AUC or weighted Univariate Linear Model (`ULM`) $t$-statistics, stored in a `"Regulon"` Seurat assay.

## Principle
- **AUCell**: ranks expressed genes per cell in descending order and computes normalized Area Under the Recovery Curve across top-ranked (`top_frac`, default 5%) target genes.
- **ULM**: fits weighted univariate regressions across target gene weights per cell and reports analytical $t$-statistics (supports signed activation/repression networks such as CollecTRI).
- Defaults to a curated 18-TF immune/tumor/lineage starter panel when `regulons_path` is omitted; pass a full CollecTRI TSV (from `sc_fetch_genesets`) or `.gmt` for genome-wide regulons.

## Interpretation & Pitfalls
- Expression-based regulon activity is a co-expression proxy, not direct TF-DNA binding; cross-check key hits with scATAC motifs (`scatac_tf_deviation`) or bulk ChIP-seq (`chip_motif`).
- Always test on unscaled `data` rather than `scale.data`.
