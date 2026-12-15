# single-cell · 2.0.0

End-to-end pure-Python single-cell RNA-seq plugin (`toolPrefix: sc`, agent `SingleCell`) running in a dedicated Scanpy/Click uv environment (`plugin:single-cell`, defined in `environments/pyproject.toml` and `environments/uv.lock`). All 16 analysis scripts use `click` for CLI parsing, emit a single structured JSON envelope on stdout with `.phi-artifact.json` sidecars, and implement the [NBIS workshop-scRNAseq](https://nbisweden.github.io/workshop-scRNAseq/) Scanpy labs (01–07) plus replicate-aware downstream modeling.

## Architecture

- **Plugin environment**: `environments/pyproject.toml` & `environments/uv.lock` (uv, Python 3.12 + `scanpy`, `anndata`, `click`, `harmonypy`, `leidenalg`, `igraph`, `scikit-misc`, `statsmodels`).
- **Shared Python helpers**: `lib/_common.py` (Click error handling, structured JSON & artifact sidecar emission, AnnData I/O, matplotlib defaults, BH-FDR).
- **4 Focused Skills**:
  1. **`skills/scrnaseq-workflow/`** — Upstream Nextflow wrapper orchestration (`local/modules/reference-genome-fetch`, `nf-core/workflows/scrnaseq`) and cross-stage routing.
  2. **`skills/scrnaseq-preprocess/`** (`tools.yaml`, 5 scripts, NBIS Labs 01–04) — `sc_inspect.py`, `sc_qc.py` (MT/Ribo/HB + Scrublet doublets + Tirosh cell cycle + MAD/threshold filtering), `sc_dimred.py` (normalize/log1p + `lognorm` snapshot + `seurat_v3` HVG + PCA/UMAP/t-SNE), `sc_integrate.py` (Harmony/ComBat/BBKNN + k-NN batch entropy), `sc_cluster.py` (multi-resolution Leiden + silhouette + dendrogram).
  3. **`skills/scrnaseq-annotation-dge/`** (`tools.yaml`, 4 scripts, NBIS Labs 05–06) — `sc_dge.py` (cluster markers & pairwise condition DGE on unscaled `lognorm`), `sc_celltype.py` (marker-panel scoring, `sc.tl.ingest` label transfer, explicit mapping), `sc_geneset.py` (`sc.tl.score_genes` + hypergeometric marker ORA), `sc_fetch_genesets.py` (MSigDB GMT & OmniPath CollecTRI / `ligrecextra` SHA-256 cache).
  4. **`skills/scrnaseq-downstream/`** (`tools.yaml`, 7 scripts, NBIS Lab 07 + systems downstream) — `sc_trajectory.py` (PAGA + Diffusion Map + DPT + pseudotime genes), `sc_pseudobulk.py` (replicate-level count aggregation for DESeq2/edgeR), `sc_composition.py` (propeller-style `logit`/`arcsin` DA), `sc_communication.py` (CellPhoneDB-style heteromeric L-R permutation test), `sc_regulon.py` (weighted ULM / AUCell TF regulon activity), `sc_perturbation.py` (Mixscape/perturbation scoring & DEG), `sc_cnv.py` (inferCNV-style chromosomal copy-number profiling).
