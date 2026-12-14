# Changelog

## 2.0.0

- **Breaking**: Removed dual-environment R/Seurat route (`seurat-workflow`, `environments/single-cell-seurat`) and legacy `assets/fragments/` + `exec()` + `build_notebook.py` glue.
- Unified on a pure-Python Scanpy + Click CLI ecosystem in a single private environment (`plugin:single-cell`, flat `environments/environment.yml` + `environments/pyproject.toml`).
- Restructured to match `bulk-rna-seq`'s 4-skill architecture with shared `lib/_common.py` and per-skill `tools.yaml`:
  - `scrnaseq-workflow`: upstream Nextflow wrapper orchestration (`local/modules/reference-genome-fetch`, `nf-core/workflows/scrnaseq`) and cross-stage routing.
  - `scrnaseq-preprocess`: NBIS Labs 01–04 (`sc_inspect.py`, `sc_qc.py`, `sc_dimred.py`, `sc_integrate.py`, `sc_cluster.py`).
  - `scrnaseq-annotation-dge`: NBIS Labs 05–06 (`sc_dge.py`, `sc_celltype.py`, `sc_geneset.py`, `sc_fetch_genesets.py`).
  - `scrnaseq-downstream`: NBIS Lab 07 + systems downstream (`sc_trajectory.py`, `sc_pseudobulk.py`, `sc_composition.py`, `sc_communication.py`, `sc_regulon.py`).
- Hardened matrix-scale validation (`layers["counts"]` vs `layers["lognorm"]` vs scaled `X`), ComBat zero-variance filtering, `sc.tl.ingest` shared-gene PCA recomputation, small-panel `score_genes` clamping, and atomic resource downloads.
