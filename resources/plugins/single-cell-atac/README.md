# single-cell-atac · 1.0.0

End-to-end pure-Python single-cell ATAC-seq plugin (`toolPrefix: scatac`, agent `SingleCellAtac`) running in a dedicated SnapATAC2/Scanpy/Click uv environment (`plugin:single-cell-atac`, defined in `environments/pyproject.toml`). All 11 analysis scripts use `click` for CLI parsing, safely manage backed SnapATAC2 HDF5 handles via `lib/_common.py`, and emit structured JSON envelopes with `.phi-artifact.json` sidecars.

## Architecture

- **Plugin environment**: `environments/pyproject.toml` & `environments/uv.lock` (uv, Python 3.14 + `snapatac2`, `scanpy`, `anndata`, `click`, `igraph`, `leidenalg`, `umap-learn`; `darwin-arm64`, `linux-x64`; `darwin-x64` and `win-x64` declared unavailable in `environments/darwin-x64.unavailable.json` and `environments/win-x64.unavailable.json`).
- **Shared Python helpers**: `lib/_common.py` (Click error handling, `open_snap` safe backed-AnnData context manager, JSON/artifact sidecars, BH-FDR) & `lib/_blacklist.py` (offline ENCODE hg38/mm10 blacklists).
- **4 Focused Skills**:
  1. **`skills/scatac-workflow/`** — Upstream wrapper orchestration (`local/modules/reference-genome-fetch`, `nf-core/modules/cellrangeratac-count`) and cross-stage routing.
  2. **`skills/scatac-preprocess/`** (`tools.yaml`, 4 scripts) — `scatac_inspect.py`, `scatac_qc.py` (fragments, TSSe, mito, Scrublet doublets), `scatac_preprocess.py` (500 bp tile matrix, blacklist masking, spectral embedding, UMAP, multi-resolution Leiden), `scatac_integrate.py` (Harmony/MNN + k-NN batch entropy).
  3. **`skills/scatac-peaks-annotation/`** (`tools.yaml`, 3 scripts) — `scatac_peaks.py` (per-cluster MACS3 peak calling + consensus peak matrix), `scatac_markers.py` (cluster DARs), `scatac_annotate.py` (gene activity matrix + scRNA `sc.tl.ingest` label transfer or explicit mapping).
  4. **`skills/scatac-regulatory/`** (`tools.yaml`, 4 scripts) — `scatac_motif.py` (cis-BP/JASPAR motif enrichment on DARs), `scatac_tf_deviation.py` (accessibility-matched chromVAR-style TF deviations), `scatac_peak2gene.py` (cis peak-to-gene correlation linkage), `scatac_egrn.py` (enhancer-driven gene regulatory network inference).
