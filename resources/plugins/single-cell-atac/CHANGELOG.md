# Changelog

## 1.0.0

- **Breaking**: Removed legacy `assets/fragments/` + `exec()` + `build_notebook.py` + `scripts/reports/` + `env_probe.py` glue; migrated to pure-Python Click CLI scripts.
- Restructured to match `bulk-rna-seq` and `single-cell`'s 4-skill architecture with flat `environments/pyproject.toml`, shared `lib/_common.py` (`open_snap` safe backed-AnnData lifecycle), `lib/_blacklist.py`, and per-skill `tools.yaml`:
  - `scatac-workflow`: upstream wrapper orchestration (`local/modules/reference-genome-fetch`, `nf-core/modules/cellrangeratac`) and cross-stage routing.
  - `scatac-preprocess`: `scatac_inspect.py`, `scatac_qc.py`, `scatac_preprocess.py`, `scatac_integrate.py`.
  - `scatac-peaks-annotation`: `scatac_peaks.py`, `scatac_markers.py`, `scatac_annotate.py`.
  - `scatac-regulatory`: `scatac_motif.py`, `scatac_tf_deviation.py`, `scatac_peak2gene.py`.
