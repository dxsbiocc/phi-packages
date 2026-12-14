# Changelog

## 1.0.0

- **Breaking**: Removed legacy `assets/fragments/` + `exec()` + `build_notebook.py` + `scripts/reports/` + `env_probe.py` glue; migrated to pure-Python Click CLI scripts (`st_*`).
- Restructured to match `bulk-rna-seq`, `single-cell`, and `single-cell-atac`'s 4-skill architecture with flat `environments/pyproject.toml`, shared `lib/_common.py` + `lib/readers/`, and per-skill `tools.yaml`:
  - `spatial-workflow`: upstream Space Ranger / SAW / imaging guidance and cross-stage routing.
  - `spatial-preprocess`: `st_inspect.py`, `st_qc.py`, `st_preprocess.py`.
  - `spatial-domains-annotation`: `st_markers.py`, `st_annotate.py`, `st_deconvolve.py`.
  - `spatial-downstream`: `st_spatial.py`, `st_niche.py`, `st_trajectory.py`, `st_communication.py`.
