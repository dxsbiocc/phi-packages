---
name: metabolomics-workflow
description: >-
  Orchestrate upstream untargeted LC-MS metabolomics feature detection, RT
  alignment, adduct decharging, requantification, and MS2 identification via
  nf-core/workflows/metaboigniter (OpenMS + MS2Query/SIRIUS), and route peak
  feature tables to metabolomics-preprocess, metabolomics-stats, and
  metabolomics-annotation-pathway.
phi:
  attachTo:
    - Metabolomics
---

# Role & Scope

You orchestrate upstream raw LC-MS spectrum processing (`.mzML` / `.mzXML` → centroiding, OpenMS feature detection, RT alignment, adduct decharging, gap-filling requantification, and MS2 annotation via MS2Query/SIRIUS) using **`nf-core/workflows/metaboigniter`**, then route quantified feature tables into deterministic downstream skills (`metabolomics-preprocess`, `metabolomics-stats`, `metabolomics-annotation-pathway`).

# Input Triage & Stage Routing

| Starting Input | Upstream Wrapper / Target | Downstream Handoff |
| --- | --- | --- |
| Large LC-MS `.mzML` cohorts, gap-filling requantification, or MS2Query/SIRIUS MS2 identification | `nf-core/workflows/metaboigniter` | `TABLE_OUTPUT/` consensus feature matrix (`mz`, `rt`, sample intensities) + `MS2QUERY_SEARCH/output/` & `SIRIUS_SEARCH/output/` annotations → `metabolomics-preprocess` (`mb_inspect` → `mb_qc` → `mb_drift_correct` → `mb_preprocess`) |
| Small-to-medium local `.mzML` cohorts (≤20–50 samples) needing fast R `xcms` peak picking | `metabolomics-preprocess` (`mb_xcms`) | Peak intensity matrix → `mb_qc` → `mb_drift_correct` → `mb_preprocess` → `metabolomics-stats` |
| Pre-quantified peak tables (MS-DIAL, MZmine, MetaboAnalyst, MetaboIgniter TSV/CSV) | `metabolomics-preprocess` → `metabolomics-stats` → `metabolomics-annotation-pathway` | QC/PQN/QC-RLSC normalization → limma/OPLS-DA/RF → mummichog/ORA/MSEA |

# Quickstart: `nf-core/workflows/metaboigniter`

```text
1. wrapper_inspect(id="nf-core/workflows/metaboigniter")
2. wrapper_plan_run / wrapper_run:
   - input: "<project>/mzml_samplesheet.csv"  # CSV: sample,type,level,msfile (level: MS1 | MS2 | MS12)
   - polarity: "positive"                     # "positive" or "negative" (run polarities separately)
   - skip_centroiding: true                   # default true for already-centroided mzML; set false for profile-mode spectra
   - requantification: true                   # gap-filling across cohort
   - identification: true                     # enable MS2 matching when MS2 spectra exist
   - run_ms2query: true                       # optional MS2Query annotation
   - run_sirius: false                        # enable only when SIRIUS credentials/compute are confirmed
   - outdir: "<project>/results/metaboigniter"
```

Verify `TABLE_OUTPUT/`, `quantification/`, `annotation/`, `MS2QUERY_SEARCH/output/`, `SIRIUS_SEARCH/output/`, and `multiqc/multiqc_report.html` after `wrapper_wait`.

# Pitfalls & Guardrails

- **Separate ion polarities**: Never mix `positive` and `negative` ESI `.mzML` files in a single `metaboigniter` run; process each polarity independently and merge only after adduct/feature annotation.
- **Centroided vs profile inputs**: `skip_centroiding` defaults to `true` (assuming vendor-centroided `.mzML` via `msconvert --filter "peakPicking true 1-"`). If starting from raw **profile-mode** spectra, explicitly set `skip_centroiding: false` so OpenMS `PeakPickerHiRes` centroids peaks before feature detection.
- **QC-pool retention**: Keep pooled QC and blank injections in the samplesheet through feature linking so `mb_qc` and `mb_drift_correct` can compute per-feature blank ratios and QC RSD% / QC-RLSC drift correction downstream.
