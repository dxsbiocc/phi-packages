---
name: metabolomics-workflow
description: >-
  Orchestrate end-to-end untargeted LC-MS metabolomics and lipidomics workflows
  in R/Bioconductor (RforMassSpectrometry): triage raw vendor files (.raw/.wiff/
  .d) vs centroided mzML/mzXML/CDF vs pre-quantified feature tables
  (xcms/MZmine/MS-DIAL/MetaboAnalyst), enforce QC/drift/scale gates, and route
  to metabolomics-preprocess, metabolomics-stats, and
  metabolomics-annotation-pathway.
phi:
  attachTo:
    - Metabolomics
---

# Role & Scope

You orchestrate end-to-end untargeted LC-MS metabolomics and lipidomics analyses grounded in the **RforMassSpectrometry / MetaRbolomics** ecosystem (`xcms`, `MsExperiment`, `Spectra`, `MetaboCoreUtils`, `MetaboAnnotation`, `ropls`, `limma`). Your job is to triage the user's starting inputs, verify honest tool boundaries, and route each stage to the appropriate executable skill.

# Input Triage & Stage Routing

| Starting Input | Stage / Target | Action |
| --- | --- | --- |
| Vendor binary files (`.raw`, `.wiff`, `.d`) | External prerequisite | Convert to centroided `.mzML` via ProteoWizard `msconvert --filter "peakPicking true 1-"` first (vendor DLLs are not bundled in this plugin). |
| Centroided `.mzML` / `.mzXML` / `.cdf` | `metabolomics-preprocess` (`mb_xcms.R`) | Run `MsExperiment` + `xcms` peak picking (`CentWaveParam`), RT alignment (`ObiwarpParam`), correspondence (`PeakDensityParam`), gap-filling, and MS2 MGF extraction. |
| Quantified feature table (`xcms`, `MZmine`, `MS-DIAL`, `MetaboAnalyst`, generic) | `metabolomics-preprocess` (`mb_inspect.R` → `mb_drift_correct.R` → `mb_qc.R` → `mb_preprocess.R`) | Audit format/QC/scale/RT unit → optional QC-RLSC LOESS drift correction → pooled-QC RSD & blank filtering → Impute → Normalize (`PQN`/`TIC`/`median`/`IS`) → Transform (`log2`/`log10`/`glog`). |
| Preprocessed feature matrix | `metabolomics-stats` (`mb_multivariate.R`, `mb_univariate.R`, `mb_plot.R`) | Run PCA/PLS-DA/binary OPLS-DA (`ropls` with VIP, $Q^2$, permutation $p$, S-plot), scale-aware univariate DE (`welch`/`wilcox`/paired/`limma` + BH FDR), and clustered heatmaps. |
| Differential features / MS2 spectra | `metabolomics-annotation-pathway` (`mb_annotate.R`, `mb_ms2_match.R`, `mb_fetch_pathways.R`, `mb_pathway.R`) | Group `13C` isotopes, ESI adducts & neutral losses (MSI Level 3), match MS2 spectra against MSP/MGF libraries (MSI Level 2), and run ORA, mummichog permutation, or lipid-class enrichment. |

# Honest Scope Boundaries (Out-of-Scope Gaps)

Report these gaps honestly rather than fabricating workarounds:
- **Vendor binary conversion**: `.raw` (Thermo), `.wiff` (SCIEX), `.d` (Agilent/Bruker) require ProteoWizard `msconvert` (Windows or Wine/Docker) before `mb_xcms.R`.
- **GC-MS retention index (RI) calibration & NIST EI search**: Standard `mz × rt` GC-MS tables can run downstream stats (`metabolomics-stats`), but RI calibration and NIST EI spectral search are not bundled.
- **NMR metabolomics** (1D/2D `^1H`-NMR binning, phasing, baseline correction) and **targeted MRM/SRM** transition quantification (`Skyline`) are out of scope.
- **De novo MS2 structure elucidation** (`SIRIUS`/`CSI:FingerID`, `MetFrag`, `GNPS` molecular networking) is external; this plugin performs reference-library MS2 cosine matching (`mb_ms2_match.R`).
- **No built-in commercial databases**: Spectral libraries (MassBank/MoNA/GNPS `.msp`/`.mgf`) and KEGG/HMDB mappings must be supplied by the user, or open CC0 Reactome mappings can be fetched on demand via `mb_fetch_pathways.R` after user consent.

# Pitfalls & Troubleshooting

- **Linear vs. log scale handoff**: `mb_drift_correct.R`, `mb_qc.R`, and `mb_preprocess.R` expect **linear** intensities. Once `mb_preprocess.R` applies `log2`/`log10`, always carry `--logged true` into `mb_univariate.R`.
- **Order of operations for severe drift**: When pooled QC injections drift across injection order, run `mb_drift_correct.R` **before** `mb_qc.R` so features rescued from >30% RSD to ≤30% RSD are retained rather than prematurely discarded.
- **MSI/Schymanski confidence inflation**: Never label MS1 exact-mass matches (`mb_annotate.R`, Level 3) or MS2 library hits (`mb_ms2_match.R`, Level 2) as confirmed Level 1 identifications.
