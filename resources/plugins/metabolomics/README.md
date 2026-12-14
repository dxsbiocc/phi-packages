# Metabolomics Plugin

End-to-end untargeted LC-MS metabolomics and lipidomics plugin built on the **R / Bioconductor (`RforMassSpectrometry`)** ecosystem (`xcms`, `MsExperiment`, `Spectra`, `MetaboCoreUtils`, `MetaboAnnotation`, `ropls`, `limma`, `ggplot2`/`ggprism`).

## Architecture

- **Agent**: `Metabolomics` (`agents/Metabolomics.md`)
- **Environment**: `plugin:metabolomics` (`environments/environment.yml` for Linux conda/bioconda; `environments/r.yaml` for macOS/Windows `phi-r`, R 4.5.3 + Bioconductor 3.22)
- **Shared Helpers**: `lib/_common.R` (`optparse` CLI parsing, `phikit.R` JSON envelope & contract-1.0.0 `.phi-artifact.json` provenance, multi-vendor feature-table parser, `ggprism` publication plots)
- **Tool Prefix**: `mb`

## Skills & Tools

| Skill | Scripts (`mb_*`) | Scope |
| --- | --- | --- |
| `metabolomics-workflow` | *(orchestrator)* | Triage raw vendor files vs. centroided `mzML` vs. feature tables; enforce scale, QC, and MSI confidence gates |
| `metabolomics-preprocess` | `mb_xcms.R`, `mb_inspect.R`, `mb_qc.R`, `mb_drift_correct.R`, `mb_preprocess.R` | Raw `mzML`/`mzXML`/`CDF` peak picking & alignment (`xcms`), format/QC/scale audit, pooled-QC RSD & blank filtering, QC-RLSC LOESS drift correction, fixed-order Impute → Normalize → Transform |
| `metabolomics-stats` | `mb_multivariate.R`, `mb_univariate.R`, `mb_plot.R` | PCA, PLS-DA & binary OPLS-DA (`ropls` with VIP, $R^2Y$/$Q^2$, permutation $p$, S-plot), scale-aware Welch/Wilcoxon/paired/`limma` covariate DE + BH FDR + volcano, z-score clustered heatmaps |
| `metabolomics-annotation-pathway` | `mb_annotate.R`, `mb_ms2_match.R`, `mb_fetch_pathways.R`, `mb_pathway.R` | `13C` isotope/ESI adduct/neutral-loss pseudospectra & exact-mass matching (MSI L3), MSP/MGF MS2 cosine matching + mirror plot (MSI L2), CC0 Reactome ChEBI fetcher, ORA / mummichog permutation / lipid-class enrichment |

## Scope Boundaries

- Vendor binary conversion (`.raw`, `.wiff`, `.d`) requires ProteoWizard `msconvert` prior to `mb_xcms.R`.
- GC-MS RI calibration/NIST EI search, NMR, targeted MRM, and de novo MS2 structure elucidation (`SIRIUS`, `MetFrag`, `GNPS`) are out of scope.
- Reference spectral libraries (MassBank/MoNA/GNPS `.msp`/`.mgf`) and KEGG/HMDB mappings are user-supplied (or open CC0 Reactome via `mb_fetch_pathways.R`).
