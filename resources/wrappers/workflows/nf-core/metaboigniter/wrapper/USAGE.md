# nf-core/metaboigniter

## Modes
- Untargeted LC-MS metabolomics: Provide `input` CSV of mzML files and set `polarity` (`positive` or `negative`).
- MS2 identification: Enable `identification=true` and choose `ms2_collection_model` when DDA MS2 spectra are present.
- Gap filling: Enable `requantification=true` to reduce missing values across aligned features.

## Built-in Flags
- Runs OpenMS centroiding (unless `skip_centroiding=true`), feature detection, RT alignment (`skip_alignment`), adduct detection, and feature linking.
- Outputs consensus feature quantification matrices and identification tables in `outdir`.

## Common Pitfalls
- Never mix positive and negative polarity mzML files in one run—split by `polarity` and run separately.
- If vendor raw files (`.raw`, `.d`, `.wiff`) were already centroided during msConvert, set `skip_centroiding=true` to avoid peak distortion.
- Verify RT and m/z tolerances match your instrument (Orbitrap vs Q-TOF).

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (100% Conda-capable).
- Allocate >= 16–32 GB RAM for cohorts with >50 mzML files.
