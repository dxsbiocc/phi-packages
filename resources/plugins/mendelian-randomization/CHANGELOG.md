# Changelog — mendelian-randomization

## 0.2.0 (2026-12-09)

- Rename the private environment to the plugin's full name (`mr` → `mendelian-randomization`); skills and agents now reference `plugin:mendelian-randomization`. The environment content and locks are unchanged; after upgrading, Phi builds the renamed environment once and garbage-collects the old one.

## 0.1.1 (2026-12-08)

- Redesign plugin `icon.svg` with a unified transparent-background style and visualization-plugin palette for light/dark mode consistency.

## 0.1.0 (2026-11-25)

- Initial release of the `mendelian-randomization` plugin (`toolPrefix: mr`, agent `MendelianRandomization`, skill `mr-workflow`) in locked Python 3.13 environment `plugin:mr` (`darwin-arm64`, `darwin-x64`, `linux-x64`).
- Added 4 deterministic tools (`mr_gwas_qc`, `mr_harmonize`, `mr_estimate`, `mr_coloc`) with JSON output schemas, `scientificContext`, and `.phi-artifact.json` descriptors.
