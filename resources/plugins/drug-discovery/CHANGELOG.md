# Changelog — drug-discovery

## [1.0.0] - 2026-12-14

### Changed
- Refactored `drug-discovery` to the modular 4-skill architecture (`chem-workflow` orchestrator + `chem-preprocess`, `chem-admet-triage`, `chem-sar-docking`).
- Extracted shared utilities to `lib/` and moved tool parameter specifications into declarative `tools.yaml` manifests.

## 0.2.0 (2026-12-09)

- Rename the private environment to the plugin's full name (`chem` → `drug-discovery`); skills and agents now reference `plugin:drug-discovery`. The environment content and locks are unchanged; after upgrading, Phi builds the renamed environment once and garbage-collects the old one.

## 0.1.1 (2026-12-08)

- Redesign plugin `icon.svg` with a unified transparent-background style and visualization-plugin palette for light/dark mode consistency.

## 0.1.0 (2026-11-27)

Initial release of the small-molecule drug discovery, ADMET, and virtual-screening plugin (`toolPrefix: chem`, agent `DrugDiscovery`, private locked environment `plugin:chem`).

- `chem_standardize`: Salt/solvent stripping, functional-group neutralization, canonical SMILES, `InChIKey`/graph-hash deduplication, and stereochemistry/validity QC.
- `chem_medchem_triage`: QED, synthetic complexity, Lipinski Ro5 & Veber rules, PAINS/Brenk alerts, Bemis-Murcko scaffolds, and Taylor-Butina ECFP4 clustering.
- `chem_sar_cliff`: `pIC50`, `LE`, `LLE`, pairwise ECFP4 Tanimoto similarity, Guha-Van Drie `SALI`, and activity-cliff detection.
- `chem_admet_profile`: BOILED-Egg (`HIA`/`BBB`), Wager CNS MPO, Delaney ESOL `logS`, Pfizer `3/75`, GSK `4/400`, and hERG liability profiling.
- `chem_docking_eval`: PAINS filtering, size-normalized `LE_dock` & `SILE`, optional consensus scoring, and cluster-diverse virtual-screening hit selection.
