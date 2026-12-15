# Changelog — methylation

## 2.0.0 (2026-12-15)

- Migrated all DNA methylation scripts to the unified R 4.5 + Bioconductor 3.22 (`phi-r`) environment (`environments/r.yaml` and `environments/environment.yml`).
- Added reference-based cell-type deconvolution (`meth_deconv`), EWAS (`meth_ewas`), epigenetic age clocks (`meth_clock`), and cis-eQTM association (`meth_eqtm`).

## 1.0.0 (2026-12-14)

- Refactored plugin into the 4-skill architecture matching the omics plugin standard:
  - `methylation-workflow` (orchestrator-only triage & routing skill).
  - `methylation-preprocess` (`meth_inspect.py`, `meth_merge.py`, `meth_qc.py`, `tools.yaml`, output schemas).
  - `methylation-dmr` (`meth_dmr.py`, `tools.yaml`, output schema).
  - `methylation-annotation` (`meth_annotate.py`, `tools.yaml`, output schema).
- Extracted shared utilities into `lib/_common.py` with explicit UTF-8 file I/O across all scripts.
- Updated `agents/Methylation.md` (`environment: phi:base@1`, all 4 skills, skill routing table) and `phi-package.yaml`.

## 0.1.3 (2026-12-08)

- Redesign plugin `icon.svg` with a unified transparent-background style and visualization-plugin palette for light/dark mode consistency.

## 0.1.2 (2026-11-29)

- Synced `README.md` version header and incremented patch version to preserve immutable registry archive digests.

## 0.1.1 (2026-11-25)

- Aligned `agents/Methylation.md` YAML frontmatter with the Phi Agent contract (`name`, `tools`, `skills`, `delegationMode`, `delegation`, `fallback`).

## 0.1.0 (2026-11-25)

- Initial release of the `methylation` plugin (`toolPrefix: meth`, agent `Methylation`, skill `methylation-workflow`) in locked Python 3.13 environment `plugin:methylation` (`darwin-arm64`, `darwin-x64`, `linux-x64`), providing the downstream statistical counterpart to `nf-core/methylseq`, `bismark`, and `methyldackel` wrappers.
- Added 5 deterministic tools (`meth_inspect`, `meth_merge`, `meth_qc`, `meth_dmr`, `meth_annotate`) with JSON output schemas, `scientificContext` annotations, and contract-1.0.0 `.phi-artifact.json` descriptors.
