---
name: immuno-repertoire-qc
description: >-
  Inspect and validate AIRR/MiXCR/10x VDJ immune repertoire tables (productive
  fraction, chain composition, CDR3 length, V/J gene usage) and compute
  Shannon/Simpson/Chao1/D50 clonality and Hill diversity spectra.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - Immunoinformatics
---

# Role & Scope

Inspect and validate AIRR/MiXCR/10x VDJ immune repertoire tables (productive fraction, chain composition, CDR3 length, V/J gene usage) and compute Shannon/Simpson/Chao1/D50 clonality and Hill diversity spectra. Full CLI flags and defaults live in [tools.yaml](tools.yaml). Raw BCR/TCR FASTQ preprocessing, Immcantation V(D)J annotation, and clonal clustering belong in the upstream `nf-core/workflows/airrflow` v5.1.2 wrapper (fetch public cohorts via `local/modules/sra-fastq-fetch --target_pipeline airrflow`, then pass its published `<outdir>/samplesheet.tsv` into `airrflow`).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `imm_repertoire_inspect.py` | Harmonize AIRR, 10x V(D)J, TRUST4, and MiXCR repertoire tables with productive-chain, CDR3, and V/J QC | [Usage](#imm_repertoire_inspectpy) |
| `imm_diversity.py` | Compute repertoire diversity (Shannon, Pielou clonality, Gini-Simpson, D50, Hill numbers) with rarefaction and group tests | [Usage](#imm_diversitypy) |

---

## `imm_repertoire_inspect.py`

### When to Use
- Harmonize AIRR, 10x Cell Ranger V(D)J, TRUST4, and MiXCR repertoire tables into standardized AIRR-compatible TSV with per-sample QC metrics (productive %, out-of-frame/stop %, chain breakdown, CDR3 AA length & Kyte-Doolittle hydropathy) and spectratype QC figure.

### How to Use
```bash
python ./scripts/imm_repertoire_inspect.py \
  --inputs <inputs> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `imm_diversity.py`

### When to Use
- Compute per-sample repertoire diversity (Shannon entropy in bits and nats, Pielou clonality, Gini-Simpson, Inverse Simpson, D50), clonal homeostasis space tiers, V-J gene pairing usage matrix, and optional Mann-Whitney / Kruskal-Wallis + BH FDR group comparisons.

### How to Use
```bash
python ./scripts/imm_diversity.py \
  --repertoire <repertoire> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

# Pitfalls & Troubleshooting

- **Sequencing-depth confounding in diversity**: Raw richness and Shannon entropy scale with read/UMI depth; always inspect rarefied diversity metrics and sample read counts before claiming biological diversity differences.
- **Non-productive & out-of-frame rearrangements**: Confirm `productive_only` filtering is applied consistently when comparing functional TCR/BCR repertoires, and flag samples with abnormally high non-productive fractions.
- **Single-cell vs bulk repertoire interpretation**: Bulk CDR3β counts reflect mRNA abundance plus clonal expansion, whereas 10x V(D)J cell barcodes measure cellular clonality; never pool bulk and single-cell metrics without explicit normalization.
