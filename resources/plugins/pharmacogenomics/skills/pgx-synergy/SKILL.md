---
name: pgx-synergy
description: >-
  Quantify pairwise drug-combination synergy and antagonism surfaces across
  dose matrices using Bliss independence, Loewe additivity, HSA, and ZIP
  reference models.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - Pharmacogenomics
---

# Role & Scope

Quantify pairwise drug-combination synergy and antagonism surfaces across dose matrices using Bliss independence, Loewe additivity, HSA, and ZIP reference models. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `pgx_synergy.py` | Quantify 2D drug-combination synergy across HSA, Bliss, Loewe, and ZIP models with synergy surface heatmaps | [Usage](#pgx_synergypy) |

---

## `pgx_synergy.py`

### When to Use
- Analyze 2D drug-combination dose-response matrices using HSA, Bliss Independence, Loewe Additivity, and ZIP (Zero Interaction Potency) synergy models (reported on the standard -100..+100 percent excess inhibition scale where >10 is synergistic and <-10 is antagonistic).

### How to Use
```bash
python ./scripts/pgx_synergy.py \
  --input <input> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

# Pitfalls & Troubleshooting

- **Reference-model divergence**: HSA, Bliss, Loewe, and ZIP test different null hypotheses (Loewe requires monotonic single-agent Hill fits); report all four scores and investigate large disagreements rather than cherry-picking HSA.
- **Cytostatic vs cytotoxic single-agent baselines**: Verify monotherapy dose-response curves span informative inhibition ranges; flat or noisy monotherapy arms distort Loewe/ZIP synergy surfaces.
- **Edge-dose artifacts**: Check whether high synergy scores occur only at toxic top concentrations or across physiologically relevant interior doses, and inspect the 2D surface heatmap for isolated single-well outliers.
