---
name: chem-admet-triage
description: >-
  Compute physicochemical descriptors, QED, synthetic accessibility (SA),
  Lipinski/Veber drug-likeness, PAINS/Brenk/NIH structural alerts, and
  rule-based ADMET/BBB/hERG/CYP liability profiles.
phi:
  environment: plugin:drug-discovery
  tools: ./tools.yaml
  attachTo:
    - DrugDiscovery
---

# Role & Scope

Compute physicochemical descriptors, QED, synthetic accessibility (SA), Lipinski/Veber drug-likeness, PAINS/Brenk/NIH structural alerts, and rule-based ADMET/BBB/hERG/CYP liability profiles. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `chem_medchem_triage.py` | Run medicinal chemistry triage: Lipinski/Veber/QED/Fsp3 descriptors, PAINS/Brenk structural alerts, and Butina diversity clustering | [Usage](#chem_medchem_triagepy) |
| `chem_admet_profile.py` | Profile physicochemical ADMET and safety liabilities: BOILED-Egg HIA/BBB, ESOL solubility, and hERG/DILI/phospholipidosis flags | [Usage](#chem_admet_profilepy) |
| `chem_mpo_pareto.py` | Multi-Parameter Optimization (MPO) desirability scoring and non-dominated Pareto front prioritization combining potency with QED/ADMET/SA | [Usage](#chem_mpo_paretopy) |

---

## `chem_medchem_triage.py`

### When to Use
- Medicinal chemistry library triage: compute MW, cLogP, TPSA, HBD, HBA, RotBonds, Fsp3, QED, synthetic complexity (1-10), Lipinski Ro5 & Veber compliance, PAINS & Brenk structural alerts, Bemis-Murcko scaffolds, and Taylor-Butina ECFP4 diversity clusters with lead-like/drug-like tiers.

### How to Use
```bash
python ./scripts/chem_medchem_triage.py \
  --compounds <compounds> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `chem_admet_profile.py`

### When to Use
- Physicochemical ADMET and safety liability profiling: BOILED-Egg HIA and BBB permeation classification, Wager CNS MPO (0-6), Delaney ESOL aqueous solubility logS, Pfizer 3/75 promiscuity risk, GSK 4/400 ADMET risk, and hERG basic-amine lipophilicity liability flagging.

### How to Use
```bash
python ./scripts/chem_admet_profile.py \
  --compounds <compounds> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `chem_mpo_pareto.py`

### When to Use
- Lead optimization and compound series prioritization when balancing competing objectives (potency `pIC50`/`IC50_nM`, `QED`, `cLogP`, `TPSA`, `SA_score`, `ESOL logS`, and PAINS/Brenk alerts) via Derringer-Suich composite desirability and non-dominated Pareto front ranking (`pareto_rank = 1, 2, ...`).

### How to Use
```bash
python ./scripts/chem_mpo_pareto.py \
  --compounds <compounds> \
  --potency_col pIC50 \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect `mpo_pareto_ranked.tsv`, `pareto_front.tsv`, and `mpo_pareto.png` before proceeding.

---

# Pitfalls & Troubleshooting

- **PAINS/Brenk alerts are triage flags, not absolute disqualifiers**: Inspect flagged substructures in context (e.g., covalent warheads or approved-drug motifs) and require orthogonal assay confirmation rather than blind deletion.
- **Beyond-Rule-of-5 (bRo5) modalities**: Lipinski Ro5 and BOILED-Egg heuristics apply to classical oral small molecules; do not misclassify macrocycles, PROTACs, or peptides as automatic failures without modality-appropriate criteria.
- **Empirical ADMET limits**: Physicochemical surrogates (ESOL, BOILED-Egg, hERG/DILI rules) are first-pass filters and never substitute for experimental microsomal stability, Caco-2/MDCK permeability, or patch-clamp hERG assays.
