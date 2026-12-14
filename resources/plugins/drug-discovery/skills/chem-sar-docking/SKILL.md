---
name: chem-sar-docking
description: >-
  Detect SAR activity cliffs via Tanimoto similarity and Matched Molecular
  Pair (MMP) potency jumps, and evaluate structure-based docking poses
  (affinity, ligand efficiency, LE/LLE, and consensus ranking).
phi:
  environment: plugin:drug-discovery
  tools: ./tools.yaml
  attachTo:
    - DrugDiscovery
---

# Role & Scope

Detect SAR activity cliffs via Tanimoto similarity and Matched Molecular Pair (MMP) potency jumps, and evaluate structure-based docking poses (affinity, ligand efficiency, LE/LLE, and consensus ranking). Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `chem_sar_cliff.py` | Analyze Structure-Activity Relationships (pIC50, LE, LLE) and detect matched-pair activity cliffs via SALI | [Usage](#chem_sar_cliffpy) |
| `chem_docking_eval.py` | Evaluate virtual-screening docking scores with PAINS/Brenk filtering, ligand efficiency (LE/SILE), and multi-engine consensus ranking | [Usage](#chem_docking_evalpy) |
| `chem_scaffold_mmp.py` | Decompose Bemis-Murcko scaffolds, cluster series via Taylor-Butina ECFP4 Tanimoto, and run RDKit Hussain-Rea Matched Molecular Pair Analysis (MMPA) | [Usage](#chem_scaffold_mmppy) |
| `chem_rgroup_freewilson.py` | Perform RDKit R-group decomposition (`rdFMCS` + `rdRGroupDecomposition`) and Free-Wilson additive QSAR modeling with LOO $Q^2$ and virtual R-group enumeration | [Usage](#chem_rgroup_freewilsonpy) |

---

## `chem_sar_cliff.py`

### When to Use
- Structure-Activity Relationship (SAR) and activity-cliff analysis: normalize potency to pIC50, compute Ligand Efficiency (LE) and Lipophilic Ligand Efficiency (LLE), build pairwise ECFP4 Tanimoto similarity matrix, compute Guha-Van Drie SALI, and flag Activity Cliffs.

### How to Use
```bash
python ./scripts/chem_sar_cliff.py \
  --compounds <compounds> \
  --potency_col <potency_col> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `chem_docking_eval.py`

### When to Use
- Virtual-screening docking and co-folding score evaluation: join ligand structures, filter PAINS/Brenk alerts, compute size-normalized LE_dock and SILE, fuse optional auxiliary scores via consensus ranking, and select cluster-diverse top hits.

### How to Use
```bash
python ./scripts/chem_docking_eval.py \
  --docking_scores <docking_scores> \
  --score_col <score_col> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

# Pitfalls & Troubleshooting

- Convert IC50/Ki/EC50 to consistent pActivity (`-log10(M)`) before computing activity-cliff potency deltas.
- Docking scores are relative enrichment metrics within a binding pocket, not absolute experimental binding free energies.
- For 3D docking pose generation, use upstream `autodock_vina` or `gnina` wrappers before evaluating scores with `chem_docking_eval.py`.

---

## `chem_scaffold_mmp.py`

### When to Use
- Decompose compound series into exact and generic Bemis-Murcko frameworks, cluster chemical series via Taylor-Butina ECFP4 Tanimoto distance, and extract Hussain-Rea Matched Molecular Pairs (`rdMMPA`) with median $\Delta\text{pIC50}$, $\Delta\text{cLogP}$, and $\Delta\text{TPSA}$ across `R1 >> R2` transformations.

### How to Use
```bash
python ./scripts/chem_scaffold_mmp.py \
  --compounds <compounds> \
  --potency_col <potency_col> \
  --output_dir <output_dir>
```
