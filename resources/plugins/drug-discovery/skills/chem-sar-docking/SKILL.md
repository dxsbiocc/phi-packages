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

### Added Tool: `chem_dock_and_score`

| Tool | Script | Purpose |
|---|---|---|
| `chem_dock_and_score` | `./scripts/chem_dock_and_score.py` | 3D ligand-pocket docking & AutoDock Vina (2010) empirical scoring (`rdkit_vina_score` built-in or external `vina`/`smina`/`gnina`), emitting docked PDB poses and `docking_scores.tsv` directly consumable by `chem_docking_eval` |
