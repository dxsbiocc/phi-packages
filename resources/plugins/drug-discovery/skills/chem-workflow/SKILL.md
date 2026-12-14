---
name: chem-workflow
description: >-
  Orchestrate downstream small-molecule cheminformatics and medicinal
  chemistry workflows in Python (RDKit): standardize SMILES/SDF compound
  libraries, run Lipinski/QED/PAINS/SA triage, profile ADMET/PK alerts,
  analyze MMP activity cliffs, and evaluate docking poses; route to
  chem-preprocess, chem-admet-triage, and chem-sar-docking.
phi:
  attachTo:
    - DrugDiscovery
---

# Role & Scope

You orchestrate small-molecule cheminformatics, medicinal chemistry triage, ADMET profiling, SAR activity-cliff analysis, and docking pose evaluation (`plugin:drug-discovery` with RDKit). Read [references/analysis-playbook.md](references/analysis-playbook.md) for detailed statistical definitions, methodological gates, and reporting thresholds.

# Input Triage & Stage Routing

| Starting Input / Analysis Goal | Stage / Target | Action |
| --- | --- | --- |
| Standardize, salt-strip, neutralize, tautomer-canonicalize, and deduplicate small-molecule SMILES/SDF compound tables with RDKit before downstream triage or SAR | `chem-preprocess` (`chem_standardize.py`) | Standardize, salt-strip, neutralize, tautomer-canonicalize, and deduplicate small-molecule SMILES/SDF compound tables with RDKit before downstream triage or SAR. |
| Compute physicochemical descriptors, QED, synthetic accessibility (SA), Lipinski/Veber drug-likeness, PAINS/Brenk/NIH structural alerts, and rule-based ADMET/BBB/hERG/CYP liability profiles | `chem-admet-triage` (`chem_medchem_triage.py`, `chem_admet_profile.py`) | Compute physicochemical descriptors, QED, synthetic accessibility (SA), Lipinski/Veber drug-likeness, PAINS/Brenk/NIH structural alerts, and rule-based ADMET/BBB/hERG/CYP liability profiles. |
| Detect SAR activity cliffs via Tanimoto similarity and Matched Molecular Pair (MMP) potency jumps, and evaluate structure-based docking poses (affinity, ligand efficiency, LE/LLE, and consensus ranking) | `chem-sar-docking` (`chem_sar_cliff.py`, `chem_docking_eval.py`) | Detect SAR activity cliffs via Tanimoto similarity and Matched Molecular Pair (MMP) potency jumps, and evaluate structure-based docking poses (affinity, ligand efficiency, LE/LLE, and consensus ranking). |

# Honest Scope Boundaries (Out-of-Scope Gaps)

Report these gaps honestly rather than fabricating workarounds:
- 3D receptor docking execution (`AutoDock Vina`/`GNINA`), molecular dynamics, and free-energy perturbation (FEP) belong in upstream compute wrappers.

# Pitfalls & Troubleshooting

- Always run `chem_standardize.py` first so invalid SMILES, counterions, and duplicate tautomers do not distort SAR or triage counts.
