---
name: chem-preprocess
description: >-
  Standardize, salt-strip, neutralize, tautomer-canonicalize, and deduplicate
  small-molecule SMILES/SDF compound tables with RDKit before downstream
  triage or SAR.
phi:
  environment: plugin:drug-discovery
  tools: ./tools.yaml
  attachTo:
    - DrugDiscovery
---

# Role & Scope

Standardize, salt-strip, neutralize, tautomer-canonicalize, and deduplicate small-molecule SMILES/SDF compound tables with RDKit before downstream triage or SAR. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `chem_standardize.py` | Standardize small-molecule structures (TSV/CSV/SMI/SDF): strip salts, neutralize, canonicalize SMILES, and deduplicate by InChIKey | [Usage](#chem_standardizepy) |

---

## `chem_standardize.py`

### When to Use
- Standardize small-molecule structures (TSV/CSV/SMI/SDF): strip salts and solvents keeping the largest organic fragment, neutralize ionized groups, canonicalize SMILES, compute structure keys (InChIKey or graph hash), flag invalid SMILES and stereochemistry, and deduplicate compounds.

### How to Use
```bash
python ./scripts/chem_standardize.py \
  --compounds <compounds> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

# Pitfalls & Troubleshooting

- **Salt stripping & parent neutralization**: Always standardize mixtures, counterions, and tautomers before descriptor or fingerprint calculation so identical compounds do not split across duplicate rows.
- **Invalid SMILES & valence errors**: Inspect `n_invalid` and rejected records in stdout JSON rather than silently dropping failed structures—broken SMILES often indicate upstream vendor-table formatting or delimiter corruption.
- **Stereochemistry preservation**: Use `inchikey` (full 27-char) vs connectivity block (`inchikey_14`) deliberately when deduplicating stereoisomers vs racemates.
