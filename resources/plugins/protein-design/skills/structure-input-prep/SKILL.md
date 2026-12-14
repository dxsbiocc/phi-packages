---
name: structure-input-prep
description: >-
  Prepare, repair, and validate protein/complex structure inputs before
  launching GPU design wrappers: Biotite inspection of chains, gaps, sequence
  fingerprints, and multi-ligand conflicts (`pd_inspect_structure`); Chaperone
  multi-ligand chain splitting and water stripping (`pd_prepare_structure`);
  and RFdiffusion3 JSON/contig validation (`pd_validate_rfd3_spec`).
phi:
  environment: plugin:protein-design
  tools: ./tools.yaml
  attachTo:
    - ProteinDesign
---

# Role & Scope

Prepare, repair, and validate PDB/mmCIF inputs locally on CPU using Biotite before spending GPU time on Nextflow wrappers. Directly implements the input-hygiene rules from `RosettaCommons/chaperone` (`debugging-inputs`). Full CLI flags live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard checks directly from the plugin. Whenever you need custom preprocessing logic or standalone project scripts, copy the script into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

## Reference Guides

- [references/contig-and-ligand-guide.md](references/contig-and-ligand-guide.md) — RFD3 contig syntax, chain breaks (`/0`), motif scaffolding, and ligand CCD vs SMILES rules.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `inspect_structure.py` | Inspect PDB/mmCIF chains, gaps, sequence fingerprint, HETATM ligands, and multi-ligand same-chain conflicts | [Usage](#inspect_structurepy) |
| `prepare_structure.py` | Split multi-ligand chains onto unique chain IDs (Chaperone fix), strip waters, or filter chains | [Usage](#prepare_structurepy) |
| `validate_rfd3_spec.py` | Validate RFD3 JSON/contig specifications against target PDB/mmCIF chains, residue bounds, and ligands | [Usage](#validate_rfd3_specpy) |

---

## `inspect_structure.py`

### When to Use
- Always run first on any target PDB/mmCIF before authoring an RFD3 contig, selecting chains, or launching GPU wrappers.
- Automatically flags Chaperone's known multi-ligand same-chain pitfall (e.g., ADP + MG + substrate on one chain) that breaks downstream RFD3 → AF3/Boltz2 RMSD pairing.

### How to Use
```bash
python ./scripts/inspect_structure.py \
  --input data/target.cif
```

---

## `prepare_structure.py`

### When to Use
- When `inspect_structure.py` warns that multiple ligands share a chain, or when a protein chain carries a co-crystallized ligand on the same chain ID, or when waters/unwanted chains need stripping before RFD3/AF3/Boltz2.

### How to Use
```bash
python ./scripts/prepare_structure.py \
  --input data/theozyme_raw.pdb \
  --output data/theozyme_clean.pdb \
  --split_ligands true \
  --remove_waters true
```

---

## `validate_rfd3_spec.py`

### When to Use
- Validate an RFdiffusion3 JSON spec or contig string against the cleaned target structure before submitting `local/modules/rfd3` or `local/workflows/protein-binder-design`.

### How to Use
```bash
python ./scripts/validate_rfd3_spec.py \
  --contig "A1-120/0 60-90" \
  --input_structure data/theozyme_clean.pdb \
  --ligand LIG
```

---

# Pitfalls & Troubleshooting

- **Multi-ligand theozyme RMSD mismatch**: Never pass a PDB with two ligands on the same chain into RFD3 + AF3; run `prepare_structure.py --split_ligands true` first.
- **Malformed external PDB CONECT records**: All scripts load structures with Biotite `include_bonds=False` (Chaperone convention) to avoid `Atom IDs are not strictly increasing` crashes.
- **GPU gate**: Only launch `local/modules/rfd3` after `validate_rfd3_spec.py` returns `"valid": true`.
