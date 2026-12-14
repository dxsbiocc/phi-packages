---
name: structure-input-prep
description: >-
  Prepare and validate protein/complex structure inputs before launching GPU
  design wrappers: inspect PDB/mmCIF chain IDs, residue numbering gaps, and
  HETATM ligands with `pd_inspect_structure`; validate RFdiffusion3
  JSON/contig specifications against target structures with
  `pd_validate_rfd3_spec`.
phi:
  environment: phi:python@1
  tools: ./tools.yaml
  attachTo:
    - ProteinDesign
---

# Role & Scope

Prepare and validate protein/complex structure inputs before launching GPU design wrappers: inspect PDB/mmCIF chain IDs, residue numbering gaps, and HETATM ligands with `pd_inspect_structure`; validate RFdiffusion3 JSON/contig specifications against target structures with `pd_validate_rfd3_spec`. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

## Reference Guides

- [references/contig-and-ligand-guide.md](references/contig-and-ligand-guide.md) — RFD3 contig syntax, chain breaks (`/0`), motif scaffolding, ligand CCD vs SMILES rules

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `inspect_structure.py` | Inspect PDB/mmCIF protein chains, residue ranges, numbering gaps, polymer lengths, and non-water HETATM ligands | [Usage](#inspect_structurepy) |
| `validate_rfd3_spec.py` | Validate RFdiffusion3 JSON/contig specifications against target PDB/mmCIF chains, residue indices, and ligand codes | [Usage](#validate_rfd3_specpy) |

---

## `inspect_structure.py`

### When to Use
- Inspect a PDB or mmCIF structure file and report exact protein chain IDs, residue numbering ranges, internal numbering gaps, polymer length, and non-water HETATM ligands (name, chain, atom count). Run before authoring any RFD3 contig or chain selection.

### How to Use
```bash
python ./scripts/inspect_structure.py \
  --input <input>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `validate_rfd3_spec.py`

### When to Use
- Validate an RFdiffusion3 input JSON file or a quick contig string (optionally cross-checking referenced chains, residue ranges, and ligand codes against an input PDB/mmCIF structure) before submitting a GPU wrapper run.

### How to Use
```bash
python ./scripts/validate_rfd3_spec.py \
  --inputs_json <inputs_json> \
  --contig <contig> \
  --input_structure <input_structure>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

# Pitfalls & Troubleshooting

- Always run `inspect_structure.py` before authoring any RFD3 contig so exact chain IDs and numbering gaps are verified.
- Only launch GPU wrappers after `validate_rfd3_spec.py` returns `valid: true` with zero errors.
