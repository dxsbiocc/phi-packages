---
name: cloning-assembly
description: >-
  Simulate and validate Golden Gate (BsaI/BsmBI overhang fidelity),
  Gibson/HiFi homology overlap, and restriction-ligation plasmid assemblies
  with frame and junction checks.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - MolecularCloning
---

# Role & Scope

Simulate and validate Golden Gate (BsaI/BsmBI overhang fidelity), Gibson/HiFi homology overlap, and restriction-ligation plasmid assemblies with frame and junction checks. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `mc_assemble_construct.py` | Simulate GoldenGate, Gibson, or restriction-ligation construct assembly with overhang fidelity and scar/frame verification | [Usage](#mc_assemble_constructpy) |
| `mc_multifrag_opt.py` | Optimize multi-fragment Golden Gate 4-bp overhang fidelity sets (Potapov 2018) or Gibson overlap $T_m$/hairpin/dimer uniformity | [Usage](#mc_multifrag_optpy) |

---

## `mc_assemble_construct.py`

### When to Use
- Virtually assemble DNA fragments and optional vector backbone using GoldenGate (Type IIS overhang graph + fidelity & retained-site audit), Gibson (15-60 bp terminal overlap stitching & Tm), or RestrictionLigation (35+ Type II enzymes with compatible cohesive ends), exporting FASTA, annotated GenBank .gb, junction audit TSV, and a 2-panel plasmid map + virtual 1% agarose gel.

### How to Use
```bash
python ./scripts/mc_assemble_construct.py \
  --fragments <fragments> \
  --output_dir <output_dir> \
  --method <method>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `mc_multifrag_opt.py`

### When to Use
- Design high-fidelity orthogonal 4-bp Golden Gate overhang sets (Potapov 2018 T4 ligase fidelity matrix + multi-start swap optimization + internal Type IIS site audit) or optimize multi-fragment Gibson/HiFi terminal overlap lengths for uniform $T_m$, low hairpin $\Delta G_{37}$, and minimal cross-junction mispriming.

### How to Use
```bash
python ./scripts/mc_multifrag_opt.py \
  --method GoldenGate \
  --fragments <fragments> \
  --enzyme BsaI \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect `multifrag_junctions.tsv`, `multifrag_compatibility_matrix.tsv`, and `mc_multifrag_opt.png`.

---

# Pitfalls & Troubleshooting

- **GoldenGate overhang fidelity**: Avoid palindromic 4-nt overhangs (e.g. `AATT`, `GATC`) and near-cognate pairs that cause misligation; confirm all internal Type IIS recognition sites are domesticated before assembly.
- **Gibson overlap thermodynamics**: Verify 20–40 bp overlaps have balanced `Tm` (~50–60 °C) and low secondary structure (`ΔG`), otherwise exonuclease-exposed single strands fold back and stall assembly.
- **Reading frame & junction audit**: Always inspect the assembled virtual construct for intact start/stop codons, in-frame linker junctions, and expected total length before ordering primers or gene fragments.
