---
name: cloning-workflow
description: >-
  Orchestrate in-silico molecular cloning and construct verification workflows
  in Python: design PCR/cloning primers with nearest-neighbor Tm and dimer
  checks, optimize host codon usage, simulate Golden Gate/Gibson/restriction
  assemblies, and verify Sanger sequencing traces against expected constructs;
  route to cloning-primer-design, cloning-assembly, and cloning-verification.
phi:
  attachTo:
    - MolecularCloning
---

# Role & Scope

You orchestrate in-silico primer design, codon optimization, DNA construct assembly, and Sanger verification workflows in Python (`phi:base@1`). Read [references/analysis-playbook.md](references/analysis-playbook.md) for detailed statistical definitions, methodological gates, and reporting thresholds.

# Input Triage & Stage Routing

| Starting Input / Analysis Goal | Stage / Target | Action |
| --- | --- | --- |
| Design PCR and cloning primers with SantaLucia nearest-neighbor Tm, GC%, 3' clamp, hairpin/dimer checks, and optimize coding sequences for target host codon usage while eliminating forbidden restriction sites | `cloning-primer-design` (`mc_design_primers.py`, `mc_codon_optimize.py`) | Design PCR and cloning primers with SantaLucia nearest-neighbor Tm, GC%, 3' clamp, hairpin/dimer checks, and optimize coding sequences for target host codon usage while eliminating forbidden restriction sites. |
| Simulate and validate Golden Gate (BsaI/BsmBI overhang fidelity), Gibson/HiFi homology overlap, and restriction-ligation plasmid assemblies with frame and junction checks | `cloning-assembly` (`mc_assemble_construct.py`) | Simulate and validate Golden Gate (BsaI/BsmBI overhang fidelity), Gibson/HiFi homology overlap, and restriction-ligation plasmid assemblies with frame and junction checks. |
| Align Sanger sequencing reads (FASTA/FASTQ/AB1 text exports) against the expected plasmid construct to detect point mutations, indels, frameshifts, and coverage gaps | `cloning-verification` (`mc_sanger_verify.py`) | Align Sanger sequencing reads (FASTA/FASTQ/AB1 text exports) against the expected plasmid construct to detect point mutations, indels, frameshifts, and coverage gaps. |

# Honest Scope Boundaries (Out-of-Scope Gaps)

Report these gaps honestly rather than fabricating workarounds:
- Binary `.ab1` chromatogram trace peak-calling and de novo genome-wide primer specificity BLAST against multi-GB genomes are out of scope.

# Pitfalls & Troubleshooting

- Always confirm plasmid orientation, resistance marker, and reading frame after `mc_assemble_construct.py` before ordering primers or gene fragments.
