---
name: cloning-primer-design
description: >-
  Design PCR and cloning primers with SantaLucia nearest-neighbor Tm, GC%, 3'
  clamp, hairpin/dimer checks, and optimize coding sequences for target host
  codon usage while eliminating forbidden restriction sites.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - MolecularCloning
---

# Role & Scope

Design PCR and cloning primers with SantaLucia nearest-neighbor Tm, GC%, 3' clamp, hairpin/dimer checks, and optimize coding sequences for target host codon usage while eliminating forbidden restriction sites. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `mc_design_primers.py` | Design PCR, qPCR, Gibson, GoldenGate, or SDM primers with nearest-neighbor Tm, hairpin/dimer checks, and specificity audit | [Usage](#mc_design_primerspy) |
| `mc_codon_optimize.py` | Optimize CDS for E. coli, HEK293, CHO, or yeast expression while removing forbidden restriction sites and homopolymers | [Usage](#mc_codon_optimizepy) |
| `mc_crispr_design.py` | Design SpCas9/SpCas9-NG/Cas12a sgRNAs with Doench (2014) on-target scoring, Hsu (2013) MIT off-target scoring, and annealed cloning oligos | [Usage](#mc_crispr_designpy) |
| `mc_crispr_design.py` | Design SpCas9/SpCas9-NG/Cas12a sgRNAs with Doench (2014) on-target scoring, Hsu (2013) MIT off-target scoring, and annealed cloning oligos | [Usage](#mc_crispr_designpy) |
| `mc_crispr_design.py` | Design SpCas9/SpCas9-NG/Cas12a sgRNAs with Doench (2014) on-target scoring, Hsu (2013) MIT off-target scoring, and annealed cloning oligos | [Usage](#mc_crispr_designpy) |
| `mc_crispr_design.py` | Design SpCas9/SpCas9-NG/Cas12a sgRNAs with Doench (2014) on-target scoring, Hsu (2013) MIT off-target scoring, and annealed cloning oligos | [Usage](#mc_crispr_designpy) |
| `mc_crispr_design.py` | Design SpCas9/SpCas9-NG/Cas12a sgRNAs with Doench (2014) on-target scoring, Hsu (2013) MIT off-target scoring, and annealed cloning oligos | [Usage](#mc_crispr_designpy) |

---

## `mc_design_primers.py`

### When to Use
- Design primer pairs for PCR, qPCR, Gibson, GoldenGate, or SiteDirectedMutagenesis from FASTA or GenBank templates using SantaLucia (1998) nearest-neighbor thermodynamics and Owczarzy et al. (2008) Mg2+/dNTP/Na+ salt correction, scoring GC%, 3' clamp, homopolymers, hairpin/self-dimer/cross-dimer dG37, and optional background 3'-12mer mispriming.

### How to Use
```bash
python ./scripts/mc_design_primers.py \
  --template <template> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `mc_codon_optimize.py`

### When to Use
- Optimize a protein or DNA CDS FASTA for host expression (E_coli_K12, HEK293_Human, CHO_Cricetulus, S_cerevisiae), maximizing CAI while preserving 100% amino-acid identity, smoothing 30-bp GC windows, relaxing 5' secondary structure, and eliminating forbidden restriction sites, homopolymers, and cryptic E. coli Shine-Dalgarno motifs.

### How to Use
```bash
python ./scripts/mc_codon_optimize.py \
  --sequence_input <sequence_input> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

# Pitfalls & Troubleshooting

- **Tm matching & 3'-end stability**: Keep forward/reverse annealing `Tm` within 2 °C (typically 58–65 °C) and avoid strong 3' self-dimers or hairpins (`ΔG < -6 kcal/mol`) that cause primer-dimer amplification.
- **Host codon optimization vs cryptic motifs**: After `mc_codon_optimize.py`, verify that no forbidden cloning enzyme sites (e.g. `BsaI`/`BsmBI`), internal Shine-Dalgarno/poly-A sites, or extreme GC windows (`<30%` or `>70%`) were introduced.
- **Off-target binding check**: Always review template specificity warnings—primers binding repetitive regions or paralogs will yield non-specific amplicons despite optimal Tm.
