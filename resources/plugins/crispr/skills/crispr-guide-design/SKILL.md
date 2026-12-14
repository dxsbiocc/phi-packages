---
name: crispr-guide-design
description: >-
  Design and score SpCas9/Cas12a sgRNAs (Doench Rule Set
  2/GC/homopolymer/restriction checks), design prime-editing pegRNAs (PBS +
  RTT + nicking sgRNA), scan off-target sites (CFD/MIT scores), and audit
  sgRNA libraries for balance and cloning collisions.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - Crispr
---

# Role & Scope

Design and score SpCas9/Cas12a sgRNAs (Doench Rule Set 2/GC/homopolymer/restriction checks), design prime-editing pegRNAs (PBS + RTT + nicking sgRNA), scan off-target sites (CFD/MIT scores), and audit sgRNA libraries for balance and cloning collisions. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `crispr_design_guides.py` | Design CRISPR sgRNAs for SpCas9/SpCas9-NG/SaCas9/Cas12a across KO, CRISPRi/a, and base-editing modes with cloning oligos | [Usage](#crispr_design_guidespy) |
| `crispr_design_pegrna.py` | Design Prime Editing (PE2/PE3/PE3b) pegRNAs, optional 3'-tevopreQ1 epegRNAs, and nicking ngRNAs | [Usage](#crispr_design_pegrnapy) |
| `crispr_offtarget_scan.py` | Perform PAM-anchored off-target mismatch scan (0–4 mm) with MIT and CFD specificity scores | [Usage](#crispr_offtarget_scanpy) |
| `crispr_library_check.py` | Audit pooled sgRNA libraries for duplicate IDs/sequences, Pol III TTTT terminators, enzyme collisions, and gene coverage | [Usage](#crispr_library_checkpy) |

---

## `crispr_design_guides.py`

### When to Use
- Design CRISPR guide RNAs from target FASTA sequences across SpCas9, SpCas9-NG, SaCas9, or Cas12a nucleases in knockout, CRISPRi, CRISPRa, CBE, or ABE mode, computing efficiency score, Bae et al. MMEJ out-of-frame KO score, Pol III/restriction enzyme flags, CBE/ABE window bystander & stop-codon annotations, and ready-to-order Golden Gate oligos.

### How to Use
```bash
python ./scripts/crispr_design_guides.py \
  --target_fasta <target_fasta> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `crispr_design_pegrna.py`

### When to Use
- Design Prime Editing (PE2, PE3, and PE3b) pegRNAs, optional 3'-tevopreQ1 epegRNAs, and opposite-strand nicking sgRNAs (ngRNAs) from wild-type and edited DNA sequences (>=60 bp), scoring SantaLucia PBS Tm, RTT 5'-C scaffold-pairing penalties, Pol III TTTT motifs, and synonymous PAM-disrupting codon hints.

### How to Use
```bash
python ./scripts/crispr_design_pegrna.py \
  --wt_seq <wt_seq> \
  --edited_seq <edited_seq> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `crispr_offtarget_scan.py`

### When to Use
- Perform a PAM-anchored mismatch off-target search (0..4 mismatches, optional NAG/NGA non-canonical PAMs) across a reference/panel FASTA, computing per-site and aggregate Hsu-Zhang MIT and Doench 2016 CFD specificity scores and flagging seed-perfect off-targets.

### How to Use
```bash
python ./scripts/crispr_offtarget_scan.py \
  --guides <guides> \
  --reference_fasta <reference_fasta> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `crispr_library_check.py`

### When to Use
- Audit a pooled CRISPR sgRNA library (TSV, CSV, or FASTA) prior to oligo pool synthesis or mageck count for duplicate IDs/spacers, invalid IUPAC bases, length uniformity, guides-per-gene coverage, non-targeting control fraction, Pol III TTTT terminators, cloning enzyme collisions, and GC outliers.

### How to Use
```bash
python ./scripts/crispr_library_check.py \
  --library <library> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

# Pitfalls & Troubleshooting

- Always verify cloning enzyme compatibility (`BsmBI`/`BbsI`) and poly-T Pol III terminators (`TTTT`) before ordering oligos.
- Local off-target scanning is bounded by the supplied reference FASTA; report genome-wide scope explicitly.
