---
name: cloning-verification
description: >-
  Align Sanger sequencing reads (FASTA/FASTQ/AB1 text exports) against the
  expected plasmid construct to detect point mutations, indels, frameshifts,
  and coverage gaps.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - MolecularCloning
---

# Role & Scope

Align Sanger sequencing reads (FASTA/FASTQ/AB1 text exports) against the expected plasmid construct to detect point mutations, indels, frameshifts, and coverage gaps. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `mc_sanger_verify.py` | Align Sanger reads/FASTA against expected construct reference to verify insert junctions, ORFs, and point/indel mutations | [Usage](#mc_sanger_verifypy) |
| `mc_crispr_edit_quant.py` | Quantify CRISPR amplicon editing outcomes (CRISPResso2-style NHEJ/HDR/frameshift profiling via exact affine-gap NW alignment) | [Usage](#mc_crispr_edit_quantpy) |

---

## `mc_sanger_verify.py`

### When to Use
- Verify assembled constructs or amplicons from binary ABIF .ab1 chromatograms, FASTQ, or FASTA Sanger reads using Mott Q-score trimming, strand auto-orientation with circular origin wrap-around alignment, SNV/indel/frameshift calling, and secondary fluorescence peak ratio deconvolution.

### How to Use
```bash
python ./scripts/mc_sanger_verify.py \
  --reference <reference> \
  --traces <traces> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

# Pitfalls & Troubleshooting

- **Trim low-quality ends before calling variants**: Sanger reads typically have poor base calls in the first 30–50 bp and beyond ~800 bp; verify mismatches occur in high-confidence central regions rather than terminal noise.
- **Full junction & ORF coverage**: Confirm bidirectional or overlapping Sanger coverage spans both cloning junctions and the entire coding sequence—uncovered gaps must be reported as unverified rather than assumed wild-type.
- **Frameshift vs synonymous variants**: Flag any 1–2 bp indel inside the coding frame (often from oligo synthesis errors at primer junctions) as a hard clone rejection, even if overall sequence identity exceeds 99%.

### Added Tool: `mc_digest_gel`

| Tool | Script | Purpose |
|---|---|---|
| `mc_digest_gel` | `./scripts/mc_digest_gel.py` | Analytical restriction digest, Dam/Dcm methylation overlap warnings, virtual agarose gel electrophoresis (`virtual_gel.png`), and automated diagnostic enzyme selection (`--compare_construct`) |
