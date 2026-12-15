---
name: immuno-clonotype-tracking
description: >-
  Track shared, expanded, and contracted TCR/BCR clonotypes across
  longitudinal timepoints or tissues with Morisita-Horn/Jaccard overlap and
  Fisher exact expansion tests.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - Immunoinformatics
---

# Role & Scope

Track shared, expanded, and contracted TCR/BCR clonotypes across longitudinal timepoints or tissues with Morisita-Horn/Jaccard overlap and Fisher exact expansion tests. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `imm_clonotype_tracking.py` | Compute Morisita-Horn/Jaccard CDR3+V overlap matrices, public clonotypes, and longitudinal Fisher expansion/contraction | [Usage](#imm_clonotype_trackingpy) |
| `imm_bcr_shm_lineage.py` | Quantify AIRR-seq BCR Somatic Hypermutation (SHM & R/S ratio), isotype class-switching, and germline-rooted MST clonal lineage trees | [Usage](#imm_bcr_shm_lineagepy) |
| `imm_tcrdist_cluster.py` | Compute Dash (2017) BLOSUM62 TCRdist meta-clonotype clusters, GLIPH2-style 3/4-mer motif enrichment, and 2D MDS embedding | [Usage](#imm_tcrdist_clusterpy) |
| `imm_tcr_motif_enrich.py` | Run GLIPH2-style target-vs-reference TCR CDR3 local & gapped motif enrichment (Fisher + BH FDR) with V-gene convergence | [Usage](#imm_tcr_motif_enrichpy) |

---

## `imm_clonotype_tracking.py`

### When to Use
- Compute pairwise Morisita-Horn and Jaccard CDR3AA+V overlap matrices, public/shared clonotypes and enriched 4-mer CDR3 motifs, plus two-sided Fisher's exact test + BH FDR calling significantly expanded vs contracted clonotypes between baseline and follow-up samples.

### How to Use
```bash
python ./scripts/imm_clonotype_tracking.py \
  --repertoire <repertoire> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `imm_tcr_motif_enrich.py`

### When to Use
- GLIPH2-style target-vs-reference TCR CDR3 core-loop motif enrichment (contiguous 3/4-mer and single-gap `X.XX`/`XX.X` motifs) with Fisher's exact test + BH FDR, hypergeometric V-gene convergence, and CDR3 length uniformity profiling.

### How to Use
```bash
python ./scripts/imm_tcr_motif_enrich.py \
  --target_repertoire <target_repertoire> \
  --reference_repertoire <reference_repertoire> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect `tcr_enriched_motifs.tsv`, `tcr_motif_members.tsv`, and `imm_tcr_motif_enrich.png`.

---

# Pitfalls & Troubleshooting

- **Clonotype identity definition**: Confirm whether tracking uses `CDR3aa + V` (recommended to prevent convergent V-gene collisions) vs `CDR3nt`, and keep the definition identical across all timepoints.
- **Sparse-count Fisher tests**: Longitudinal expansion/contraction Fisher exact tests require multiple-testing correction (`BH FDR < 0.05`) and minimum clone count thresholds to avoid calling sampling noise on singletons.
- **Morisita-Horn vs Jaccard sensitivity**: Morisita-Horn weights abundant clones heavily whereas Jaccard weights rare clones equally; report both to distinguish dominant-clone sharing from background repertoire overlap.
