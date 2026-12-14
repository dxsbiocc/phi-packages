---
name: protein-design-workflow
description: >-
  End-to-end Chaperone-aligned decision playbook for computational protein
  design in Phi: mapping heavy GPU stages (RFD3, LigandMPNN, Boltz-2,
  AlphaFold 3) to local Nextflow wrappers and lightweight CPU input-prep,
  ipSAE, Biotite geometry/RASA, BLOSUM62 diversity selection, and
  developability audits to plugin tools (`pd_*`).
phi:
  attachTo:
    - ProteinDesign
---

# Protein Design Workflow Guide

This skill maps `RosettaCommons/chaperone`'s scientific design discipline onto Phi's split architecture: **heavy GPU compute runs in Nextflow wrappers; fast deterministic CPU validation and evaluation run locally in `protein-design` plugin tools (`pd_*`)**.

## Reference Guides

- [references/block-selection-guide.md](references/block-selection-guide.md) — Choosing backbone generators, MPNN variants (`protein_mpnn`, `ligand_mpnn`, `soluble_mpnn`), and structure prediction oracles (`boltz2` vs `alphafold3`).
- [references/campaign-scaling-guide.md](references/campaign-scaling-guide.md) — Moving from a 1–2 design smoke test to chunked pilots and production campaigns (`n_chunks`, `n_batches`, `output_mode: sequences`).

## Light Local Plugin vs Heavy Nextflow Wrapper Map

| Stage | Heavy Wrapper (GPU / HPC) | Local CPU Plugin Tool (`pd_*`) |
| --- | --- | --- |
| Input inspection & repair | — | `pd_inspect_structure`, `pd_prepare_structure`, `pd_validate_rfd3_spec` |
| Backbone generation | `local/modules/rfd3` | — |
| Sequence design (inverse folding) | `local/modules/ligandmpnn` | — |
| Structure prediction oracle | `local/modules/boltz2`, `local/modules/alphafold3` | — |
| Large-scale batch scoring & filtering | `local/modules/protein-metrics`, `local/modules/design-filter` | `pd_structure_metrics`, `pd_ipsae_score`, `pd_interface_audit` |
| Reusable subworkflows & full campaign | `local/subworkflows/seq-fold-eval`, `local/subworkflows/design-postprocess`, `local/workflows/protein-binder-design` | `pd_funnel_report` |
| Diversity selection & pre-wetlab gate | — | `pd_select_diverse`, `pd_developability_audit` |

## Chaperone-Aligned Scientific Guardrails

1. **Inspect & repair before GPU**: Run `pd_inspect_structure` and (if multi-ligand same-chain conflicts exist) `pd_prepare_structure --split_ligands true`, then validate with `pd_validate_rfd3_spec`.
2. **Smoke → Pilot → Scale**: Never launch 100+ designs without a passing 1–2 design smoke test (`n_chunks=1`, `n_batches=1`, `diffusion_batch_size=2`, `num_seq_per_pdb=2`). A zero-pass pilot branch may receive one diagnostic, never direct scaling.
3. **Hard gates vs ranking signals**: Separate hard biophysical thresholds (0 clashes, `ipSAE >= 0.6`, `CA RMSD <= 2.0 A`) from ranking signals, and treat missing metric values as failures.
4. **Sequence identity is design identity**: Track final candidates by canonical protein sequence fingerprint (`A:SEQ|B:SEQ`), deduplicate identical sequences, and enforce pairwise diversity via `pd_select_diverse` (BLOSUM62 NW + greedy MIS) before ordering DNA.
5. **Holo vs Apo**: Use apo predictions strictly as a fold-stability gate; always bundle **holo** structures for handoff/synthesis.
6. **Pre-wetlab developability gate**: Always run `pd_developability_audit` on final diverse candidates before gene synthesis.
