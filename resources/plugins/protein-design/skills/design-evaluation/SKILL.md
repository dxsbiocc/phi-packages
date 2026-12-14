---
name: design-evaluation
description: >-
  Chaperone-aligned local CPU evaluation for protein and small-molecule binder
  design campaigns: Biotite backbone clashes/SSE/pLDDT/Kabsch CA RMSD
  (`pd_structure_metrics`), AF3/RF3 PAE ipSAE scoring (`pd_ipsae_score`),
  Biotite PPI dSASA & ligand-pocket RASA audit (`pd_interface_audit`),
  BLOSUM62 Needleman-Wunsch diverse subset selection (`pd_select_diverse`),
  pre-wetlab developability audit (`pd_developability_audit`), and funnel
  diagnostics (`pd_funnel_report`).
phi:
  environment: plugin:protein-design
  tools: ./tools.yaml
  attachTo:
    - ProteinDesign
---

# Role & Scope

Run fast, deterministic, local-CPU structural, confidence, diversity, and developability evaluation on predicted/designed complexes and campaign tables. All core algorithms are ported from `RosettaCommons/chaperone` (`clash.py`, `secondary_structure.py`, `ipsae.py`, `utils/rasa.py`, `ligand_pocket.py`, `select_diverse.py`, `order-collection`) using Biotite, NumPy, SciPy, and Pandas. Full CLI flags live in [tools.yaml](tools.yaml).

**Light Plugin vs Heavy Wrapper boundary**:
- Local plugin tools (`pd_*`) run in seconds on a laptop/desktop (capped at 2,000 structures or 600 unique sequences for $O(N^2)$ BLOSUM62 alignment).
- Heavy GPU generation, inverse folding, complex structure prediction, and 10,000+ batch scoring belong in Nextflow wrappers (`local/modules/rfd3`, `local/modules/ligandmpnn`, `local/modules/boltz2`, `local/modules/alphafold3`, `local/modules/protein-metrics`, `local/modules/design-filter`).

**Workspace rule**: Run standard evaluations directly from the plugin. For custom scoring formulas or campaign-specific `score.py` gates, copy the script into `<project>/scripts/`, adapt it, and run the workspace copy. Never edit files inside the plugin directory.

## Reference Guides

- [references/metrics-and-thresholds.md](references/metrics-and-thresholds.md) — Target thresholds for ipSAE, RMSD, pLDDT, ipTM, PAE, clashes, ligand RASA, and developability tiers.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `structure_metrics.py` | Backbone cKDTree clashes, P-SEA SSE composition, pLDDT disorder fraction, and Kabsch CA RMSD | [Usage](#structure_metricspy) |
| `ipsae_score.py` | Chaperone/Dunbrack ipSAE interface score from AF3/RF3 `*_confidences.json` PAE matrices | [Usage](#ipsae_scorepy) |
| `interface_audit.py` | Biotite PPI dSASA/H-bonds/clashes/hotspots OR small-molecule ligand RASA & pocket enclosure | [Usage](#interface_auditpy) |
| `select_diverse.py` | BLOSUM62 Needleman-Wunsch pairwise identity + deterministic greedy MIS diversity selection | [Usage](#select_diversepy) |
| `developability_audit.py` | Pre-wetlab biophysical & chemical-liability audit (pI, 9-mer KD patch, UV280, unpaired Cys, NG/DG/N-X-S/T) | [Usage](#developability_auditpy) |
| `funnel_report.py` | Campaign funnel counts, pass rate, missing-value audit, metric quantiles, and top candidates | [Usage](#funnel_reportpy) |

---

## `structure_metrics.py`

### When to Use
- Fast pre-screen or post-fold geometry audit on generated backbones or predicted complexes (detects backbone clashes without false-positives on amino-acid ligands, measures helix/sheet/loop fractions, low-pLDDT disorder, and CA RMSD to reference design).

### How to Use
```bash
python ./scripts/structure_metrics.py \
  --structure results/folded_models/ \
  --reference results/rfd3/design_001.pdb \
  --chains B \
  --output_dir results/eval/structure_metrics
```

---

## `ipsae_score.py`

### When to Use
- Score binder-target interface confidence from AF3 or RF3 `*_confidences.json` PAE matrices using the Dunbrack/Chaperone ipSAE formulation (`pae_cutoff=10.0`). Preferred over raw ipTM for distinguishing true high-confidence interfaces from disordered tails.

### How to Use
```bash
python ./scripts/ipsae_score.py \
  --input results/af3_predictions/ \
  --binder_chain B \
  --target_chains A \
  --pae_cutoff 10.0 \
  --output_dir results/eval/ipsae
```

---

## `interface_audit.py`

### When to Use
- **PPI binder mode** (default): measure Biotite Shrake-Rupley `dSASA`, hydrophobic burial, inter-chain H-bonds, salt bridges, clashes, buried unsatisfied polars, hotspot recovery, and interface pLDDT.
- **Small-molecule ligand mode** (`--ligand_resnames LIG`): measure Chaperone ligand RASA, buried fraction, atom coverage, contact entropy, pocket shell residues, and protein-ligand clashes.

### How to Use
```bash
# PPI binder complex audit
python ./scripts/interface_audit.py \
  --structure results/folded_models/ \
  --binder_chains B --target_chains A --hotspots A45,A48,A52 \
  --output_dir results/eval/interface_ppi

# Small-molecule binder pocket RASA audit
python ./scripts/interface_audit.py \
  --structure results/holo_models/ \
  --ligand_resnames LIG \
  --output_dir results/eval/ligand_pocket
```

---

## `select_diverse.py`

### When to Use
- After hard-gate filtering, before ordering DNA synthesis: deduplicate identical protein sequences (Chaperone unique-sequence invariant) and select up to `target_count` diverse designs where no two exceed `max_identity` (exact BLOSUM62 Needleman-Wunsch).

### How to Use
```bash
python ./scripts/select_diverse.py \
  --input results/filter/filtered.tsv \
  --rank_by ipsae --rank_direction max \
  --max_identity 0.5 --target_count 48 \
  --output_dir results/eval/diverse
```

---

## `developability_audit.py`

### When to Use
- Final pre-wetlab gate before ordering gene synthesis: flag UV280-blind sequences, `|pI - buffer_ph| < 1.0` precipitation risks, 9-mer hydrophobic patches, unpaired cysteines, instability index `> 40`, and NG/DG/N-X-S/T chemical liabilities.

### How to Use
```bash
python ./scripts/developability_audit.py \
  --sequences_input results/eval/diverse/diverse_selected.fasta \
  --buffer_ph 7.4 \
  --output_dir results/eval/developability
```

---

## `funnel_report.py`

### When to Use
- After pilot or production `DESIGN_FILTER` runs to quantify pass rate, missing-value failures, metric quantiles, and unique parent backbone / sequence diversity before scaling.

### How to Use
```bash
python ./scripts/funnel_report.py \
  --merged_tsv results/filter/merged.tsv \
  --filtered_tsv results/filter/filtered.tsv \
  --summary_json results/filter/summary.json
```

---

# Pitfalls & Troubleshooting

- **Separate hard gates from ranking signals** (Chaperone rule): treat missing metric values as failures; never top up an undersized screened pool with unscreened generator coordinates.
- **Holo vs Apo**: Apo predictions verify fold stability as a gate, but always ship **holo** structures and metrics keyed by canonical protein sequence fingerprint (`A:SEQ|B:SEQ`).
- **Large pools**: `select_diverse.py` caps $O(N^2)$ BLOSUM62 alignment at `--max_pool 600` top-ranked unique sequences so local laptops stay fast.
