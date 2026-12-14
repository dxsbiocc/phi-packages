---
name: design-evaluation
description: >-
  Evaluate protein binder design campaign funnels (`pd_funnel_report`) and run
  pre-wetlab developability/expression audits (`pd_developability_audit`)
  checking pI buffer proximity, hydrophobic patches, UV280 extinction,
  unpaired cysteines, instability, and sequence liabilities.
phi:
  environment: phi:python@1
  tools: ./tools.yaml
  attachTo:
    - ProteinDesign
---

# Role & Scope

Evaluate protein binder design campaign funnels (`pd_funnel_report`) and run pre-wetlab developability/expression audits (`pd_developability_audit`) checking pI buffer proximity, hydrophobic patches, UV280 extinction, unpaired cysteines, instability, and sequence liabilities. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

## Reference Guides

- [references/metrics-and-thresholds.md](references/metrics-and-thresholds.md) — Target thresholds for RMSD, pLDDT, ipTM, PAE, clashes, and developability tiers

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `funnel_report.py` | Summarize DESIGN_FILTER campaign funnels (pass rates, metric quantiles, unique parent backbones, and top candidates) | [Usage](#funnel_reportpy) |
| `developability_audit.py` | Run pre-wetlab biophysical and chemical-liability audit (pI buffer clash, hydropathy, UV280, unpaired Cys, NG/DG/N-X-S/T) | [Usage](#developability_auditpy) |

---

## `funnel_report.py`

### When to Use
- Summarize a protein design campaign from DESIGN_FILTER outputs (`merged.tsv`, optional `filtered.tsv` and `summary.json`): reports total/passing/selected counts, pass rate, numeric quantiles (min, median, p90, max) for key metrics, unique parent backbone counts, and top ranked candidates.

### How to Use
```bash
python ./scripts/funnel_report.py \
  --merged_tsv <merged_tsv>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `developability_audit.py`

### When to Use
- Run a pure-stdlib pre-wetlab biophysical and chemical-liability audit on candidate protein sequences from a FASTA file or a DESIGN_FILTER table (`filtered.tsv` / `merged.tsv`), writing `developability_audit.tsv` and its `.phi-artifact.json` sidecar into `output_dir`.

### How to Use
```bash
python ./scripts/developability_audit.py \
  --sequences_input <sequences_input> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

# Pitfalls & Troubleshooting

- Run a small pilot campaign and inspect `funnel_report.py` failure modes before scaling GPU batches.
- Eliminate or redesign `high_risk` candidates flagged by `developability_audit.py` before ordering DNA synthesis.
