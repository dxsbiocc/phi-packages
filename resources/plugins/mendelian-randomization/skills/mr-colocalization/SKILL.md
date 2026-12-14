---
name: mr-colocalization
description: >-
  Run Giambartolomei Bayesian colocalization (Wakefield ABF: PP.H0–PP.H4) at
  candidate cis/trans loci to distinguish a shared causal variant from LD
  confounding.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - MendelianRandomization
---

# Role & Scope

Run Giambartolomei Bayesian colocalization (Wakefield ABF: PP.H0–PP.H4) at candidate cis/trans loci to distinguish a shared causal variant from LD confounding. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `mr_coloc.py` | Run Wakefield ABF / Giambartolomei Bayesian colocalization (PP.H0–PP.H4) for shared causal variant testing | [Usage](#mr_colocpy) |

---

## `mr_coloc.py`

### When to Use
- Run exact single-causal-variant Bayesian colocalization (Wakefield 2009 ABF / Giambartolomei coloc.abf) across a shared genomic region between two GWAS/QTL summary tables: outputs posterior probabilities PP.H0-PP.H4, per-SNP conditional SNP.PP.H4, the 95% credible set, and a regional mirror plot.

### How to Use
```bash
python ./scripts/mr_coloc.py \
  --trait1 <trait1> \
  --trait2 <trait2> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

# Pitfalls & Troubleshooting

- **Single-causal-variant assumption**: Standard Wakefield ABF `coloc` assumes at most one causal variant per trait in the region; if regional signals clearly contain multiple independent peaks, flag the limitation and recommend SuSiE-coloc.
- **Interpreting `PP.H4` vs `PP.H3`**: Require `PP.H4 >= 0.80` for strong colocalization evidence; high `PP.H3` indicates LD hitchhiking between two distinct causal variants (which invalidates cis-MR causal claims), while high `PP.H1`/`PP.H2` reflects underpowered secondary GWAS.
- **Window symmetry & ancestry alignment**: Ensure both traits cover the same genomic window (typically ±250–500 kb around the lead SNP) on the same genome build (`GRCh37` vs `GRCh38`) and matched genetic ancestry.
