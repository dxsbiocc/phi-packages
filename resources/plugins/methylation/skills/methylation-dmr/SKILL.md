---
name: methylation-dmr
description: >-
  Call Differentially Methylated Cytosines (DMCs) via confounder-adjusted
  empirical-Bayes moderated linear regression on logit M-values paired with
  exact biological delta-beta cutoffs, and aggregate spatially adjacent
  directional CpGs into Differentially Methylated Regions (DMRs) with Stouffer's
  Z combined p-values and BH FDR. Use after methylation-preprocess QC.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - Methylation
---

# Role & Scope

Perform differential DNA methylation modeling on QC-verified $\beta$-value or $M$-value matrices: Smyth empirical-Bayes moderated linear regression on logit $M$-values (with optional confounder covariates), exact biological $\Delta\beta = \bar{\beta}_{\text{case}} - \bar{\beta}_{\text{control}}$ effect-size filtering, and coordinate-aware Stouffer-Z DMR aggregation. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run `meth_dmr.py` directly from the plugin for standard case-vs-control or covariate-adjusted contrasts. If you need custom interaction terms, continuous-trait EWAS designs, or standalone project scripts, copy `scripts/meth_dmr.py` + `../../../lib/_common.py` into `<project>/scripts/`, adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `meth_dmr.py` | Moderated $M$-value DMC testing + $|\Delta\beta|$ filtering + coordinate-based Stouffer-Z DMR calling | [Usage](#meth_dmrpy) |

---

## `meth_dmr.py`

### When to Use
- Run after `meth_qc.py` with $\ge 2$ biological replicates per group (`--case` vs `--control`).
- Pass `--covariates` (e.g. `age sex batch purity`) whenever biological or technical confounders exist in `metadata`.
- Pass `--probe_coords` (`probe_id, chrom, pos` or 4-column BED) when input rows are Illumina `cg*` probe IDs rather than `chr:pos` coordinates so DMR merging can run.

### How to Use
```bash
python ./scripts/meth_dmr.py \
  --matrix results/merged/beta_matrix.tsv \
  --metadata data/samples.tsv \
  --group_col condition \
  --case Tumor --control Normal \
  --covariates age sex \
  --delta_beta 0.15 --fdr_cutoff 0.05 \
  --max_dist 500 --min_cpgs 3 \
  --output_dir results/dmr
```
Verify `prior_df_d0`, `dmc_summary`, `dmr_summary`, `dmc_results.tsv`, `dmr_regions.tsv`, and `meth-dmr.png` in stdout JSON.

---

# Pitfalls & Troubleshooting

- **Choosing `--delta_beta`**: Use `0.15–0.20` for tumor-vs-normal WGBS/EPIC contrasts, `0.10–0.15` for RRBS or cell-line perturbations, and `0.03–0.05` for subtle peripheral blood EWAS (always adjusting for age, sex, and cell composition).
- **Missing genomic coordinates**: If `meth_dmr.py` warns that DMR aggregation was skipped because CpG IDs are not `chr:pos`, supply `--probe_coords` and re-run.
- **Unadjusted confounders**: Age, sex, smoking, batch, and leukocyte/tumor purity drive strong global methylation shifts; always check whether PC1/PC2 in `meth_qc.py` tracks a covariate and include it via `--covariates`.
- **Stouffer-Z spatial correlation caveat**: Adjacent CpGs within 500 bp are positively co-methylated, so unadjusted Stouffer $p$-values can be anti-conservative relative to autocorrelation-corrected callers (`comb-p`, `DMRcate`); always pair `region_fdr` with `|mean_delta_beta| >= delta_beta` and `n_cpgs >= 3`.
