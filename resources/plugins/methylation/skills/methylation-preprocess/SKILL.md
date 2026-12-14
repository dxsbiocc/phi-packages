---
name: methylation-preprocess
description: >-
  Inspect Bismark .cov(.gz), MethylDackel .bedGraph(.gz), or CpG/probe beta and
  M-value matrices; merge per-sample cytosine coverage files into depth-filtered
  beta and coverage matrices; and run global bimodal beta-value and logit
  M-value PCA QC with sample outlier detection. Use before calling DMCs or DMRs.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - Methylation
---

# Role & Scope

Audit DNA methylation inputs, merge per-sample bisulfite/EM-seq coverage reports into depth-filtered $\beta$ and read-depth matrices, and perform global $\beta$-bimodality and logit $M$-value PCA quality control. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard diagnostic and merge steps directly from the plugin. Whenever you need custom sample-name parsing, custom coverage filtering, or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `meth_inspect.py` | Audit Bismark/MethylDackel coverage files or $\beta$/$M$-value matrices and metadata overlap | [Usage](#meth_inspectpy) |
| `meth_merge.py` | Merge per-sample coverage files into depth-filtered `beta_matrix.tsv` and `coverage_matrix.tsv` | [Usage](#meth_mergepy) |
| `meth_qc.py` | Global $\beta$ distribution, hypo/intermediate/hyper fractions, logit $M$-value PCA & outlier flags | [Usage](#meth_qcpy) |

---

## `meth_inspect.py`

### When to Use
- Always run first on unfamiliar coverage directories, single `.cov(.gz)`/`.bedGraph(.gz)` files, or CpG/probe methylation matrices to detect input format, coordinate anchoring (`chr:pos` vs `cg*`), value scale (`beta` vs `m_value`), coverage depth, and metadata sample alignment.

### How to Use
```bash
python ./scripts/meth_inspect.py \
  --input data/bismark_cov \
  --metadata data/samples.tsv \
  --group_col condition
```
Verify `input_kind`, `n_samples`, `coordinate_anchored_ids`, `value_summary`, and `metadata_overlap` in stdout JSON.

---

## `meth_merge.py`

### When to Use
- Run when starting from per-sample Bismark `.bismark.cov(.gz)` or MethylDackel `.bedGraph(.gz)` files to assemble a unified `chr:pos` $\times$ sample `beta_matrix.tsv` and `coverage_matrix.tsv`.
- Enforce `--min_cov >= 5` (`>= 10` preferred for WGBS/RRBS) and `--min_samples_frac 0.7` (or higher for balanced cohorts).

### How to Use
```bash
python ./scripts/meth_merge.py \
  --inputs data/bismark_cov \
  --min_cov 10 \
  --min_samples_frac 0.7 \
  --output_dir results/merged
```
Verify `n_cpgs_union`, `n_cpgs_retained`, `beta_matrix.tsv`, and `coverage_matrix.tsv` in stdout JSON.

---

## `meth_qc.py`

### When to Use
- Run on any $\beta$-value (or $M$-value) matrix before differential testing to inspect bimodal $\beta$ density profiles, per-sample hypo (`< 0.2`) / intermediate (`0.2–0.8`) / hyper (`> 0.8`) fractions, missingness, read depth (when `--coverage_matrix` is supplied), and logit $M$-value PCA outliers (`> 3.5 MAD`).

### How to Use
```bash
python ./scripts/meth_qc.py \
  --matrix results/merged/beta_matrix.tsv \
  --coverage_matrix results/merged/coverage_matrix.tsv \
  --metadata data/samples.tsv \
  --group_col condition \
  --output_dir results/qc
```
Inspect `outliers`, `pca_variance_explained_pct`, `sample_qc.tsv`, and `meth-qc.png`.

---

# Pitfalls & Troubleshooting

- **Low read depth (`min_cov < 5`)**: CpGs with $< 5\times$ coverage suffer severe discrete binomial noise; raise `--min_cov` or rely on multi-CpG DMR aggregation rather than single-CpG calls.
- **Percent-scale matrices (`0..100`)**: `read_methylation_matrix` automatically rescales `0..100` percentage matrices to `0..1` $\beta$-values, but verify `input_scale: "beta"` in `meth_qc.py` JSON output.
- **Illumina 450K/EPIC probe filtering**: Before downstream DMR calling, verify that cross-reactive probes, SNP-overlapping probes, and (in mixed-sex cohorts) sex-chromosome probes were filtered during upstream `minfi`/`sesame` preprocessing.
- **Unimodal or flat $\beta$ curves**: In mammalian tissues, a missing bimodal peak at `0` and `1` in `meth-qc.png` often indicates bisulfite conversion failure, sample swap, or severe degradation.
