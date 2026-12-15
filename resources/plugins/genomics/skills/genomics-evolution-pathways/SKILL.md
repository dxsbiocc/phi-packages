---
name: genomics-evolution-pathways
description: >-
  Compute FoCR-compliant Tumor Mutational Burden (TMB) and CNV-aware MATH
  intratumor heterogeneity, test pairwise somatic co-occurrence/exclusivity and
  the 10 canonical Sanchez-Vega oncogenic signaling pathways plus cohort/clinical
  differential mutation testing, and estimate McGranahan/PyClone Cancer Cell
  Fraction (CCF) clonal vs subclonal architecture with Williams 1/f neutral tail
  testing.
phi:
  environment: plugin:genomics
  tools: ./tools.yaml
  attachTo:
    - Genomics
---

# Role & Scope

Quantify Tumor Mutational Burden (TMB), intratumor heterogeneity (MATH), somatic co-occurrence/exclusivity, canonical oncogenic signaling pathways (Sanchez-Vega et al., Cell 2018), cohort/clinical differential mutation frequencies, and Cancer Cell Fraction (CCF) clonal architecture. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard burden, pathway, and clonality analyses directly from the plugin to avoid extra copy overhead. Whenever you need custom logic (custom pathway gene sets, custom driver lists, custom subclonal VAF windows) or standalone reproducible project scripts, copy the script + `../../lib/_common.R` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.R <skill_dir>/../../lib/_common.R <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `gen_tmb_ith.R` | FoCR TMB (`mutations / capture_size_mb`), CNV-aware Mroz/Rocco `MATH` score & clinical group tests | [Usage](#gen_tmb_ithr) |
| `gen_interactions.R` | Pairwise Fisher co-occurrence/exclusivity (+ BH FDR), 10 Sanchez-Vega pathways & cohort/group diff | [Usage](#gen_interactionsr) |
| `gen_clonality.R` | Binomial multiplicity MLE & Clopper-Pearson 95% CI CCF, clonal/subclonal drivers & Williams $1/f$ tail | [Usage](#gen_clonalityr) |
| `gen_driver_dnds.R` | Empirical-Bayes Gamma-Poisson $dN/dS$ cancer driver gene LRT (`dNdScv`-style) & Oncogene/TSG classification | [Usage](#gen_driver_dndsr) |

---

## `gen_tmb_ith.R`

### When to Use
- Compute per-sample coding non-synonymous TMB (`mutations / capture_size_mb`) and MATH (`100 * MAD(VAF) / median(VAF)`) after confirming the assay's callable coding territory (`--capture_size_mb`).
- Always pass `--seg` when copy-number segments are available so variants inside CNV-altered regions (`|Segment_Mean| >= cnv_seg_cutoff`) are excluded from MATH VAF spread calculations.

### How to Use
```bash
Rscript ./scripts/gen_tmb_ith.R \
  --maf results/cohort.maf \
  --capture_size_mb 38.0 \
  --min_vaf 0.05 \
  --seg data/cnv.seg \
  --clinical data/clinical.tsv --group_col response \
  --output_dir results/tmb_ith
```
Verify `tmb_median`, `tmb_high_ge10_samples`, `math_median`, `cnv_filtered_for_math`, and `group_comparison` in stdout JSON.

---

## `gen_interactions.R`

### When to Use
- Identify statistically significant co-occurring or mutually exclusive driver pairs (2×2 Fisher's exact test + BH FDR), summarize altered sample fractions across the 10 canonical Sanchez-Vega oncogenic pathways, and optionally compare mutation prevalence between two clinical groups (`--clinical --group_col --case --control`) or two cohorts (`--compare_maf`).

### How to Use
```bash
Rscript ./scripts/gen_interactions.R \
  --maf results/cohort.maf \
  --clinical data/clinical.tsv \
  --group_col response --case responder --control nonresponder \
  --top_genes 20 --min_mut 3 --fdr 0.05 \
  --output_dir results/interactions
```
Verify `n_significant_pairs`, `pathways`, `cohort_comparison`, and rendered plots (`oncogenic-pathways.png`, `somatic-interactions.png`) in stdout JSON.

---

## `gen_clonality.R`

### When to Use
- Estimate per-variant Cancer Cell Fraction (`CCF`) with Binomial multiplicity MLE and exact Clopper-Pearson 95% CIs, separate clonal (`ccf_ci_high >= 0.95` or `ccf >= clonal_ccf_cutoff`) from subclonal driver mutations, and evaluate Williams et al. (2016) neutral subclonal tail linearity ($M(f) \propto 1/f$ over $0.12 \le \text{VAF} \le 0.24$).
- Pass `--purity_table` and `--segments` whenever measured purity/ploidy and copy-number tables exist.

### How to Use
```bash
Rscript ./scripts/gen_clonality.R \
  --maf results/cohort.maf \
  --purity_table data/purity.tsv \
  --segments data/cnv_segments.tsv \
  --clonal_ccf_cutoff 0.85 \
  --output_dir results/clonality
```
Verify `median_ccf`, `median_clonal_fraction`, `median_r2_neutral`, `samples`, and `ccf_clonal_architecture.png` in stdout JSON.

---

## `gen_driver_dnds.R`

### When to Use
- Discover positively selected cancer driver genes from cohort somatic MAFs using an Empirical-Bayes Gamma-Poisson $dN/dS$ likelihood-ratio test (`dNdScv`-style, Martincorena et al. *Cell* 2017) with separate missense ($\omega_{\text{mis}}$) and truncating ($\omega_{\text{tru}}$) selection tests and Oncogene-like vs TSG-like classification.
- Keep `Silent` mutations in the MAF and supply `--gene_lengths` whenever available.

### How to Use
```bash
Rscript ./scripts/gen_driver_dnds.R \
  --maf results/cohort.maf \
  --gene_lengths data/cds_lengths.tsv \
  --max_muts_per_gene_sample 3 \
  --min_muts 2 --fdr 0.05 \
  --output_dir results/driver_dnds
```
Verify `n_genes_tested`, `n_significant_drivers`, `n_oncogene_like`, `n_tsg_like`, `driver_dnds_results.tsv`, and `driver_dnds_volcano.png` in stdout JSON.

---

# Pitfalls & Troubleshooting

- **TMB territory, panel size & tumor-only germline inflation**: Never guess `capture_size_mb`; confirm the assay's callable coding BED/kit size. Small targeted panels (`< 0.5–1.0 Mb`) have high sampling variance and hotspot bias relative to WES, and tumor-only sequencing without matched normals or stringent population filtering inflates TMB with rare germline variants (disproportionately in non-European ancestries).
- **MATH purity & depth sensitivity**: Even with CNV exclusion (`--seg`), low tumor purity compresses subclonal VAFs below `min_vaf` and low depth increases binomial read-count variance, which can distort MATH independently of biological heterogeneity.
- **Co-occurrence ≠ biological epistasis & oncogenicity ≠ actionability**: Pairwise Fisher tests in `gen_interactions.R` can reflect TMB/hypermutator confounding (spurious co-occurrence) or histological/molecular subtype stratification (spurious exclusivity) rather than true epistasis; pathway hits reflect biological oncogenicity, not AMP/ASCO/CAP Tier I clinical actionability.
- **CCF identifiability & neutral-tail $1/f$ caveats**: When `--purity_table` or `--segments` is omitted, `gen_clonality.R` falls back to `default_purity` (`0.70`) and `default_cn` (`2`) — disclose this prominently. Single-sample bulk CCF has inherent purity/ploidy/multiplicity trade-offs, and a high Williams $R^2_{\text{neutral}}$ over $0.12 \le \text{VAF} \le 0.24$ requires high depth (typically WGS) and diploid purity assumptions and is necessary but not sufficient to prove strictly neutral evolution.
- **Small cohort power**: Pairwise interaction and differential mutation tests require adequate sample size (`n >= 2` per group minimum; larger cohorts needed for FDR-controlled power).
