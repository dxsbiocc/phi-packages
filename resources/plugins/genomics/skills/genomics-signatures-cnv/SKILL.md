---
name: genomics-signatures-cnv
description: >-
  Fetch and validate COSMIC v3.4/v3.3.1 SBS96 mutational signature matrices,
  extract 96-channel SBS catalogs and refit per-sample exposures via NNLS with
  cosine similarity diagnostics, quantify CBS/CNVkit Fraction Genome Altered
  (FGA) and recurrent chromosome gains/losses, and compute scarHRD (HRD-LOH,
  TAI, LST) and MSI biomarker stratification.
phi:
  environment: plugin:genomics
  tools: ./tools.yaml
  attachTo:
    - Genomics
---

# Role & Scope

Perform somatic mutational signature refitting (COSMIC SBS96 NNLS), copy-number Fraction Genome Altered (FGA) and recurrent chromosome alteration profiling, and genomic scar HRD (`HRD-LOH`/`TAI`/`LST`) + MSI biomarker stratification. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard signature, CNV, and HRD/MSI analyses directly from the plugin to avoid extra copy overhead. Whenever you need custom logic (custom signature subsets, custom arm-level CNV calls, custom HRD cutoffs) or standalone reproducible project scripts, copy the script + `../../lib/_common.R` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.R <skill_dir>/../../lib/_common.R <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `gen_fetch_signatures.R` | Download, validate (96 channels), and SHA-256-cache official COSMIC v3.4/v3.3.1 SBS96 matrices | [Usage](#gen_fetch_signaturesr) |
| `gen_signatures.R` | Extract SBS96 trinucleotide catalog & run `scipy.optimize.nnls` signature refitting (+ 6-class fallback) | [Usage](#gen_signaturesr) |
| `gen_cnv.R` | CBS/CNVkit `.seg` per-sample FGA, recurrent chromosome gain/loss frequencies & clinical group test | [Usage](#gen_cnvr) |
| `gen_hrd_msi.R` | scarHRD/Marquard (`HRD-LOH`, `TAI`, `LST`, `hrd_sum` vs 42) + MSIsensor/Mantis or MAF indel MSI strata | [Usage](#gen_hrd_msir) |

---

## `gen_fetch_signatures.R`

### When to Use
- When the user needs an official Sanger COSMIC v3.4 or v3.3.1 SBS96 reference signature matrix (`GRCh38`, `GRCh37`, or `mm10`) for `gen_signatures.R --ref_signatures`.
- Inform the user before downloading from Sanger COSMIC (`cancer.sanger.ac.uk` / `cog.sanger.ac.uk`), or pass `--source_url file:///...` for offline mirrors. Pass `--exclude_artifacts` to drop sequencing-artifact signatures (`SBS27`, `SBS43`, `SBS45`–`SBS60`, `SBS95`).

### How to Use
```bash
Rscript ./scripts/gen_fetch_signatures.R \
  --genome GRCh38 \
  --cosmic_version 3.4 \
  --exclude_artifacts \
  --output_dir results/ref_signatures
```
Verify `n_channels == 96`, `n_signatures`, `sha256`, and `output_path` in stdout JSON.

---

## `gen_signatures.R`

### When to Use
- Run on a MAF containing a trinucleotide `Context` column (or custom `--context_col`) to build the 96-channel SBS catalog and refit per-sample signature exposures via `scipy.optimize.nnls` against `--ref_signatures`.
- If `Context` is absent, the script cleanly falls back to 6-class Ti/Tv counts and emits an explicit gap warning — never fabricate SBS96 exposures.

### How to Use
```bash
Rscript ./scripts/gen_signatures.R \
  --maf results/cohort.maf \
  --ref_signatures results/ref_signatures/cosmic_v3.4_sbs96_GRCh38_no_artifacts.tsv \
  --min_snvs 20 \
  --output_dir results/signatures
```
Verify `mode`, `n_snvs_classified`, `refitting.n_samples_fitted`, and `refitting.median_cosine_similarity` in stdout JSON.

---

## `gen_cnv.R`

### When to Use
- Run on CBS or CNVkit copy-number segment files (`.seg`/`.tsv` with `Sample`, `Chromosome`, `Start`, `End`, `Segment_Mean`) to compute per-sample Fraction Genome Altered (`FGA`), recurrent chromosome gain/loss/amp/del frequencies, and optional clinical group tests (`Mann-Whitney U` or `Kruskal-Wallis`).

### How to Use
```bash
Rscript ./scripts/gen_cnv.R \
  --seg data/cnv.seg \
  --gain_threshold 0.2 --loss_threshold -0.2 \
  --amp_threshold 0.8 --del_threshold -0.8 \
  --clinical data/clinical.tsv --group_col response \
  --output_dir results/cnv
```
Verify `median_fga`, `top_altered_chromosomes`, `group_comparison`, and `cnv-fga-landscape.png` in stdout JSON.

---

## `gen_hrd_msi.R`

### When to Use
- Run on allele-specific autosomal CNV segments (`nMajor`/`nMinor` or `total_cn`/`minor_cn` from ASCAT, Sequenza, FACETS, or `nf-core/workflows/oncoanalyser` PURPLE `<group_id>/purple/<tumor_id>.purple.cnv.somatic.tsv` after mapping `copyNumber`/`minorAlleleCopyNumber` to `total_cn`/`minor_cn`) to compute scarHRD/Marquard `HRD-LOH`, `TAI`, `LST`, and `hrd_sum` (default clinical cutoff `42`) on `hg38` or `hg19`.
- Combine with `--msi_table` (MSIsensor-pro, Mantis, or PURPLE `<tumor_id>.purple.purity.tsv` `msIndelsPerMb` / `msStatus`) or `--maf` (indel/frameshift surrogate proxy) to stratify `HRD_pos_MSS`, `MSI_H`, and `HR_proficient_MSS`. Note: `nf-core/workflows/oncoanalyser` also runs Hartwig `CHORD` (HRD probability), `SIGS` (COSMIC signature fitting), and `ORANGE` directly on WGS/WTS data.

### How to Use
```bash
Rscript ./scripts/gen_hrd_msi.R \
  --segments data/ascat_segments.tsv \
  --msi_table data/msisensor.tsv \
  --genome hg38 --hrd_cutoff 42 --msi_pct_cutoff 3.5 \
  --output_dir results/hrd_msi
```
Verify `n_hrd_positive`, `hrd_sum_median`, `n_msi_high`, `stratum_counts`, and `warnings` in stdout JSON.

---

# Pitfalls & Troubleshooting

- **SBS96 NNLS overfitting & low-SNV instability**: Cosine similarity `< 0.80` indicates poor reconstruction or sparse counts; even with moderate cosine similarity, unconstrained NNLS against the full ~80-signature COSMIC catalog can cause "signature bleeding" (especially among flat signatures like SBS3/SBS5/SBS40), and samples with `< 50–100` SNVs suffer high sampling variance. Use `--exclude_artifacts`, prefer cancer-type-relevant signature subsets when interpreting low-weight (`< 5–10%`) exposures, and always report `median_cosine_similarity`.
- **Total-CN `.seg` passed to `gen_hrd_msi.R`**: Standard log2-ratio `.seg` files lack minor-allele copy numbers; use `gen_cnv.R` for FGA, and reserve `gen_hrd_msi.R --segments` for allele-specific segments (`nMajor`/`nMinor` or `total_cn`/`minor_cn`).
- **Genome build mismatch & scarHRD clinical cutoff caveats**: Centromere and chromosome-length coordinates differ between `hg38` and `hg19` — always match `--genome` to the CNV caller's build. The `hrd_sum >= 42` cutoff is calibrated primarily for Myriad myChoice CDx in ovarian/breast cancer; thresholds vary by tumor type, caller, and ploidy/WGD, and genomic scars are historical (they persist even after functional *BRCA1/2* reversion).
- **MAF-only MSI proxy**: When `--msi_table` is absent and only `--maf` is supplied, report `MSI-H_proxy`/`MSS_proxy` explicitly as a surrogate requiring orthogonal MSIsensor-pro/PCR/IHC confirmation.
