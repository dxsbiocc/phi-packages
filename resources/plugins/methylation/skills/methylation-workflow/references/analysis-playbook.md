# DNA Methylation Playbook

## 1. Assay-Specific Threshold Starting Points & Caveats

| Modality | Recommended `min_cov` | Typical `delta_beta` | Notes |
| --- | --- | --- | --- |
| WGBS / EM-seq (tissue/cell line) | `10` (`5` for low-pass) | `0.15` – `0.20` | Merge into 500 bp DMRs (`min_cpgs=3`) |
| RRBS | `10` | `0.10` – `0.15` | Enriched in CpG islands & promoters |
| Illumina EPIC / 450K (tumor vs normal) | N/A (array $\beta$) | `0.15` – `0.20` | Supply `--probe_coords` for DMR calling |
| Peripheral blood EWAS | N/A (array $\beta$) | `0.03` – `0.05` | Always adjust `--covariates` for age, sex, and leukocyte composition |

- **WGBS / RRBS coverage depth**: Cytosines with $< 5\times$ read depth suffer discrete binomial noise ($\beta \in \{0, 0.5, 1.0\}$ at $2\times$); enforce `--min_cov >= 5` (`>= 10` preferred) in `meth_merge.py`.
- **Illumina 450K / EPIC array probe design caveats**: Before importing an array $\beta$-value matrix, ensure upstream preprocessing (`minfi` / `sesame`) has addressed Type I vs Type II probe chemistry bias (Noob/BMIQ), detection $p$-value filtering, **cross-reactive / multi-mapping probes**, **SNP-overlapping probes** (at the CpG or single-base extension site), and **sex-chromosome (chrX/chrY) probes** in mixed-sex cohorts.
- **Cell-type composition confounding**: Bulk blood and solid-tissue methylation are strongly confounded by leukocyte proportions and tumor purity. Pass known purity or externally deconvolved cell fractions (e.g., `Houseman` / `EpiDISH`) via `--covariates` in `meth_dmr.py`; otherwise apparent DMCs may reflect cell-composition shifts rather than cell-intrinsic epigenetic reprogramming.

## 2. Why $M$-values + $\Delta\beta$?

- $\beta = \frac{M}{M + U}$ is directly interpretable ($0.20 = 20\%$ methylation difference), while $M = \log_2\left(\frac{\beta}{1-\beta}\right)$ stabilizes variance near the $[0, 1]$ boundaries for Gaussian linear models and empirical-Bayes moderation (Du et al., *BMC Bioinformatics* 2010).
- `meth_dmr` clips $\beta \in [10^{-4}, 1 - 10^{-4}]$ before computing $M$-values, fits Smyth's empirical-Bayes moderated $t$-test (with multi-covariate design matrices when `--covariates` are passed), and requires BOTH `padj < fdr_cutoff` AND `|delta_beta| >= delta_beta` with concordant sign (`sign(delta_beta) == sign(log2fc)`) for confident DMCs. Note that `log2fc` is covariate-adjusted on the $M$-value scale, whereas `delta_beta` is the raw group-mean difference $\bar{\beta}_{\text{case}} - \bar{\beta}_{\text{control}}$.

## 3. Coordinate-Based DMR Aggregation & Spatial Dependence

- Adjacent CpGs within `max_dist` (default `500` bp) on the same chromosome that share the same direction of change (`sign(delta_beta) == sign(log2fc)`) and pass the seed filter (`pvalue < 0.05` and `|delta_beta| >= 0.5 * delta_beta`) are chained into candidate regions.
- Regions containing at least `min_cpgs` (default `3`) CpGs receive a regional combined significance via signed Stouffer's Z method and regional BH FDR, prioritizing spatially coherent epigenetic switches over noisy single-cytosine fluctuations.
- **Spatial autocorrelation caveat**: Standard Stouffer's Z assumes independent CpG $p$-values under the null, whereas adjacent CpGs within 500 bp exhibit positive spatial correlation (co-methylation). Unadjusted Stouffer $p$-values can therefore be anti-conservative compared to autocorrelation-adjusted DMR callers (`comb-p`, `DMRcate`, `DSS`); always pair `region_fdr` with the biological effect floor `|mean_delta_beta| >= delta_beta` and `n_cpgs >= 3`.

## 4. Genomic Context & CpG Island Interpretation

- **Strand-aware Promoter (`Promoter`, default `-2000` to `+500` bp around strand-specific TSS)**: CpG-island promoter hypermethylation ($\Delta\beta > 0$) classically silences transcription; hypomethylation ($\Delta\beta < 0$) marks promoter activation or oncogene derepression.
- **Gene Body (`GeneBody`)**: DNA methylation in transcribed exons/introns is deposited by DNMT3B via H3K36me3 and frequently correlates **positively** with expression and splicing fidelity.
- **Downstream (`Downstream`, up to `3000` bp past the 3' gene end) & Distal Intergenic (`Distal_Intergenic`)**: Global hypomethylation across `OpenSea` / intergenic domains is a hallmark of cancer genomic instability and aging, while focal `Distal_Intergenic` or `Shore` hypomethylation frequently marks active distal **enhancers**. Nearest-TSS assignment cannot reliably resolve long-range enhancer–promoter looping; overlay external ATAC-seq, H3K27ac, or Hi-C/enhancer BED annotations when interpreting distal DMRs.
- **CpG Island Context definitions** (UCSC / Illumina standard): `Island` (overlapping a CpG island), `Shore` ($0\text{–}2\text{ kb}$ flanking an island), `Shelf` ($2\text{–}4\text{ kb}$ flanking an island), and `OpenSea` ($> 4\text{ kb}$ from any island).
