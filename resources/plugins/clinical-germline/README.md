# clinical-germline · 1.0.0

Downstream rare-disease germline variant interpretation and clinical pharmacogenomics plugin (`toolPrefix: germ`, agent `ClinicalGermline`) running on the unified `phi:base@1` Python 3.14 environment (`pandas`/`numpy`/`scipy`/`scikit-learn`/`matplotlib`).

All code in `plugin:clinical-germline` is 100% original MIT-licensed Python with zero non-commercial `InterVar` or `ANNOVAR` source code, implementing published ACMG/AMP 2015 (Richards et al.), Tavtigian et al. (2018/2020) Bayesian point-scale rules, ClinGen/Pejaver (2022) calibrated computational thresholds, ClinGen/ACMG (2020) Riggs dosage-sensitivity scoring, and CPIC diplotype-to-phenotype guidelines.


## Architecture (v1.0.0)

Organized into focused skills with shared helpers in `lib/` and declarative `tools.yaml` manifests:

- **`germline-workflow`** — Workflow orchestrator, methodological gates, and analysis playbook (`references/`).
- **`germline-preprocess`** — Filter germline VCF/variant tables by quality, genotype depth/VAF, population allele frequency (gnomAD), and inheritance mode (de novo, autosomal dominant, autosomal recessive, X-linked) prior to clinical interpretation (`tools.yaml`: `vcf_filter`).
- **`germline-interpretation`** — Score germline variants under ACMG/AMP 2015 + ClinGen SVI evidence criteria and rank candidate disease genes against patient HPO phenotype profiles (`tools.yaml`: `acmg_prioritize`, `phenotype_rank`).
- **`germline-structural-pgx`** — Integrate germline CNV/SV calls with SNV/indel candidates (including compound heterozygotes and ACMG/ClinGen dosage sensitivity) and call CPIC pharmacogenomic star alleles and metabolizer phenotypes (`tools.yaml`: `cnv_sv_integrate`, `pgx_star_allele`).

## Division of Work: Upstream `nf-core` Wrappers & Connectors vs. `germ_*` Tools

| Stage / Task | Upstream Wrapper / Connector | Deterministic Downstream Tool (`plugin:clinical-germline`) |
| --- | --- | --- |
| Clinical rare-disease family/singleton WGS/WES/mito pipeline (SNV/SV/STR/MT + ranking) | `nf-core/workflows/raredisease` | — |
| End-to-end germline WGS/WES alignment & calling | `nf-core/workflows/sarek` | — |
| Deep learning germline SNV/indel calling | `nf-core/modules/deepvariant-rundeepvariant` | — |
| Long-read / hybrid germline variant calling | `nf-core/modules/clair3` | — |
| Germline structural variant (SV) calling | `nf-core/modules/manta-germline` | — |
| Functional transcript annotation (CSQ / ANN) | `nf-core/modules/ensemblvep-vep`, `nf-core/modules/snpeff-snpeff` | — |
| Interactive HPO ontology lookup & semantic expansion | `ols4` MCP connector (EMBL-EBI OLS4) | — |
| Trio / singleton Mendelian inheritance & phasing filter | — | `germ_vcf_filter` |
| ACMG/AMP 2015 + Tavtigian Bayesian & SF v3.2 classification | — | `germ_acmg_prioritize` |
| IC-weighted HPO phenotype similarity & diagnostic ranking | — | `germ_phenotype_rank` |
| CPIC star-allele calling, Activity Scores & Level A dosing | — | `germ_pgx_star_allele` |
| ClinGen CNV/SV dosage scoring & SNV+DEL compound hits | — | `germ_cnv_sv_integrate` |
| Gene-level rare-variant collapsing & case-control burden testing | — | `germ_gene_burden` |

## Tools (`germ_*`)

- `germ_vcf_filter`: Parses single-sample or trio VCF/VCF.gz (`INFO/CSQ`, `INFO/ANN`, `FORMAT/GT:AD:DP:GQ`) or annotated TSV/CSV tables; applies depth/GQ and coding/splice gates; evaluates `de_novo`, `autosomal_recessive_hom`, `compound_heterozygous` (*in trans* vs `unphased_candidate_comp_het` in singletons), `autosomal_dominant`, and `x_linked` fits; outputs `filtered_germline_candidates.tsv`, `inheritance_gene_summary.tsv`, and `germline_inheritance_funnel.png`.
- `germ_acmg_prioritize`: Evaluates ACMG/AMP 2015 criteria (`PVS1`, `PS1`/`PS5_ClinVar`, `PS2`, `PM2_Supporting`, `PM3`, `PM4`, Pejaver-calibrated `PP3`, `BA1`, `BS1`, `BP4`, `BP7`) under the Tavtigian Bayesian point scale ($P_0 = 0.10$, $O_{\text{PVS}} = 350$), flags ACMG SF v3.2 actionable secondary findings, and outputs `acmg_classified_variants.tsv` and `acmg_evidence_summary.png`.
- `germ_phenotype_rank`: Computes Information-Content-weighted phenotypic similarity (`phenotype_sim` in `0..1`) between patient HPO terms/keywords (`HP:XXXXXXX` or English/Chinese symptoms) and a built-in ~60-gene rare-disease HPO map (or custom `genes_to_phenotype.txt`), integrating ACMG points and inheritance fit into an Exomiser-inspired `combined_diagnostic_score` (`0..100`).
- `germ_pgx_star_allele`: Calls/resolves star-allele diplotypes (`CYP2C19`, `CYP2D6`, `CYP2C9`, `VKORC1`, `SLCO1B1`, `DPYD`, `TPMT`, `NUDT15`, `UGT1A1`), CPIC Activity Scores, metabolizer/transporter phenotypes, and CPIC Level A clinical dosing recommendations (`contraindicated_or_avoid`, `dose_reduction_required`, `alternative_therapy`, `standard_dosing`).
- `germ_cnv_sv_integrate`: Scores germline CNV/SV calls (`DEL`, `DUP`, `INV`, `BND`) using ClinGen/ACMG 2020 Riggs dosage-sensitivity criteria and cross-references rare coding SNVs to detect *trans*-acting **SNV + exon-DEL** compound heterozygotes in recessive disease genes.
