# metagenomics (Metagenomics & Microbiome Analysis) · 2.0.0

**Four-skill downstream analysis architecture + knowledge layer** for three
microbiome routes running in `plugin:metagenomics` ( R 4.5 / Bioconductor 3.22 (`plugin:metagenomics`), unified shared library `lib/_common.R`, `mg_` tool prefix):

1. **Workflow Orchestrator** (`metagenomics-workflow`): input triage across raw
   FASTQ vs read-based reports vs assembly/MAG outputs vs 16S/ITS ASV tables,
   database/scale gates, and honest scope boundaries.
2. **Read-based Profiling** (`metagenomics-profiling`, 10 `mg_*` tools):
   Kraken2 / Bracken / MetaPhlAn / HUMAnN reports → abundance matrix →
   rarefaction curves → alpha/beta diversity (Bray-Curtis, PCoA, PERMANOVA,
   **PERMDISP**, and **per-covariate univariate PERMANOVA**) → differential
   abundance → **CLR+OLS covariate-adjusted multivariable testing
   (`mg_multivariable`)** → **Spearman co-occurrence networks** → **leak-free
   cross-validated biomarker classification (mRMR + L2 logistic regression)** →
   functional normalization/regrouping → composition barplots and clustered
   heatmaps.
3. **Assembly / MAG** (`metagenomics-mag`, 8 `mg_*` tools): QUAST statistics →
   CheckM/CheckM2 MIMAG quality tiers → bin filtering → joined MAG table
   (GTDB-Tk + CoverM reliability masking/normalization + dRep clusters) →
   Prokka/Prodigal/eggNOG gene/KO/COG summaries → **AMR, virulence, stress, and
   antiSMASH BGC trait summaries (`mg_mag_traits`)** → **KEGG/gapseq/SBML
   metabolic completeness (`mg_mag_metabolism`)** → GTDB Newick patristic tree
   distances.
4. **16S / ITS Amplicon** (`metagenomics-amplicon`, 1 `mg_*` tool + shared
   `metagenomics-profiling` tools): ASV count table + rooted phylogenetic tree
   exported from `nf-core/ampliseq` or QIIME 2/DADA2 → exact **Weighted and
   Unweighted UniFrac** beta diversity, PCoA, PERMANOVA, and PERMDISP.

Every heavy-computation step (QC, host depletion, classification, denoising,
assembly, binning, CheckM2, GTDB-Tk, dRep, CoverM, Prokka/eggNOG,
AMRFinderPlus/ABRicate/RGI/antiSMASH) runs through existing wrappers; the
plugin scripts perform deterministic downstream statistics and reporting.

## Components

| Component | Role |
| --- | --- |
| Agent `Metagenomics` | Route selection, wrapper/plugin division of work, database disk & download confirmation, threshold and red-line rules (`environment: plugin:metagenomics`) |
| Skill `metagenomics-workflow` | Orchestrator/router skill: input triage, stage routing, scope boundaries, pitfalls (no scripts) |
| Skill `metagenomics-profiling` (`mg_decontam`, `mg_hurdle_da` added in v2.0.0) | Read-based downstream: `tools.yaml` + 10 `mg_*` tools (`inspect`, `merge`, `rarefaction`, `diversity`, `differential`, `multivariable`, `function`, `plot`, `network`, `classify`) |
| Skill `metagenomics-mag` (`mg_mag_qc` added in v2.0.0) | Assembly/MAG downstream: `tools.yaml` + 8 `mg_*` tools (`assembly_stats`, `bin_qc`, `bin_filter`, `mag_table`, `mag_function`, `mag_tree`, `mag_traits`, `mag_metabolism`) |
| Skill `metagenomics-amplicon` | 16S/ITS amplicon downstream: `tools.yaml` + `mg_amplicon_unifrac` (Weighted & Unweighted UniFrac + PCoA/PERMANOVA/PERMDISP) |
| Shared Library `lib/_common.R` | Unified JSON emit/fail, table/matrix/metadata I/O, BH FDR, matplotlib setup, and `contract-1.0.0` artifact provenance descriptors |

## Tools

### Read-based (`metagenomics-profiling`, prefix `mg`)

| Tool | Purpose |
| --- | --- |
| `mg_inspect` | Identify report/table formats (Kraken2/Bracken/MetaPhlAn/MPA/HUMAnN/matrix/samplesheet, plus QUAST, CheckM, Prokka/Prodigal/eggNOG, and Newick trees) and list ready follow-up steps |
| `mg_merge` | Merge per-sample reports into a `taxa × sample` matrix at a chosen rank (Kraken2/Bracken counts; MetaPhlAn relative abundance; rank `T` = SGB strain level with `sgb_species` mapping) |
| `mg_rarefaction` | Seeded without-replacement rarefaction curves for integer count matrices (mean richness ± SD, group coloring, non-plateau flags) |
| `mg_diversity` | Alpha diversity (Observed/Chao1 for counts; Shannon/Simpson/InvSimpson), Bray-Curtis, PCoA, PERMANOVA, **PERMDISP**, and optional **`--covariates` per-covariate (univariate) distance-based PERMANOVA** |
| `mg_differential` | Two-group Mann-Whitney U (`log2FC` + effect size `r`) or multi-group Kruskal-Wallis + BH FDR and volcano plot on taxa or functional tables |
| `mg_function` | HUMAnN-style functional tables: column normalization (`relative`/`cpm`), regrouping via mapping TSV (e.g. UniRef90 → KO), and stratified/unstratified splitting |
| `mg_plot` | Stacked composition barplot (top N + Other, optional group means) and taxa heatmap (optional `log10` + hierarchical clustering) |
| `mg_network` | Pairwise Spearman co-occurrence network with prevalence filtering, BH FDR control, hub node ranking (`degree`, `weighted_degree`), and network plot |
| `mg_classify` | Leak-free stratified k-fold cross-validated binary classification (in-fold `log1p` + z-score scaling, in-fold `mRMR`/`mannwhitney` selection, L2 logistic regression) with pooled OOF AUROC, Youden sensitivity/specificity, feature weights, and ROC plot |
| `mg_multivariable` | Compositionally-aware CLR + OLS multivariable differential abundance with covariate adjustment (`exposure + covariates`), Student-t p-values, BH FDR, and volcano plot |

### Assembly / MAG (`metagenomics-mag`, prefix `mg`)

| Tool | Purpose |
| --- | --- |
| `mg_assembly_stats` | QUAST `report.tsv` → contigs, total length, N50/L50, GC% per assembly (`>=0 bp` rows) |
| `mg_bin_qc` | CheckM2/CheckM quality table → MIMAG completeness/contamination tiers (HQ >90/<5, MQ ≥50/<10) + scatter plot |
| `mg_bin_filter` | Copy passing bin FASTAs into a clean set + `manifest.tsv` (default MQ floor 50/10) |
| `mg_mag_table` | Left-join quality + GTDB-Tk summary (`d__`…`s__`) + CoverM abundance (low `covered_fraction` masking + optional genome-size-weighted relative abundance) + dRep clusters → `mag-table.tsv` + phylum barplot |
| `mg_mag_function` | Prokka / Prodigal / eggNOG outputs → per-bin gene counts, prediction-level MIMAG structural evidence (`5S/16S/23S` + `tRNA≥18`), `bin × KO` and `bin × COG` matrices + COG barplot |
| `mg_mag_traits` | Downstream aggregator for `amrfinderplus`, `abricate` (AMR/VFDB), `rgi` (CARD), and `antismash` JSON → `mag-traits-summary.tsv`, `bin × AMR class` and `bin × BGC type` matrices + overview barplot |
| `mg_mag_metabolism` | MAG metabolic module completeness (10 built-in core KEGG modules or custom `--module_map`, plus `gapseq` `*-Pathways.tbl`) and CarveMe/gapseq SBML GEM complexity summaries + completeness heatmap |
| `mg_mag_tree` | Pure-Python Newick parsing of GTDB `classify.tree` → pairwise patristic distance matrix and nearest GTDB reference per MAG |

### 16S / ITS Amplicon (`metagenomics-amplicon`, prefix `mg`)

| Tool | Purpose |
| --- | --- |
| `mg_amplicon_unifrac` | Exact Normalized Weighted UniFrac and Unweighted UniFrac distance matrices from an ASV count table and rooted Newick tree (strictly ID-aligned), plus PCoA, PERMANOVA, and PERMDISP |

## Boundaries

- Runs on `plugin:metagenomics` (R 4.5 / Bioconductor 3.22 via `environments/r.yaml` and `environments/environment.yml`); additional
  packages (`MaAsLin 3`, `ANCOM-BC2`), LEfSe cladograms (`lefse` + `graphlan`
  wrappers), Krona (`krona` wrapper), and phylogenetic tree rendering remain
  outside this environment.
- Keep MetaPhlAn `--unknown_estimation` flags and database versions identical
  across all samples in a cohort, and match 16S taxonomy classifiers to the
  actual sequenced hypervariable region (e.g. V3–V4 vs V4).
- `mg_mag_traits` and `mg_mag_metabolism` report sequence-homology predictions
  from upstream wrappers, not phenotypic antimicrobial resistance or active
  metabolite production.
