# proteomics

Downstream quantitative MS-based proteomics and PTM/phosphoproteomics plugin
(`toolPrefix: prot`, lightweight Python stack bound to `phi:base@1`).

## Architecture (4 Skills + Shared `lib/_common.py`)

```text
proteomics/
├── phi-package.yaml
├── agents/Proteomics.md
├── environments/{pyproject.toml,uv.lock}
├── lib/_common.py
└── skills/
    ├── proteomics-workflow/              # Orchestrator: input triage, gates, playbook
    ├── proteomics-preprocess/            # prot_inspect, prot_rollup, prot_qc_impute
    ├── proteomics-de-ptm/                # prot_de, prot_ptm
    └── proteomics-enrichment-network/    # prot_fetch_db, prot_enrichment, prot_network
```

## Scope & Division of Work

- **Upstream (out of scope here)**: raw `.raw` / `.d` / `.wiff` / `.mzML` spectrum
  searching, peptide FDR scoring, PTM site localization, and quantification
  (DIA-NN, MaxQuant, FragPipe, Spectronaut, or `nf-core/quantms` wrappers).
- **`proteomics-preprocess`**:
  - `prot_inspect` — auto-detect MaxQuant / DIA-NN / FragPipe / generic protein
    tables, contaminant/reverse rows, scale (`raw_intensity` vs `log2`),
    per-sample missingness, sample alignment, replicate counts, and
    batch-condition collinearity.
  - `prot_rollup` — aggregate peptide/precursor intensity tables (DIA-NN
    `pr_matrix`, MaxQuant `peptides.txt`, FragPipe `combined_peptide`, generic)
    to log2 protein abundances (`rrollup`, `top3`, `median`, `sum`) with
    `unique_only` or Occam's `razor` shared-peptide assignment.
  - `prot_qc_impute` — contaminant/decoy filtering, log2 transformation,
    group-aware valid-value filtering, median/quantile normalization,
    Perseus-style left-censored MinProb (MNAR) or kNN (MAR) imputation,
    optional parametric Empirical Bayes ComBat or per-batch centering, and
    missingness / boxplot / PCA QC plots.
- **`proteomics-de-ptm`**:
  - `prot_de` — Smyth empirical-Bayes moderated t-test / moderated linear model
    (supporting `--covariates` and `--paired_col`), Welch t-test, or
    Mann-Whitney U with BH FDR, volcano, and MA plots.
  - `prot_ptm` — PTM/phosphosite differential analysis (+ covariates/paired)
    with optional total-protein abundance normalization (`site_log2 - protein_log2`)
    and Kinase-Substrate Enrichment Analysis (KSEA).
- **`proteomics-enrichment-network`**:
  - `prot_fetch_db` — download & SHA-256-cache OmniPath enzyme-substrate KSEA
    tables (`kinase_substrates`) or MSigDB GMT gene sets (`hallmark`,
    `reactome`, `go_bp`) into the project directory.
  - `prot_enrichment` — offline hypergeometric ORA strictly against the
    detected-proteome universe and deterministic pre-ranked GSEA against GMT
    gene sets.
  - `prot_network` — protein co-abundance correlation network (Spearman /
    Pearson), connected module detection, weighted hub scoring, and clustered
    correlation heatmap.
