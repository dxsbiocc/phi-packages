---
name: proteomics-enrichment-network
description: >-
  On-demand SHA-256-cached download of OmniPath enzyme-substrate KSEA tables and
  MSigDB GMT gene sets (hallmark, reactome, go_bp), offline detected-proteome
  hypergeometric ORA and deterministic pre-ranked GSEA, and protein co-abundance
  correlation network modules, weighted hub scoring, and clustered heatmaps.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - Proteomics
---

# Role & Scope

Interpret differential proteomics and PTM results biologically via on-demand knowledge-base fetching, detected-proteome pathway enrichment (ORA & pre-ranked GSEA), and co-abundance correlation module/hub discovery. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard enrichment and network steps directly from the plugin. Whenever you need custom gene-ID mapping, custom pathway filtering, or tailored network visualization, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `prot_fetch_db.py` | Download & SHA-256-cache OmniPath KSEA enzyme-substrate TSVs or MSigDB GMT gene sets | [Usage](#prot_fetch_dbpy) |
| `prot_enrichment.py` | Offline detected-proteome hypergeometric ORA and deterministic pre-ranked GSEA + NES plot | [Usage](#prot_enrichmentpy) |
| `prot_network.py` | Co-abundance correlation network (Spearman/Pearson), connected modules, hub scores & heatmap | [Usage](#prot_networkpy) |

---

## `prot_fetch_db.py`

### When to Use
- When the user does not already have a local kinase-substrate table for `prot_ptm.py` or a GMT gene-set file for `prot_enrichment.py`.
- Inform the user of the external endpoint (`omnipathdb.org` for `kinase_substrates`; `data.broadinstitute.org` for MSigDB `hallmark`/`reactome`/`go_bp`) and obtain consent before downloading, or pass `--source_url file:///...` for local offline caches.

### How to Use
```bash
python ./scripts/prot_fetch_db.py \
  --resource hallmark --species human \
  --output_dir results/db
```
Verify `output_path`, `format`, `n_groups`, `n_entries`, `sha256`, and `cached` in stdout JSON.

---

## `prot_enrichment.py`

### When to Use
- Input is the **full unfiltered** `de_results.tsv` from `prot_de.py` and a `.gmt` gene-set file matching the gene symbols in `de_table`.
- Strictly uses all quantified proteins in `de_table` as the ORA background universe (never a genome-wide default) and ranks all quantified proteins by `stat` (falling back to signed `-log10(pvalue)`) for deterministic pre-ranked GSEA.

### How to Use
```bash
python ./scripts/prot_enrichment.py \
  --de_table results/de/de_results.tsv \
  --gmt results/db/hallmark_human.gmt \
  --mode both --direction both --fdr 0.05 --log2fc 1.0 \
  --permutations 500 --output_dir results/enrichment
```
Verify `ora.universe_size`, `ora.foreground_size`, `ora.n_significant`, `gsea.n_ranked_proteins`, `gsea.n_significant`, and `enrichment-dotplot.png`.

---

## `prot_network.py`

### When to Use
- Input is a normalized log2 protein intensity matrix (`processed_matrix.tsv`) with at least 4 complete proteins and 4 samples, plus optional `--de_table` to prioritize regulated proteins over top-variance proteins.
- Computes pairwise Spearman (default) or Pearson correlations with BH FDR filtering, extracts connected modules, ranks hubs by weighted strength (`sum(|r|)`), and exports `coabundance_edges.tsv`, `protein_hubs.tsv`, and `coabundance-heatmap.png`.

### How to Use
```bash
python ./scripts/prot_network.py \
  --input results/qc/processed_matrix.tsv \
  --de_table results/de/de_results.tsv \
  --top_n 80 --method spearman --min_abs_corr 0.7 --fdr 0.05 \
  --output_dir results/network
```
Verify `n_proteins`, `n_edges`, `n_modules_ge2`, `top_hubs`, and `coabundance-heatmap.png`.

---

# Pitfalls & Troubleshooting

- **Filtered DE table passed to `prot_enrichment.py`**: Passing only significant proteins destroys both the detected-proteome ORA universe and the GSEA ranking. Always pass the full unfiltered `de_results.tsv`.
- **Accession vs gene symbol mismatch**: MSigDB GMTs use official gene symbols (`TP53`, `AKT1`), whereas some MaxQuant/DIA-NN tables use UniProt accessions (`P04637`). Confirm ID overlap before interpreting zero-hit enrichment results.
- **Co-abundance ≠ physical PPI**: Edges from `prot_network.py` reflect statistical co-variation across samples, not verified physical protein-protein binding.
