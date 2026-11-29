Pharmacogenomics queries harmonized read-only Parquet snapshots of DepMap 24Q2, PRISM 19Q4 & Public 24Q2, GDSC 8.4, and Sanger Cell Model Passports to link cancer cell-line drug sensitivities with CRISPR gene dependencies, expression, copy number, and somatic mutations.

### Capabilities

- Resolve cell lines unambiguously across DepMap `ACH-*`, Sanger `SIDM*`, COSMIC, Cellosaurus `CVCL_*`, and model names.
- Retrieve Chronos CRISPR gene dependency profiles, log2(TPM+1) expression, copy number, and somatic mutations across lineages.
- Query single-agent and combination compound sensitivities across PRISM and GDSC without mixing incomparable metrics.
- Screen descriptive biomarker associations (Mann-Whitney / Spearman) between a compound response and a gene feature within or across tissues.

### Tools

| Tool | Description |
| --- | --- |
| `usage_terms` | Return usage terms, dataset releases, and citations for DepMap, PRISM, and GDSC tables. |
| `resolve_cell_line` | Resolve cell-line identifiers across DepMap, Sanger, COSMIC, and Cellosaurus aliases. |
| `gene_dependency` | Retrieve Chronos CRISPR gene-effect scores across cancer cell lines. |
| `compound_response` | Query single-agent or combination drug sensitivity profiles grouped by dataset and metric. |
| `list_tissues` | List available tissue lineages and mapped cell-line counts. |
| `list_response_metrics` | List drug-response datasets, metrics, counts, and effect-direction conventions. |
| `gene_expression` | Retrieve DepMap RNA expression (`log2(TPM+1)`) for a gene across cell lines. |
| `gene_copy_number` | Retrieve relative gene copy-number values across cell-line models. |
| `gene_mutations` | Retrieve somatic mutations and protein changes for a gene across sequenced models. |
| `biomarker_association` | Test compound response association against gene mutation status, expression, CN, or CRISPR dependency. |
| `model_summary` | Summarize all omics and drug-response coverage for a single cancer cell-line model. |

### Usage Notes

- No sign-in or API key is required. Hosted read-only by [Phi Packages](https://github.com/dxsbiocc/phi-packages).
- Pairs with the downstream `pharmacogenomics` plugin (`pgx_*`) and `drug-discovery` plugin (`chem_*`).
