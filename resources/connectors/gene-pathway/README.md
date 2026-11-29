Gene & Pathway connects to the Ensembl REST API (gene metadata, Compara cross-species homology, and Variant Effect Predictor) and the Reactome Content Service to resolve gene models, cross-species orthologs, HGVS variant consequences, and curated biological pathways.

### Capabilities

- Resolve Ensembl gene coordinates, biotypes, canonical transcripts, and HGNC/NCBI cross-references.
- Retrieve cross-species orthologs and paralogs via Ensembl Compara (useful when mapping between human `hg38`, mouse `mm10`, and model organisms).
- Annotate HGVS variant expressions with Ensembl VEP consequence predictions.
- Search Reactome pathways, inspect pathway details/literature citations, and map UniProt proteins to curated pathways.

### Tools

| Tool | Description |
| --- | --- |
| `usage_terms` | Return usage terms and attribution for Ensembl REST and Reactome Content Service. |
| `ensembl_get_gene` | Look up Ensembl gene coordinates, biotype, canonical transcript, and descriptions. |
| `ensembl_get_homologs` | Retrieve cross-species orthologs and paralogs from Ensembl Compara. |
| `ensembl_vep_hgvs` | Predict transcript and protein consequences for an HGVS variant string via Ensembl VEP. |
| `reactome_search_pathways` | Search Reactome curated pathways by biological process, gene, or keyword. |
| `reactome_get_pathway` | Retrieve Reactome pathway hierarchy summary, species, and literature references. |
| `reactome_protein_pathways` | List Reactome pathways containing a given UniProt accession. |

### Usage Notes

- No sign-in or API key is required. Hosted read-only by [Phi Packages](https://github.com/dxsbiocc/phi-packages).
