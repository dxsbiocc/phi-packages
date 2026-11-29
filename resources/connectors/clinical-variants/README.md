Clinical Variants connects to NCBI ClinVar (E-utilities), gnomAD v4/v3/v2.1 GraphQL, and CIViC v2 GraphQL to resolve germline clinical classifications, population allele frequencies and pLI/LOEUF gene constraint metrics, and somatic oncology variant evidence.

### Capabilities

- Search ClinVar variant clinical significance records by gene, condition, or HGVS expression.
- Retrieve full ClinVar summary details including GRCh38/GRCh37 coordinates, review status stars, and submitted conditions.
- Query gnomAD population allele frequencies and exome/genome allele counts across ancestry groups plus gene constraint metrics (pLI, LOEUF, missense Z).
- Search CIViC somatic cancer variants and curated diagnostic/prognostic/therapeutic evidence items.

### Tools

| Tool | Description |
| --- | --- |
| `usage_terms` | Return usage terms and source attribution for ClinVar, gnomAD, and CIViC. |
| `clinvar_search_variants` | Search ClinVar records by gene symbol, disease trait, or variant identifier. |
| `clinvar_get_variant` | Retrieve detailed ClinVar clinical significance, conditions, and genomic locations by Variation ID. |
| `gnomad_get_variant` | Query gnomAD population allele frequencies and counts for a variant on GRCh38 or GRCh37. |
| `gnomad_get_gene_constraint` | Retrieve gnomAD pLI, LOEUF, and constraint scores for a gene symbol or Ensembl gene ID. |
| `civic_search_variants` | Search CIViC curated somatic cancer variants and molecular profiles. |
| `civic_search_evidence` | Search CIViC clinical evidence items by gene, variant, disease, or therapy. |

### Usage Notes

- No sign-in or API key is required. Hosted read-only by [Phi Packages](https://github.com/dxsbiocc/phi-packages).
- Clinical significance records support interpretation workflows such as `clinical-germline` and `genomics`, and should always be verified against current ACMG/AMP and AMP/ASCO/CAP guidelines.
