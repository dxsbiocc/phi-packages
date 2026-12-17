# Biomedical Providers & Restricted Database Terms

Reference table for common environment variables used by Phi MCP servers and scripts, plus license URLs for restricted academic databases.

## Common Environment Variables

| Provider | Environment Variable | Purpose | Rate-Limit Impact |
| --- | --- | --- | --- |
| NCBI E-utilities (PubMed / PMC / Gene / ClinVar) | `NCBI_API_KEY` | Higher throughput on `eutils.ncbi.nlm.nih.gov` | 2.8 rps → 9 rps |
| Semantic Scholar | `S2_API_KEY` | Higher throughput on `api.semanticscholar.org` | 1 rps → 8 rps |
| Unpaywall / Europe PMC / Crossref Contact | `PHI_LITERATURE_EMAIL` | Polite-pool identification for OA & bibliographic metadata lookup | Enables Unpaywall & Crossref polite pool |
| OpenAlex | `OPENALEX_API_KEY` | Optional higher rate-limit access to OpenAlex API | Higher daily quota |
| COSMIC | `COSMIC_TOKEN` | Authenticated somatic mutation lookup | Required for full COSMIC access |
| AlphaGenome | `ALPHAGENOME_API_KEY` | Non-coding regulatory variant effect prediction | Required for AlphaGenome API |

## Restricted Third-Party Database & Publishing Data Terms

Store workspace acknowledgment timestamps at `.phi/licenses/<source>.txt` (one line ISO-8601 UTC timestamp + terms URL).

| Source Key | Database | License / Terms URL | Usage Note |
| --- | --- | --- | --- |
| `kegg` | KEGG (Kanehisa Laboratories) | https://www.kegg.jp/kegg/legal.html | Academic/non-commercial REST API use; commercial use requires a KEGG license. |
| `cosmic` | COSMIC (Wellcome Sanger Institute) | https://cancer.sanger.ac.uk/cosmic/license | Free for non-commercial academic research; commercial use requires a license. |
| `clinpgx` | ClinPGx / PharmGKB | https://www.pharmgkb.org/page/dataUsagePolicy | Attribution and non-redistribution terms apply. |
| `string` | STRING DB | https://string-db.org/cgi/access | CC BY 4.0 for academic/public data; cite STRING when publishing. |
| `crossref` | Crossref REST API | https://www.crossref.org/documentation/metadata-plus/ | Public metadata (no license restriction on factual metadata); identify via `mailto` polite pool. |
| `openalex` | OpenAlex | https://docs.openalex.org/ | CC0 bibliographic metadata; observe polite-pool rate limits. |
| `pubmed` | NCBI PubMed / PMC E-utilities | https://www.ncbi.nlm.nih.gov/home/about/policies/ | Public metadata; respect 3 rps (no key) / 10 rps (with `NCBI_API_KEY`); PMC full-text reuse follows each article's license. |
