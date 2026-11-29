Unified Literature provides a single federated read-only interface across ten public scholarly literature and entity services: PubMed, PubTator 3.0, Europe PMC, bioRxiv, medRxiv, Crossref, OpenAlex, Semantic Scholar, arXiv, Unpaywall, and OpenCitations.

### Capabilities

- Cross-search journal articles, reviews, and preprints with MeSH/field syntax, date filters, and explicit multi-source routing.
- Resolve publications across DOI, PMID, PMCID, arXiv ID, OpenAlex ID, Semantic Scholar ID, or raw citation strings.
- Inline Creative Commons / public-domain open-access JATS full-text sections (`abstract`, `methods`, `results`, `discussion`) from Europe PMC.
- Expand citation graphs (similar, citing, cited references) and fetch PubTator 3.0 gene/disease/chemical/variant entity annotations.

### Tools

| Tool | Description |
| --- | --- |
| `usage_terms` | Return upstream source coverage, rate limits, and license rules for the 10-source literature server. |
| `search_publications` | Search articles and preprints across PubMed, PubTator 3.0, Europe PMC, bioRxiv/medRxiv, Crossref, OpenAlex, Semantic Scholar, and arXiv. |
| `get_publication` | Resolve one paper by DOI/PMID/PMCID/arXiv/OpenAlex/S2 ID or citation fragment with crosswalks and license status. |
| `get_fulltext` | Retrieve open-access JATS full text or specific sections (`methods`, `results`) when licensing permits. |
| `related_publications` | Traverse similar, citing, or cited works from a seed publication. |
| `resolve_references` | Batch-resolve raw bibliography strings or mixed identifiers into structured records. |
| `get_entity_annotations` | Extract PubTator 3.0 BioCJSON gene, disease, chemical, variant, and species annotations. |

### Usage Notes

- No sign-in or API key is required. Hosted read-only by [Phi Packages](https://github.com/dxsbiocc/phi-packages).
- Full-text sections are only inlined when a Creative Commons or public-domain license is confirmed.
