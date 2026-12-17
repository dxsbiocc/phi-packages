---
name: manage-library
description: 'Build and maintain a project-level literature library: search PubMed, Europe PMC, OpenAlex,
  Crossref, arXiv and bioRxiv/medRxiv, import BibTeX, RIS, ID lists and PDF files, deduplicate, query
  saved papers, follow citations from a seed paper, and export BibTeX, RIS or CSL-JSON. Use for 找文献, 检索文献,
  文献库, 导入 bib/ris/PDF, 去重, 文献整理, 导出参考文献, 引文扩展, 综述素材. Not for omics analysis, citation fact-checking, or
  one-off lookups of a single paper (the PubMed connector does that).'
phi:
  environment: phi:python@1
  tools: ./tools.yaml
  attachTo:
  - LiteratureLibrary
---

# Manage Library

A project keeps one `library.sqlite` and any number of **collections** (topics). Each
collection has its own search history and a wiki vault. SQLite is the source of truth for
which papers exist and who they are; the wiki is the readable layer on top (see
`skill://compile-wiki`).

Tools are `lit_*` (declared in `tools.yaml`). Search outside the library with `lit_search`;
search inside it with `lit_query`. They are not interchangeable.

## Tools

| Tool | Role |
|---|---|
| `lit_status` | Read-only overview of counts, review queue, missing abstracts/files, pending wiki pages, and `next_steps` |
| `lit_collection` | Create a topic collection (initializing `library.sqlite` and wiki vault) or list existing collections |
| `lit_search` | Query 1-4 external open sources (PubMed, Europe PMC, OpenAlex, Crossref, arXiv, bioRxiv, medRxiv) and ingest with deduplication |
| `lit_import` | Import `.bib`, `.ris`, DOI/PMID lists, `.jsonl` hits, or PDFs/folders with content-hash tracking and metadata enrichment |
| `lit_expand` | Expand citations, references, or similar works from a seed paper with preview before `confirm_write` |
| `lit_query` | Search papers and wiki pages already saved in the local library |
| `lit_get` | Inspect one saved paper in full (with optional `with_fulltext` PDF excerpt) |
| `lit_export` | Export a collection or selection to `bibtex`, `ris`, `csl-json`, or `csv` |
| `lit_curate` | Maintain library integrity: review `queue`, `enrich` ID-only records, link preprint/published `versions`, `merge_ids`, and `rebind` moved files |
| `lit_verify_citations` | Read-only audit of `.bib` or manuscript references against local library and PubMed/Crossref/OpenAlex/arXiv (`citation_audit.json`) |

## Start

Call `lit_status` when you begin or return to a project. Its `next_steps` say what is
waiting. If the project has no library, create a collection first (`lit_collection`
with `action=create`). With a single collection you can leave `collection_id` out
everywhere.

## Workflows

**Find papers on a topic.** `lit_search` with the query and 1-3 sources. Biomedical topics:
`pubmed,europepmc`; add `openalex` for breadth, `biorxiv` or `arxiv` for preprints. Read
`per_source` in the result: a source with `ok: false` failed and the others still ran. Report
inserted / merged / needs_review counts. Details and query tips: `references/search.md`.

**Save papers you already have.** `lit_import` with a file or folder. A DOI/PMID list works
and gets its metadata filled automatically. PDFs are matched to papers by the DOI or PMID in
their text or name. Formats and rules: `references/import-export.md`.

**Grow from a key paper.** `lit_expand` with `seed_id` and `relation` (`similar`, `citations`,
`references`). Show the preview to the user, then repeat with `confirm_write` for the ones
worth keeping. For a second round, use one of the new hits as the next seed.

**Read what is saved.** `lit_query` to find, `lit_get` to read one paper in full (add
`with_fulltext` when a PDF is saved and the abstract is not enough).

**Cite or hand off.** `lit_export` with `bibtex`, `ris`, `csl-json` or `csv`.

**Verify citations.** `lit_verify_citations` cross-checks a `.bib` or manuscript against local
SQLite cache, `library.sqlite`, and PubMed/Crossref/OpenAlex/arXiv, emitting a read-only
`citation_audit.json` (`VERIFIED`, `DOI_MISMATCH`, `PREPRINT_UPGRADED`, `UNVERIFIED`,
`FABRICATED`) without modifying input files.

**Clean up.** `lit_curate`: `queue` shows what needs a human decision, `enrich` fills ID-only
papers, `versions` links preprints to their published versions, `merge_ids` and `rebind` repair
identity and moved files. Rules: `references/identity.md`.

**Write the wiki.** Switch to `skill://compile-wiki` (`lit_wiki_pending`, `lit_wiki_apply`, `lit_wiki_lint`).

## Rules

- Never invent identifiers, titles or abstracts. If something is missing, say so and use
  `lit_curate` with `action=enrich`.
- A paper marked `needs_review` has an uncertain identity. Do not merge, cite or summarise it
  as settled until the user decides.
- `lit_search` reaches the network. Keep to the sources the user needs and the default limit
  unless asked for more.
- Only import files the user is entitled to hold. `access_origin` records where a file came
  from; nothing here fetches paywalled text or handles credentials.
- Report absolute paths of files you created and the counts the tools returned.

## Pitfalls & Troubleshooting

- **Confusing external search with local lookup**: `lit_search` queries remote APIs and mutates the library; use `lit_query` when searching papers already saved locally.
- **Silently merging `needs_review` records**: Fuzzy title/author matches without a shared canonical identifier (DOI/PMID/PMCID/arXiv) are queued for human confirmation to prevent collapsing distinct papers or corrigenda into one record.
- **Treating `PREPRINT_UPGRADED` or `UNVERIFIED` as `FABRICATED`**: `lit_verify_citations` distinguishes upgraded preprints, network-unreachable or non-indexed items (`UNVERIFIED`), and mismatched DOIs (`DOI_MISMATCH`) from fabricated citations; always inspect `citation_audit.json` before discarding a reference.

## Boundaries

This library finds, stores, deduplicates, searches, exports, audits bibliographic metadata (`lit_verify_citations`), and compiles papers into a wiki. It does not perform scientific claim fact-checking, evidence grading, or omics analysis. Other sources such as Google Scholar or commercial literature gateways are not used.

Files live under the project: `library.sqlite`, `collections/<id>/runs/`,
`collections/<id>/wiki-vault/`, `exports/`. See `references/layout.md`.
