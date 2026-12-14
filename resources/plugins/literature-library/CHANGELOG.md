# Changelog

## 1.0.0

- Migrated to the plugin-root `lib/` + per-skill `tools.yaml` architecture.
- Moved shared library modules from `skills/manage-library/scripts/lib/` to `lib/`.
- Moved wiki compilation scripts (`wiki_pending.py`, `wiki_apply.py`, `wiki_lint.py`) and their `tools.yaml` declarations into `skills/compile-wiki/`.
- Extracted `manage-library` tool declarations (10 tools) into `skills/manage-library/tools.yaml` and removed inline `phi.scripts` from `SKILL.md`.
- Aligned `LiteratureLibrary.md`, `manage-library/SKILL.md`, and `compile-wiki/SKILL.md` on `lit_verify_citations` scope, routing, and grounding guardrails.

## 0.7.3 (2026-12-08)

- Redesign plugin `icon.svg` with a unified transparent-background style and visualization-plugin palette for light/dark mode consistency.

## 0.7.2 (2026-11-28)

- 同步 `LiteratureLibrary.md` 与 `manage-library/SKILL.md`，显式列出 `lit_wiki_pending`、`lit_wiki_apply`、`lit_wiki_lint` 等全量 12 个工具入口。

## 0.7.1 (2026-11-25)

- Added `output: ./schemas/tool-result.json` JSON Schema validation across all 12 script tools in `skills/manage-library`.

## 0.7.0

Restructured around tasks instead of scripts. **Tool names changed; there are no aliases.**

### Layout

- 21 skills -> 2: `manage-library` (all scripts and tools) and `compile-wiki` (workflow only).
- 27 script tools -> 12. Internal modules moved to `skills/manage-library/scripts/lib/`; no skill
  imports another skill's code.
- `LiteratureLibrary` agent shortened to a role and boundaries; workflows live in the skills.

### Tool mapping

| Before | Now |
|--|--|
| `lit_run_config` + `lit_search` + `lit_run_close` | `lit_search` (takes `query` and `sources`, creates the run) |
| `lit_ingest`, `lit_institutional` | `lit_import` (`access_origin` records how a file was obtained) |
| `lit_enrich`, `lit_review_queue`, `lit_versions`, `lit_db` merge, `lit_rebind_files` | `lit_curate` (`action`) |
| `lit_query`, `lit_wiki_query` | `lit_query` (wiki hits included) |
| `lit_export` (search_log only) | `lit_export` (`bibtex`, `ris`, `csl-json`, `csv`, `search_log`) |
| `lit_wiki_ingest`, `lit_wiki_compile_request/apply`, `lit_wiki_agent_status` | `lit_wiki_pending` + `lit_wiki_apply` (one batch of up to 25 papers) |
| `lit_wiki_init` | done by `lit_collection` and `lit_wiki_pending` |
| `lit_wiki_lint` | `lit_wiki_lint` |
| `lit_coverage`, `lit_concept_merge_*`, `lit_wiki_suggest_tree`, `lit_wiki_apply_tree` | see "Removed" |

### Added

- `lit_status`: one-call overview with `next_steps`.
- `lit_get`: full record of one paper, optional PDF text and wiki page.
- `lit_export` formats BibTeX, RIS, CSL-JSON, CSV with stable cite keys.
- `lit_import` accepts a folder; `lit_collection list` shows paper counts.
- `collection_id` may be omitted when the project has one collection.
- Wiki pages can be written from saved PDF text (`lit_wiki_pending with_fulltext`).

### Removed

- Coverage gates, `gold_set`, out-of-window controls, saturation criteria, scheduled dig mode.
- Institutional access scaffold, path-watch daemon, MCP client backend.
- Sources `pmc`, `doaj`, `datacite`, `zenodo`, `semantic_scholar`.
- Keyword-list extraction of methods, diseases and genes; offline `mock` and `heuristic` compile
  modes; the concept-merge request/apply pipeline; theme-tree suggest/apply (edit `index.md`).
- Entity pages: genes and proteins are now ordinary concepts. Existing `entities/` pages are still
  linted.

### Papers without an identifier

- A PDF with no DOI, PMID or arXiv id is identified by its content hash (`tmp:<sha256 prefix>`)
  instead of a random id, so re-importing it, or a renamed copy, no longer creates a second record
  or a review flag. A file already in the library resolves to its record even after that record
  was merged into a DOI.
- Chinese front matter: the title stops before the author, date and 摘要 heading, and the abstract
  is read from under 摘要.

### Compatibility

`library.sqlite` moves from schema v6 to v7: one added column, `publications.enriched_at`
(when metadata was last looked up, so papers with no registry abstract are not re-queried). Old
databases are migrated on open; nothing is removed. Old wiki vaults still lint;
`wiki/concepts/_contrib/` files are no longer read.
