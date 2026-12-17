# Overleaf Git & Inline Editorial Directive Workflow

Load this reference when collaborating on a LaTeX manuscript synced with Overleaf via Git or editing `.tex` files with inline author directives.

## 1. Safe Overleaf Git Sync Protocol

1. **Pull Before Edit**: Always run `git pull --rebase` (or verify clean working tree) before editing `.tex` or `.bib` files to avoid merge conflicts on Overleaf's linear history.
2. **Never Edit Compiled Artifacts**: Edit only `.tex`, `.bib`, and figure source files; never commit `.aux`, `.bbl`, `.blg`, `.log`, `.out`, or `.fls` unless the repository explicitly tracks them.
3. **Preserve Citation & Cross-Reference Anchors**: Never alter `\cite{}`, `\citep{}`, `\citet{}`, `\label{}`, or `\ref{}` keys during prose edits; run `scripts/check_compiled_refs.py` (in `manuscript-review`) after editing to verify zero undefined keys or `[?]` warnings.
4. **Atomic Section Commits**: Commit one logical section or editorial pass at a time (`"polish: tighten Results 2.1 to 220 words"`), so co-authors can review diffs cleanly in Overleaf History.

## 2. Inline Bracket Directives (`[TODO: ...]`, `[CHECK: ...]`, `[CITE: ...]`)

When authors embed bracketed directives directly inside `.tex` or `.md` drafts:

| Directive | Agent Action |
| --- | --- |
| `[POLISH: <goal>]` / `[TIGHTEN: <=N words]` | Execute strictly within the annotated block in **Polish Mode**; never alter numbers or causal strength. |
| `[EXPAND: <point>]` | Draft only from verified workspace tables/figures/`research_ledger.json`; tag missing metrics `[TBD: ...]`. |
| `[CITE: <topic>]` | Keep placeholder intact unless verified via `lit_search` / `lit_verify_citations`; never invent BibTeX keys. |
| `[AUTHOR CHECK: <question>]` | Leave unresolved scientific ambiguities highlighted for the author instead of silently guessing. |

## 3. LaTeX Safety Guardrails

- Keep math mode (`$...$`), `\SI{}{}`, `\qty{}{}`, and custom macros intact.
- Escape bare `%`, `_`, `&`, `#` only in prose text, never inside `\url{}`, `\href{}`, or `\label{}`.
- Before submission, verify that no stray `[TBD`, `[CITE`, `[AUTHOR CHECK`, or `\textcolor{red}` review markers remain in the main `.tex` files.
