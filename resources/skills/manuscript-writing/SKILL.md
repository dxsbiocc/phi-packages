---
name: manuscript-writing
description: Draft, restructure, polish, tighten to word limits, translate (Chinese-English), or format scientific manuscripts across all journal tiers (Nature, Science, Cell, clinical, bioinformatics/engineering, and general IMRaD) plus initial-submission cover letters. Enforces hourglass narrative structure, 6-level causal claim-evidence calibration, fact/number invariance in polish mode, terminology locks via research_ledger.json, and read-only .docx inspection. Use for 论文写作, 章节起草, 论证重构, 初投 Cover Letter, 论文润色, 学术翻译, 正文精简, 字数压缩, IMRaD drafting, academic polishing, and manuscript formatting. Not for removing AI prose tells only (use humanizer), mock peer review or reviewer rebuttals (use manuscript-review), deep statistical auditing (use statistical-review), or converting papers into slides (use paper-to-slides).
license: MIT
metadata: {"version": "2.0.0", "category": "论文写作", "stage": "成稿发表", "license": "MIT"}
phi:
  environment: phi:python@1
---

# Scientific Manuscript Writing, Polishing & Translation

Draft, restructure, polish, compress, translate, and format scientific manuscripts across any journal tier—strictly grounded in **verified author-provided evidence** with zero fabricated statistics or citations. *(Consolidates the former standalone `manuscript-polishing` skill into Mode B below.)*

## 1. Scope, Modes & Boundary

Select the active mode explicitly before editing so prose polishing never silently alters scientific arguments:

- **Mode A — Draft & Restructure**: Draft new IMRaD sections (Title, Abstract, Introduction, Results, Discussion, Methods, Data/Code Availability) from verified tables/figures/reports, rebuild argument flow, or write an Initial-Submission Cover Letter.
- **Mode B — Polish, Trim, Translate & Format**: Line-level academic polishing (`Light` / `Standard` / `Structural`), disciplined word-count compression (`Word-Count Trim`), CN <-> EN academic translation, and LaTeX/Markdown typography cleanup—strictly preserving facts, numbers, and causal strength.
- **Not for (Handoff)**:
  - Stripping AI prose tells only -> `humanizer`.
  - Pre-submission mock peer review, invited refereeing, citation/FAIR audit, or post-decision reviewer rebuttals -> `manuscript-review`.
  - Deep statistical auditing -> `statistical-review`.
  - Converting a verified paper into slides -> `paper-to-slides`.

## 2. Epistemic Contract & Stop Gates

1. **Zero Fabrication (Draft Mode)**: Every number, effect size, CI, exact `n`, `P/FDR`, software version, and citation must trace to a user-provided artifact. Tag missing facts `[TBD: <exact item>]` and unverified references `[CITE: <topic>]`.
2. **Contradiction & Gap Stop Gate (Draft Mode)**: Build a **Claim-to-Evidence Map** before drafting prose. If source tables/figures contradict draft claims OR >40% of core quantitative metrics are missing, **STOP at the Claim-to-Evidence Map** and list every conflict/`[TBD]` blocker first.
3. **Fact, Number & Causal Invariance (Polish Mode)**: Never alter any number, unit, `P/FDR`, CI, `n`, gene/protein symbol, or citation key (`\cite{}`, `\ref{}`, `[@key]`). Never upgrade *"associated with"* to *"drove"* for stylistic punch. If a source sentence is scientifically ambiguous, insert `[AUTHOR CHECK: <specific ambiguity>]` inline rather than guessing.
4. **Read-Only `.docx` Rule**: Never write back directly into `.docx` OOXML (risks corrupting Zotero/EndNote field codes and OMML equations). Inspect `.docx` files read-only via `scripts/docx_inspect.py`, then deliver edits as drop-in Markdown Redline / change tables.

## 3. Phi Runtime, Scripts & On-Demand References

- **Workspace Grounding & Terminology Lock**: Inspect `research_ledger.json` (`publishing.paper_type`, `publishing.terminology.locked` vs `proposed`), `*.phi-artifact.json` sidecars (`scientificContext`: `valueSemantics`, `sampleIds`, `donorBySample`), and `.bib` files when present. Never silently rename a term in `terminology.locked`.
- **On-Demand Read-Only `.docx` Inspector**: When the user provides a `.docx` manuscript, run `python scripts/docx_inspect.py <path.docx>` via `skill_run` (exit `0` on success, `1` on invalid/unsafe archive; JSON stdout keys: `summary.{paragraphs,words,headings,citation_field_codes,omml_equations,unresolved_markers}`, `headings`, `unresolved_markers`, `warnings` across body, headers, footers, footnotes, and endnotes).
- **On-Demand Branch References** (load ONLY the file(s) matching the task):
  - **5 Scientific Paper Types & Narrative Arcs** (`discovery` / `methods` / `resource` / `clinical` / `review`) -> read [references/paper-types.md](references/paper-types.md).
  - **Target Journal Tiers & Initial Cover Letter** -> read [references/journal-tiers.md](references/journal-tiers.md).
  - **Reporting Guidelines** (CONSORT, STROBE, ARRIVE 2.0, TRIPOD+AI, PRISMA, STROBE-MR) -> read [references/reporting-guidelines.md](references/reporting-guidelines.md).
  - **Overleaf Git & Inline Bracket Directives** -> read [references/overleaf-git-workflow.md](references/overleaf-git-workflow.md).
  - **CN <-> EN Academic Translation** -> read [references/zh-en-translation.md](references/zh-en-translation.md).
  - **LaTeX / Markdown / Biomedical Typography Cleanup** -> read [references/latex-typography.md](references/latex-typography.md).

## 4. Core Workflows

### Mode A: Draft & Restructure (Hourglass Architecture)
1. **Intake**: Confirm `paper_type`, target journal tier, study design, target section(s), and language (EN/ZH).
2. **Claim-to-Evidence Map**: Map `Subsection -> Core Claim -> Causal Level -> Supporting Artifact -> Exact Metrics -> Gaps/Conflicts`. Trigger Stop Gate if blocked.
3. **Drafting**:
   - **Title & Abstract**: Broad problem -> specific gap -> concrete advance -> quantitative finding -> significance.
   - **Introduction (Funnel)**: Known landscape -> unresolved gap -> why it matters -> *"Here, we show..."* preview.
   - **Results**: One testable claim per subsection; lead with finding, support with effect size + `95% CI` (or `SD/IQR`) + biological `n` + `P/FDR`, and cite exact figure panels.
   - **Discussion (Reverse Funnel)**: Conceptual advance (do not repeat Results) -> reconcile literature -> scope/implications -> candid limitations -> falsifiable next steps.
   - **Methods**: Reproducible protocol, exact software versions, statistical tests, multiple-testing corrections, and reporting-guideline items.
4. **Pre-Delivery Audit**: Verify causal-level verbs, biological vs technical `n`, terminology lock compliance, and compile a consolidated `[TBD]` / `[CITE]` manifest.

### Mode B: Polish, Trim & Translate

| Polish Level | Scope of Edits | What Stays Untouched |
| --- | --- | --- |
| **Light Copyedit** | Grammar, articles, prepositions, punctuation, tense consistency | Sentence order, paragraph structure, author voice |
| **Standard Academic** | Clarity, concision, active verbs, given-before-new cohesion | Paragraph logic, all data/citations, causal level |
| **Structural Flow** | Reordering sentences within paragraphs, sharpening topic sentences | Core scientific claims, evidence scope |
| **Word-Count Trim** | 15%–35% compression to hit journal limits (trim fluff, never metrics) | `n`, effect size, CI, `P/FDR`, key limitations |
| **Academic Translation** | Idiomatic CN <-> EN translation (`references/zh-en-translation.md`) | Exact values, citation keys, causal scope |

1. Confirm polish level, spelling variant (US/UK), and hard word limit (if any).
2. Lock all numbers, symbols, `terminology.locked` terms, and markup anchors (`\cite{}`, `\ref{}`, `[@key]`).
3. Run 3 passes: (1) Precision & Causal Lock, (2) Concision & Active Flow, (3) Tense & Format (Past for your Methods/Results; Present for established facts and figure references).
4. Diff all numbers, units, and citation keys against source; present revisions as clean drop-in text plus a concise Markdown Redline / change table when reviewing `.docx` or multi-paragraph edits.

## 5. Scientific Redlines

1. **6-Level Causal Ladder**:
   - L1 Descriptive (*observed, detected*), L2 Cross-sectional (*associates with, correlates with, is enriched in*), L3 Longitudinal/Predictive (*predicts, stratifies*), L4 Quasi-experimental/MR (*is consistent with a causal effect of*), L5 Interventional/RCT (*increases, reduces*), L6 Perturbation + Rescue (*is required for, mediates*).
   - **Hidden Causal Verb Blacklist** (forbidden for L1–L3): *drives, promotes, triggers, mediates, protects against, reverses, impairs, orchestrates*.
2. **Pseudoreplication Guard**: Never report cell/ROI counts as biological sample size; report both biological units (`n = 12 donors`) and technical observations.
3. **No AI Prose Tells**: Avoid *"In recent years..."*, *"plays a pivotal role"*, forced triads, and theatrical closers.

## 6. Output Contract

- **Draft Mode**: (1) Claim-to-Evidence Map table, (2) Drafted Section(s) matching project format, (3) Compliance & Epistemic Manifest (`[TBD]` / `[CITE]` / terminology updates).
- **Polish / Translate Mode**: (1) Drop-in Polished/Translated Text, (2) Word Count Check (`Before -> After`, if a limit was requested), (3) Markdown Redline / Editorial Change Log + any `[AUTHOR CHECK]` items.
