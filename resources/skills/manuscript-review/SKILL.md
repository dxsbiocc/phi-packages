---
name: manuscript-review
description: Conduct pre-submission manuscript readiness audits (mock peer review, journal selection, claim-to-citation & compiled LaTeX/BibTeX verification, reporting-guideline & FAIR data/code compliance), act as an invited external journal referee, and draft evidence-backed point-by-point peer-review rebuttals with commitment-to-manuscript consistency checks. Use for 模拟审稿, 投稿前预审, 受邀审稿, 选刊评估, 引用核查, BibTeX核验, 数据可用性声明, 代码开源声明, 审稿回复, 修回信, manuscript critique, external peer review, citation audit, FAIR compliance, and rebuttal letter. Not for deep statistical auditing (use statistical-review), drafting or polishing manuscript prose (use manuscript-writing), or reading external published papers (use literature-review).
license: MIT
metadata: {"version": "2.0.0", "category": "论文写作", "stage": "成稿发表", "license": "MIT"}
phi:
  environment: phi:python@1
---

# Manuscript Review, Refereeing, Citation/FAIR Audit & Peer-Review Rebuttal

Cover the full peer-review lifecycle with strict epistemic discipline: **pre-submission readiness & mock review**, **invited external refereeing**, **journal selection**, **citation & FAIR compliance**, and **post-decision point-by-point rebuttals**. *(Consolidates the former standalone `peer-review-response` skill into Mode C below.)*

## 1. Scope, Modes & Boundary

Select the active mode explicitly before starting:

- **Mode A — Pre-Submission Mock Review, Journal Fit & Compliance**: Two-stage blind Sprint Contract mock review (Handling Editor + Domain Reviewers), journal-tier fit & desk-reject triage, reporting/reagent/image integrity, offline `.tex`/`.bib`/`.aux`/`.log` + `citation_audit.json` reference checks, and FAIR data/code availability statements.
- **Mode B — External Journal Referee Mode**: Structured four-dimension peer-review report when the user is evaluating someone else's manuscript as an invited journal referee.
- **Mode C — Post-Decision Rebuttal & Resubmission**: Verbatim reviewer triage, 4-part point-by-point response letter, Resubmission Cover Letter, and Commitment-to-Manuscript Consistency Audit.
- **Not for (Handoff)**:
  - Deep statistical/methodological auditing -> `statistical-review` (flag obvious red flags inline if standalone).
  - Drafting, restructuring, polishing, or translating manuscript prose -> `manuscript-writing`.
  - Reading/synthesizing external published papers -> `literature-review`.
  - Converting a verified paper into slides -> `paper-to-slides`.

## 2. Epistemic Contract & Stop Gates

1. **Evidence-Grounded Critique Only**: Anchor every critique to an exact section, panel, table, or quote. Never visually eyeball p-values from plots; mark missing assumptions `[UNVERIFIABLE FROM TEXT — INSPECT CODE/RAW DATA]`.
2. **Pre-Commitment & Coverage Ledger Invariant**: Lock `fatal_triggers` and `eligible_dimensions` from study design before reading `Results`/`Discussion` (`references/sprint-contract-template.md`). Never silently convert `NOT_ASSESSED` dimensions into `PASS`, and never concede a `Major Comment` on re-review unless the rebuttal scores `>= 4/5` with verifiable new evidence.
3. **Partial-Draft Degradation Gate**: If only an Abstract or outline is supplied, **STOP full referee scoring** and degrade to **Desk-Triage Screening** (`[FULL MANUSCRIPT REQUIRED]`).
4. **Zero Memory-Based Citation Verification**: Never mark a DOI/PMID/claim `"Verified"` from memory alone. Consume `citation_audit.json` emitted by `lit_verify_citations` (when `literature-library` is active) and run `scripts/check_compiled_refs.py` for offline LaTeX/BibTeX consistency; otherwise run Structural Audit Mode only (`[UNVERIFIED — RETRIEVAL TOOL REQUIRED]`).
5. **Zero Fake Accessions & Human-Privacy Hard Stop**: Never invent real-looking accessions (`GSE######` must be `[ACCESSION TBD]`). Forbid open public deposition of identifiable human raw genomic reads (`FASTQ/BAM/VCF`) or PHI—route strictly to controlled repositories (`EGA`/`dbGaP`/`GSA-Human`).
6. **Zero Phantom Revisions (Rebuttal Mode)**: Never claim an experiment or re-analysis was completed unless verified in workspace files or user input; mark uncompleted items `[PENDING ACTION: ...]` and verify every claimed page/figure change against the latest revised manuscript.

## 3. Phi Runtime, Scripts & On-Demand References

- **Workspace Audit**: Inspect manuscript files, `.bib`/`.aux`/`.log`, `citation_audit.json`, `research_ledger.json`, figures, environment locks, and `*.phi-artifact.json` sidecars when present.
- **On-Demand Offline LaTeX/BibTeX Reference Checker**: When auditing a LaTeX project or `.bib` file, run `python scripts/check_compiled_refs.py <project_dir_or_file>` via `skill_run` (follows `\input`/`\include` and BibLaTeX cite variants; JSON stdout keys: `status` [`PASS`/`FAIL`], `undefined_in_bib`, `duplicate_bib_keys`, `unused_in_bib`, `log_undefined_citations`, `log_undefined_references`, `aux_unresolved`).
- **On-Demand Compliance & Mode References** (load ONLY the file(s) matching the active mode):
  - **Two-Stage Sprint Contract, Coverage Ledger & Anti-Sycophancy Gate** -> read [references/sprint-contract-template.md](references/sprint-contract-template.md).
  - **Citation Faithfulness, Retraction & BibTeX Audit** -> read [references/citation-audit.md](references/citation-audit.md).
  - **FAIR Repository Routing, Nature-Style Sections & Software Checklist** -> read [references/data-code-availability.md](references/data-code-availability.md).
  - **Invited External Journal Referee Mode (4-Dimension Checklist)** -> read [references/external-referee-mode.md](references/external-referee-mode.md).
  - **Journal Selection & Desk-Reject Risk Assessment** -> read [references/journal-selection.md](references/journal-selection.md).
  - **Peer-Review Rebuttal & Commitment-Consistency Playbook** -> read [references/rebuttal-playbook.md](references/rebuttal-playbook.md).

## 4. Core Workflows

### Mode A: Pre-Submission Mock Review & Compliance
1. **Blind Pre-Commitment & Guideline Match**: Confirm study type and target journal tier; lock `fatal_triggers` and `eligible_dimensions` (`references/sprint-contract-template.md`) and match reporting standards (`CONSORT 2025` / `STROBE` / `ARRIVE 2.0` / `TRIPOD+AI` / `STARD` / `PRISMA` / `STROBE-MR`) plus universal integrity checks (`SAGER`, STR/mycoplasma, RRIDs, uncropped WB full blots, scale bars, AI disclosure).
2. **Claim-to-Evidence, Causal Audit & Coverage Ledger**: Audit full text against locked triggers and the 6-level causal ladder (`L1`–`L6`), flagging blacklisted causal verbs (*drives, promotes, triggers, mediates, reverses, impairs*) backed only by observational (`L1–L3`) data; populate the `coverage_ledger` (`PASS` / `PARTIAL` / `FAIL` / `NOT_ASSESSED` / `N/A`) with explicit `Coverage Gaps`.
3. **Optional Modules**: Load `references/citation-audit.md`, `references/data-code-availability.md`, or `references/journal-selection.md` when requested or triggered.
4. **Prioritized Referee Report**: Put fatal flaws first. Every Major Comment (`M1`, `M2`, ...) states: `Location | Rejection Risk | Critique | Minimum Viable Fix`.

### Mode B: External Journal Referee Mode
Load [references/external-referee-mode.md](references/external-referee-mode.md), evaluate all 4 dimensions (Originality, Methodological/Statistical Rigor, Evidence-to-Claim Alignment, Reproducibility/Presentation), and output a constructive, evidence-anchored referee report.

### Mode C: Post-Decision Rebuttal & Commitment Audit
Load [references/rebuttal-playbook.md](references/rebuttal-playbook.md), decompose every reviewer comment into atomic items (`R1.1`, `R1.2`, ...), triage by feasibility, draft the 4-part point-by-point response + Resubmission Cover Letter, and run the **Commitment-to-Manuscript Consistency Audit** against the revised manuscript.

## 5. Output Contract

- **Mode A (Pre-Submission)**: (1) Handling Editor Summary & Verdict, (2) Pre-Committed Coverage Ledger & Reporting Checklist, (3) Major/Minor Comments + `[UNVERIFIABLE FROM TEXT]`, (4) Citation/FAIR/Journal Fit tables when invoked.
- **Mode B (External Referee)**: (1) Neutral Manuscript Summary, (2) Overall Assessment & Recommendation, (3) Numbered Major & Minor Concerns, (4) Optional Confidential Note to Editor.
- **Mode C (Rebuttal)**: (1) Revision Triage Table, (2) Resubmission Cover Letter, (3) Point-by-Point Response Letter (4-part anatomy), (4) Commitment-Consistency & Pending Anchor Manifest.
