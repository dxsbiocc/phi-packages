---
name: research-provenance
description: "Manage multi-step scientific investigation state, falsifiable hypothesis tracking, end-to-end data-to-claim lineage, cross-literature and cross-modality contradiction matrices, and formal stopping criteria across Phi workflows. Maintains lightweight research_ledger.json and PROVENANCE.md artifacts mapping input SHA-256 hashes, tools, parameters, artifacts, and effect sizes to manuscript claims to prevent orphan numbers or silent goal-post shifting. Use for 研究溯源, 假说台账, 证据链审计, 矛盾调和, research provenance, hypothesis ledger, evidence lineage, and contradiction matrix. Not for initial study design (use study-design) or standalone paper critique (use literature-review)."
license: MIT
metadata: {"version": "1.2.0", "category": "科学分析", "license": "MIT"}
phi:
  environment: phi:python@1
  attachTo:
    - main
  toolPrefix: prov
  scripts:
    - name: verify_lineage
      description: >-
        Deterministically verify manuscript quantitative claims against project
        *.phi-artifact.json sidecars, research_ledger.json, and .tsv/.csv
        result tables. Flags ungrounded claims as [ORPHAN_NUMBER] and modified
        or missing upstream inputs (SHA-256 mismatch) as [STALE_LINEAGE].
      run: [python, ./scripts/verify_lineage.py]
      args:
        type: object
        additionalProperties: false
        required: [manuscript]
        properties:
          manuscript:
            type: string
            format: input-path
            description: Path to the Markdown/text manuscript or report to audit.
          project_root:
            type: string
            format: input-path
            description: Project root directory to scan for artifacts and tables (default manuscript parent).
          ledger:
            type: string
            format: input-path
            description: Optional explicit path to research_ledger.json.
          tolerance:
            type: number
            description: Matching tolerance for rounded numeric values (default 0.005).
      approval: read
      output: ./schemas/verify-lineage-result.json
      timeoutSeconds: 120
    - name: export_bundle
      description: >-
        Export a self-contained FAIR reproducibility archive and Material
        Passport (manifest.json with canonical passport_hash, checksums.sha256,
        environment_locks.json, replay.sh, EQUATOR reporting checklist, and
        CITATION.cff, plus optional .zip) for journal submission and fresh-session
        context reset.
      run: [python, ./scripts/export_bundle.py]
      args:
        type: object
        additionalProperties: false
        required: [project_root, output_dir]
        properties:
          project_root:
            type: string
            format: input-path
            description: Project root directory to aggregate artifacts and ledger from.
          output_dir:
            type: string
            format: project-path
            description: Destination directory for the reproducibility bundle.
          title:
            type: string
            description: Manuscript or study title.
          guideline:
            type: string
            enum: [STROBE, CONSORT, TRIPOD+AI, PRISMA, ARRIVE, STARD, STROBE-MR]
            description: EQUATOR reporting checklist template (default STROBE).
          zip:
            type: boolean
            description: Also package the exported bundle into a .zip archive.
      approval: write
      output: ./schemas/export-bundle-result.json
      timeoutSeconds: 180
---

# Scientific Investigation Provenance & Hypothesis Ledger

Maintain auditable, reproducible epistemic state across multi-step, multi-omics, and literature-integrated research campaigns—preventing orphan numbers, post-hoc goal-post shifting, and unresolved cross-study or cross-modality contradictions.

## 1. Scope & Boundary

- **Use for**:
  - **Hypothesis & Belief-Update Tracking**: Maintaining `H0` + competing `H1..Hk` hypotheses with pre-registered falsification thresholds, posterior statuses, and explicit evidence-update logs.
  - **End-to-End Data-to-Claim Lineage**: Linking every quantitative claim to its `input_sha256`, Phi tool/wrapper, exact parameters, generated artifact path, and `(effect_size, CI, P/FDR)`.
  - **Cross-Literature & Cross-Modality Contradiction Auditing**: Systematically adjudicating disagreements (e.g., RNA vs protein, *in vitro* vs patient cohort, Paper A vs Paper B) by power, batch/confounding, assay modality, and bias risk.
  - **Investigation Stopping Criteria**: Evaluating whether evidence has converged or requires targeted follow-up before moving to manuscript drafting.
- **Not for (Handoff)**:
  - Pre-data-collection experimental design or power calculation -> `study-design`.
  - Deep single-paper critical reading or systematic literature search -> `literature-review`.
  - Statistical assumption auditing of a single manuscript -> `statistical-review`.
  - Drafting final IMRaD prose -> `manuscript-writing`.

## 2. Epistemic Invariants (Hard Gates)

1. **Zero Orphan Numbers**: Any statistic (`FC`, `HR`, `OR`, `AUC`, `Z'`, `IC50`, `P/FDR`) promoted to a conclusion or manuscript claim MUST have a complete `lineage` entry (`input_sha256 -> tool_or_wrapper -> exact_parameters -> artifact_path -> effect_size_ci_p -> manuscript_claim_id`). Unlinked numbers are tagged `[ORPHAN CLAIM — UNVERIFIED]`.
2. **Pre-Registered Falsification & No Silent Edits**: Once a hypothesis (`H1..Hk`) is logged with a falsification threshold, never silently rewrite the threshold after seeing negative or messy results. Log an explicit `evidence_updates` entry and transition `status` honestly (`supported`, `refuted`, `inconclusive`, or `confounded`).
3. **Hash-Verified Freshness**: When upstream raw inputs or scripts change (`sha256` mismatch against `research_ledger.json`), flag all downstream claims derived from the old hash as `[STALE LINEAGE — RE-RUN REQUIRED]`.
4. **Explicit Contradiction Adjudication**: Never cherry-pick supportive evidence while ignoring discordant modalities or conflicting papers. Every known conflict must enter the Contradiction Matrix with an explicit adjudication verdict.

## 3. On-Demand Reference

- For the exact `research_ledger.json` schema template, `PROVENANCE.md` layout, and a worked multi-plugin example (`literature-library` + `single-cell` + `wetlab-assay` + `pharmacogenomics`) -> read [references/ledger-and-contradiction-schema.md](references/ledger-and-contradiction-schema.md).

## 4. Core Workflow

1. **Initialize or Load Ledger**: Create or inspect `research_ledger.json` and `PROVENANCE.md` in the investigation directory. Register `H0` (batch/artifact/reverse-causality null) plus `H1..Hk` with pre-registered falsification criteria and explicit stopping rules.
2. **Append Verified Lineage Records**: After each Phi tool/wrapper run (e.g., `sc_de_markers`, `bulk_deseq2`, `pgx_hts_qc`, `wa_qpcr_quant`, `wa_immunoassay_curve`, `lit_get`), record `input_sha256`, exact CLI/tool arguments, output artifact path (plus `.phi-artifact.json` sidecar if emitted), and observed `effect_size_ci_p`.
3. **Update Hypotheses & Reconcile Contradictions**: Update each hypothesis's posterior state with quantitative/qualitative evidence weights (`log_likelihood_ratio` or structured strength tier) and populate the Contradiction Matrix whenever two datasets, assays, or publications disagree.
4. **Evaluate Stopping Criteria Gate**: Before declaring an investigation complete or handing off to `manuscript-writing`, check the formal stopping rules:
   - **CONVERGE**: Primary `H` crosses pre-registered confirmation threshold across `>= 2` orthogonal lines/modalities, `H0` confounders are ruled out, all high-severity contradictions are adjudicated, and `0` orphan claims remain.
   - **CONTINUE / BRANCH**: Evidence is `inconclusive` or `confounded` with an actionable discriminating test remaining.
   - **STOP (FALSIFIED / UNDERPOWERED)**: Primary `H` meets falsification criteria or remaining experiments exceed feasible power/budget—report negative/inconclusive result cleanly.

## 5. Output Contract

Every `research-provenance` update or audit produces:
1. **`research_ledger.json`** (machine-readable ledger following the schema in `references/ledger-and-contradiction-schema.md`).
2. **`PROVENANCE.md`** (human-readable dashboard containing: Hypothesis Status Board, Data-to-Claim Lineage Table, Contradiction Matrix, and Stopping-Gate Verdict).
3. **Audit Alert List** (explicitly flagging any `[ORPHAN CLAIM]`, `[STALE LINEAGE]`, or `[UNRESOLVED CONTRADICTION]` blockers).
