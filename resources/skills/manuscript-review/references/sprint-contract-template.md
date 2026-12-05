# Two-Stage Blind Review Sprint Contract & Coverage Ledger

Use this protocol to lock non-negotiable review criteria **before** reading a manuscript's `Results` and `Discussion` (Phase 1), adjudicate the full manuscript against an explicit `coverage_ledger` without silent `PASS` inflation (Phase 2), and enforce an anti-sycophancy concession threshold during re-review or rebuttal audits (Phase 3).

## Phase 1: Blind Pre-Commitment (Before Reading Results/Discussion)

Read only the title, study-design statement, target journal tier, and `Methods` framing. Lock `fatal_triggers` and `eligible_dimensions` before inspecting outcome significance; never weaken a pre-committed trigger after reading positive results.

```yaml
sprint_contract:
  study_type: "<RCT | Cohort | Case-Control | Diagnostic | Mendelian-Randomization | Multi-Omics/scRNA | Clinical-Prediction>"
  target_journal_tier: "<Top-General | Top-Specialty | Standard-Peer-Reviewed>"
  locked_before_results: true
  fatal_triggers: []
  eligible_dimensions: []
```

### Default Fatal Triggers & Eligible Dimensions by Study Type

| Study Type | Fatal Trigger Commitments | Eligible Dimensions (100% Mapped to Coverage Ledger) |
| --- | --- | --- |
| **RCT** | Missing randomization/allocation concealment; unregistered primary outcome or unexplained endpoint switching; severe attrition with PP-only analysis lacking ITT | Randomization & allocation concealment, blinding, ITT vs PP, power/sample size, baseline balance & multiplicity, harms reporting (CONSORT) |
| **Cohort** | Unhandled immortal-time bias or reverse causality; untested or violated PH assumption in Cox models without time-varying/RMST correction; EPV < 10 without penalization | Cohort entry & follow-up origin, competing risks & attrition, confounding/DAG, PH check & EPV floor, sensitivity/E-value analysis (STROBE) |
| **Case-Control** | Controls not drawn from the same source population; unvalidated recall/ascertainment bias; matched design analyzed without conditional regression | Case definition & gold standard, control sampling frame, exposure blinding, matched analysis, confounder control (STROBE) |
| **Diagnostic** | Verification or incorporation bias; data-driven cutoff chosen and evaluated on the same cohort without external validation; two-gate case-control framed as consecutive recruitment | Consecutive/random spectrum (STARD), independent blinded reference standard, prespecified cutoff & external validation, sensitivity/specificity/AUC 95% CIs, indeterminate/missing handling |
| **Mendelian Randomization** | Weak instruments ($F < 10$) or uncorrected sample-overlap bias; significant horizontal pleiotropy (MR-Egger intercept $P < 0.05$ or MR-PRESSO outlier) ignored; missing Steiger directionality check | Three core IV assumptions, IV selection & LD clumping, $F$-stat & overlap, pleiotropy/heterogeneity suite (IVW/WM/Egger/MR-PRESSO), Steiger & leave-one-out (STROBE-MR) |
| **Multi-Omics / scRNA** | Cell-level pseudoreplication in between-group DE (treating cells as biological replicates); running DE directly on batch-corrected/integrated expression matrices (Harmony/CCA/ComBat values); < 2 biological donors per group claimed as population difference | Biological unit vs technical observation (pseudobulk/mixed model), raw counts for DE with batch as covariate, QC/doublet thresholds, marker annotation & integration entropy, FDR & orthogonal validation |
| **Clinical Prediction** | Data leakage (scaling, imputation, feature selection, or SMOTE prior to train/test split); discrimination-only reporting (AUC/C-index) without calibration (slope/Brier) or external/CV validation; EPV < 10 without shrinkage | Leakage-free pipeline isolation, Riley sample size/EPV, internal resampling & external validation, discrimination + calibration + DCA net benefit, missing-data imputation & TRIPOD+AI reporting |

## Phase 2: Full-Manuscript Adjudication & Coverage Ledger

Score every `eligible_dimension` strictly using one of five controlled statuses:

- `PASS`: Direct, verifiable evidence in the manuscript satisfies the criterion.
- `PARTIAL`: Partially met; minor reporting gap or repairable methodological flaw.
- `FAIL`: Clear methodological violation or triggered `fatal_trigger`.
- `NOT_ASSESSED`: Required information, raw data, code, or supplement is absent or unreadable.
- `N/A`: Truly inapplicable to the study design (requires a one-sentence justification).

### Non-Negotiable Ledger Invariants

1. **Zero Silent PASS Inflation**: Never convert `NOT_ASSESSED` into `PASS` or omit it from the summary.
2. **Explicit Coverage Gaps**: Always list every `NOT_ASSESSED` dimension under `Coverage Gaps` with the exact missing evidence needed. If a critical dimension is `NOT_ASSESSED`, cap the editorial verdict as conditional.
3. **Fatal Trigger Ceiling**: Any `FAIL` on a Phase 1 `fatal_trigger` caps the recommendation at `Major Revision` (or `Reject` if the flaw is structurally unfixable).

```markdown
### Coverage Ledger
| Dimension | Fatal Trigger? | Status | Evidence / Location | Action Required |
| --- | :---: | :---: | --- | --- |
| <Dimension> | Yes / No | PASS / PARTIAL / FAIL / NOT_ASSESSED / N/A | <Section / Table / Fig> | <Minimum Viable Fix> |

**Coverage Summary**: Assessed `X / Y` eligible dimensions (`PASS: a`, `PARTIAL: b`, `FAIL: c`, `NOT_ASSESSED: d`, `N/A: e`).
**Coverage Gaps (`NOT_ASSESSED`)**: <List all unassessed dimensions, or `None`>
```

## Phase 3: Re-Review & Anti-Sycophancy Concession Gate

During rebuttal or second-round review, score each author response from `1` to `5`:

- **1–2**: Evasive, text-only limitation, or verbal defense without new data/re-analysis -> keep `OPEN`.
- **3**: Partial edit that leaves the core statistical/design defect unresolved -> keep `OPEN`.
- **4**: Substantive new evidence (re-analysis, sensitivity check, external validation, code/artifact) synced into manuscript -> eligible to mark `CLOSED`.
- **5**: Complete, reproducible resolution verified across text, tables, and figures -> mark `CLOSED`.

**Concession Rule**: Close a `Major Comment` **only** when the rebuttal scores **$\ge 4$**. Softening wording (e.g., replacing causal verbs with associative wording) without fixing a triggered `fatal_trigger` (such as data leakage or pseudoreplication) scores at most `2` and must remain `OPEN`.
