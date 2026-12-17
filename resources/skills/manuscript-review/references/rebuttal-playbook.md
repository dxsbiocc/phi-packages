# Peer-Review Rebuttal & Commitment-Consistency Playbook

Load this reference when running `manuscript-review` in **Rebuttal Mode** (answering received journal reviewer reports, drafting a Resubmission Cover Letter, or auditing commitment-to-manuscript consistency before resubmission).

## 1. Hard Epistemic Gates

1. **Zero Phantom Revisions**: Never claim *"We performed the new analysis/experiment and found `P = 0.01`"* unless those results exist in verified user files or input. Mark uncompleted work `[PENDING ACTION: <task>]` and unknown anchors `[LINE/PAGE TBD]`.
2. **Verbatim Reviewer Integrity**: Split compound reviewer paragraphs into numbered atomic items (`R1.1`, `R1.2`, ...), quoting every sub-question verbatim—never quietly drop or merge away a hard question.
3. **Unresolved Data Stop Gate**: If reviewers demand new analyses/experiments not yet run, deliver the **Triage Matrix** + draft response skeletons with explicit `[PENDING RESULT: ...]` slots rather than faking completed results.

## 2. Revision Triage Strategy Matrix

| Comment Type | Strategy | Mandatory Evidence |
| --- | --- | --- |
| **Valid Gap — Feasible** | Accept & Execute | Exact new metric (`n`, effect size, CI, `P/FDR`) + new panel + quoted revised text |
| **Valid Critique — Out of Scope / Infeasible** | Acknowledge + Scope Boundary + Partial Remedy | Candid Limitation + calibrated claim strength + best feasible proxy/sensitivity check |
| **Reviewer Misread Existing Text** | Clarify Without Blame | Take responsibility for visibility + quote existing data + add main-text signposting |
| **Methodologically Flawed Request** | Polite Technical Pushback | Concise statistical/biological rationale + why current method is valid |
| **Minor / Editorial** | Accept Directly | 1-sentence confirmation + exact location |

## 3. Four-Part Response Anatomy & Tone

For every atomic item (`R#.#`), emit:
1. **Verbatim Comment** (`R#.#`)
2. **Direct Answer** (1–2 sentences: what was done or why you respectfully disagree)
3. **Evidence / Rationale** (verified numbers or methodological reasoning)
4. **Changes Made** (`Section, Page, Lines, Figure` + exact pasted revised text in block quotes)

Tone rules: Never defensive (*"The reviewer misunderstood..."*) and never sycophantic (no *"brilliant insight"* repeated 20 times); keep revisions mutually consistent across Reviewer 1/2/3.

## 4. Commitment-to-Manuscript Consistency Audit (Pre-Resubmission Gate)

Before finalizing a rebuttal letter, audit every promise made in the response against the **latest revised manuscript** (and `docx_inspect.py` / `check_compiled_refs.py` output if available):
- **Location Check**: Does every cited `Section / Page / Line / Figure / Table` exist in the latest revised manuscript?
- **Verbatim Quote Check**: Does every block-quoted excerpt in the response match the actual revised text word-for-word?
- **Number Parity Check**: Do newly reported metrics (`n`, `FC`, `CI`, `P/FDR`) match across Response Letter, Main Text, Abstract, and Figure Legends?
- **Cross-Reviewer Conflict Check**: Did a change made for Reviewer 1 accidentally contradict a promise made to Reviewer 2?
- Flag any mismatch as `[COMMITMENT MISMATCH — FIX BEFORE RESUBMISSION]`.

## 5. Output Contract

1. **Revision Triage Table** (`ID | Severity | Strategy | Status [Done/Pending] | Location`).
2. **Resubmission Cover Letter** (3–5 thematic major revisions for the editor + neutral note on any out-of-scope items).
3. **Point-by-Point Response Letter** (every atomic comment with 4-part anatomy).
4. **Commitment-Consistency & Pending Anchor Manifest** (`[COMMITMENT MISMATCH]`, `[PENDING ACTION]`, `[LINE/PAGE TBD]`).
