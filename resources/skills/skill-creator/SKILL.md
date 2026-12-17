---
name: skill-creator
description: Create new Phi skills, distill reusable workflows from completed sessions, modify and improve existing skills, and evaluate skill performance. Use when users want to create a skill from scratch, turn a recurring analysis workflow into a skill, edit or optimize an existing skill, run evals or benchmarks on a skill, or improve a skill's description for better triggering accuracy.
phi:
  environment: phi:python@1
---

# Skill Creator

Create, distill, evaluate, and iteratively improve Phi skills while preserving repository contracts and preventing duplicate capabilities.

For any skill shipped in Phi Packages, follow [references/phi.md](references/phi.md) alongside this workflow.

## Rule 1: Mandatory Reuse Check Before Creating Anything

Before drafting a new skill, check whether Phi Packages already covers the capability:

1. Inspect `docs/catalog-graph.json` (or search `resources/skills/`, `resources/plugins/`, `resources/connectors/`, and `resources/wrappers/`) for overlapping skills, plugins, MCP connectors, or Nextflow wrappers.
2. **Extend instead of duplicating**: if an existing plugin or skill already owns the domain (e.g., `single-cell`, `bulk-rna-seq`, `visualization`, `credentials`, `compute-preflight`), propose adding a reference, script tool, or guardrail there rather than creating a parallel skill.
3. **Wrap instead of reimplementing**: if an MCP connector or Nextflow wrapper already executes the underlying API or pipeline, the new skill should orchestrate that tool rather than re-writing raw HTTP/CLI glue.

## 4-Stage Phi Workflow Distillation Loop

Figure out where the user is in the lifecycle and join at that stage:

1. **Stage 1 — Capture & Distill Intent**: Extract the workflow from the current conversation or interview the user on trigger cues, inputs/outputs, failure modes, and whether deterministic scripts are needed.
2. **Stage 2 — Draft Skill Package**: Write `SKILL.md` plus optional `references/`, `scripts/`, `schemas/`, and `assets/` following Phi's frontmatter, progressive disclosure, and security boundaries.
3. **Stage 3 — Evaluate & Iterate**: Run realistic test prompts (with-skill vs. baseline), review outputs qualitatively and quantitatively via `eval-viewer/generate_review.py`, and refine from feedback.
4. **Stage 4 — Contract Verification & Shipping**: Validate frontmatter, relative links, catalog counts, and security boundaries before committing.

If the user prefers a lightweight pass ("just draft it without a full eval loop"), skip Stage 3 and still complete Stage 4.

## Stage 1: Capture & Distill Intent

If the conversation already contains a completed workflow ("turn what we just did into a skill"), extract from history first:
- Tools called, parameter choices, and order of operations
- Corrections or guardrails the user introduced
- Input/output file formats and edge cases encountered

Confirm the distilled spec with the user:
1. What job should this skill perform?
2. Which user phrases, file types, or domain cues should trigger it (and what near-misses should *not* trigger it)?
3. What outputs and verification criteria define success?
4. Should we create objective test cases? (Recommended for data transforms, scientific pipelines, and script-backed skills; optional for purely stylistic skills.)

## Stage 2: Draft the Skill Package

### Anatomy of a Phi Skill

```text
<skill-name>/
├── SKILL.md           # Required: YAML frontmatter + concise procedural instructions (<500 lines)
├── references/        # Optional: domain playbooks, tool enums, rubrics loaded on demand
├── scripts/           # Optional: deterministic executable helpers (requires phi.environment)
├── schemas/           # Optional: JSON Schemas for script tool outputs
└── assets/            # Optional: templates, palettes, static data (never executed)
```

### Progressive Disclosure

Skills load in three tiers to protect context window budget:
1. **Metadata** (`name` + `description`) — Always in context (~100 words). Put *all* "when to use / when not to use" cues in `description`.
2. **`SKILL.md` body** — Loaded when triggered (target `< 500` lines). Keep procedures crisp, imperative, and explain *why* critical guardrails exist.
3. **Bundled resources** — Loaded on demand. Point explicitly to `references/*.md` with clear instructions on when to read them before invoking complex parameters.

### Phi Frontmatter & Security Rules

- `name`: lowercase kebab-case matching the directory name (`^[a-z0-9][a-z0-9-]{0,63}$`).
- `description`: 1–1024 characters covering both capability and concrete trigger terms (including bilingual terms where users search in Chinese/English).
- `metadata`: one-line JSON object of string-to-string pairs (e.g., `{"version": "1.0.0", "category": "workflow", "license": "MIT"}`).
- `phi.environment`: required whenever `scripts/` contains executable code (prefer `phi:python@1` or `phi:r@1`); **must be omitted** when the skill has no scripts.
- **Script invocation**: keep standalone skill frontmatter minimal (`phi.environment` only) and document script CLI flags, examples, and JSON stdout schema directly in `SKILL.md` for on-demand execution via `skill_run` (avoid stuffing `phi.scripts` or `attachTo: [main]` into standalone skills).
- **Zero-leakage security**: never instruct users to paste API keys/tokens in chat or print `.env` files to stdout. Delegate secret handling to the `credentials` skill.
- **Anti-hallucination**: if the skill runs heavy local compute (>500 MB matrices or >5 GB FASTQ/BAM), require a `compute-preflight` (`scripts/check_resources.py`) check first; never silently default species or reference genomes without data or user confirmation.

## Stage 3: Evaluate & Iterate

### 1. Define Test Cases

Draft 2–3 realistic user prompts (with concrete file paths, domain context, and edge cases) and confirm them with the user. Save to `evals/evals.json` (see [references/schemas.md](references/schemas.md)):

```json
{
  "skill_name": "example-skill",
  "evals": [
    {
      "id": 1,
      "prompt": "Realistic user task prompt",
      "expected_output": "Description of expected result",
      "files": []
    }
  ]
}
```

### 2. Run With-Skill and Baseline Comparisons

Store iteration artifacts in a sibling workspace `<skill-name>-workspace/iteration-<N>/eval-<name>/`:
- **New skill**: compare `with_skill/outputs/` against `without_skill/outputs/`.
- **Existing skill**: snapshot the original skill first and compare `with_skill/outputs/` against `old_skill/outputs/`.

When subagents are available, spawn with-skill and baseline runs in parallel in the same turn and record `timing.json` (`total_tokens`, `duration_ms`, `total_duration_seconds`) as each run completes. When running in a single-agent session without subagents, execute the with-skill test prompts sequentially and rely on qualitative review.

While runs execute, draft objectively verifiable assertions in `eval_metadata.json` and `evals/evals.json`.

### 3. Grade, Aggregate, and Review

1. **Grade outputs**: follow [agents/grader.md](agents/grader.md) (or a deterministic verification script) and write `grading.json` using the exact fields `text`, `passed`, and `evidence`.
2. **Aggregate metrics**:
   ```bash
   python -m scripts.aggregate_benchmark <workspace>/iteration-N --skill-name <name>
   ```
3. **Analyze patterns**: consult [agents/analyzer.md](agents/analyzer.md) to spot non-discriminating assertions, flaky runs, or token bloat. For rigorous A/B checks between two skill versions, use [agents/comparator.md](agents/comparator.md).
4. **Launch review viewer**:
   ```bash
   python <skill-creator-path>/eval-viewer/generate_review.py \
     <workspace>/iteration-N \
     --skill-name "<name>" \
     --benchmark <workspace>/iteration-N/benchmark.json
   ```
   In headless environments without a browser, pass `--static <output_path>.html` to generate a standalone review report. For iteration 2+, pass `--previous-workspace <workspace>/iteration-<N-1>`.

### 4. Refine from Feedback

Read `feedback.json` and generalize fixes instead of overfitting to one prompt:
- **Trim dead weight**: remove instructions that cause wasted tool calls without improving outputs.
- **Explain the why**: clear rationale outperforms all-caps rules and transfers better across novel inputs.
- **Bundle repeated helpers**: if multiple test runs independently write the same helper script, promote it into `scripts/`.

Repeat until feedback is clean or improvements plateau.

### 5. Optional Description Optimization

To sharpen triggering accuracy, build 16–20 realistic queries (half should-trigger with diverse phrasings, half tricky near-miss should-not-trigger queries), review them with the user, and refine `description` so the skill triggers reliably on real multi-step tasks without hijacking adjacent domains.

## Stage 4: Contract Verification & Shipping

Before finalizing any skill in Phi Packages:

1. Verify every item in [references/phi.md](references/phi.md) Checklist.
2. If adding a new standalone skill under `resources/skills/`, update the standalone skill count in `SOURCE.json`, `README.md`, and `README.en.md`.
3. Run the repository contract and boundary test suite:
   ```bash
   node --test tests/skills.test.mjs tests/contracts.test.mjs tests/content-boundaries.test.mjs tests/content-icons.test.mjs
   ```
4. If the skill includes Python scripts, run unit tests verifying JSON stdout schema compliance and error handling.

## Bundled References & Subagent Guides

- [references/phi.md](references/phi.md) — Normative Phi Packages layout, frontmatter, environment, and checklist rules
- [references/workflow-distillation.md](references/workflow-distillation.md) — 4-round session-to-skill workflow distillation protocol
- [references/schemas.md](references/schemas.md) — JSON schemas for `evals.json`, `grading.json`, and `benchmark.json`
- [agents/grader.md](agents/grader.md) — Assertion grading protocol
- [agents/comparator.md](agents/comparator.md) — Blind A/B output comparison protocol
- [agents/analyzer.md](agents/analyzer.md) — Benchmark variance and failure-pattern analysis
