# 4-Round Session Workflow Distillation Protocol

Use this reference when a user asks to distill an already-completed research or engineering conversation into a reusable Phi skill (e.g., *"turn what we just did into a skill"*).

## Round 1 — Trace Extraction (No Speculation)

Extract concrete evidence from the session before asking the user anything:
1. **Observed Inputs & Outputs**: Exact file formats, directory layouts, and final deliverables produced.
2. **Decision Points & Corrections**: Every place the user corrected a default, rejected an assumption, or enforced a domain constraint.
3. **Repeated Deterministic Logic**: Commands or scripts executed more than once, or formatting/validation rules that should become a deterministic `scripts/` helper instead of prose.
4. **Reuse Check**: Confirm against `docs/catalog-graph.json` whether this belongs inside an existing skill/plugin (`references/` or new mode) rather than a brand-new standalone skill.

## Round 2 — Boundary & Trigger Contract

Confirm 4 items with the user in one concise turn:
- **Positive Triggers**: 3–5 realistic phrases (bilingual if applicable) that must activate the skill.
- **Negative Triggers (Handoffs)**: Adjacent tasks that must NOT activate this skill, mapped to existing Phi skills (`-> \`<skill-name>\``).
- **Hard Guardrails**: Failure modes that must halt execution rather than silently guessing.
- **Execution Mode**: Pure instruction skill (no `phi.environment`), standalone skill with on-demand script (`phi.environment` + `skill_run`, zero permanent tool-schema tax), or plugin-bundled skill with registered tools (`phi.tools: ./tools.yaml` inheriting the plugin's `toolPrefix`).

## Round 3 — Minimal Package Drafting

Draft the smallest package that passes all Phi contracts:
- Keep `SKILL.md` concise (`< 300` lines target, `< 500` lines hard cap); move bulky tables, rubrics, and edge-case playbooks into `references/*.md` (add a top Table of Contents whenever a reference exceeds 100 lines and has >= 2 `##` sections).
- Strip session-specific file paths, one-off sample names, and hardcoded secrets.
- For any Python helper, enforce UTF-8 I/O, no `shell=True`, streaming/size-capped parsing for untrusted files, and JSON stdout.

## Round 4 — Adversarial Stress-Test & Shipping Gate

Before committing:
1. Replay at least 1 realistic prompt from the original session and 1 near-miss negative prompt to verify trigger precision.
2. Run the repository contract suite (`tests/skills.test.mjs`, `tests/contracts.test.mjs`, `tests/content-boundaries.test.mjs`).
3. Update `SOURCE.json`, `README.md`, and `README.zh-CN.md` if standalone skill counts changed.
