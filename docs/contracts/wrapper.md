# Wrapper contract

contractVersion: 1.0.0

A **wrapper** makes one vendored Nextflow module, subworkflow, or workflow callable by
agents through the generic wrapper tools (`wrapper_search`, `wrapper_inspect`,
`wrapper_plan_run`, …). This contract freezes the wrapper adapter (§ 1–2), defines
wrapper **packages** — the tool-family unit Phi distributes — and the tree installed
packages are assembled into (§ 3–5). It builds on the [package contract](package.md)
(`type: wrapper`, added here as package contract 1.1.0) and the
[enablement contract](enablement.md) (`wrapper:` items, enablement 1.1.0). See
[content distribution design](../design/phi-content-distribution-design.md) §8.2 and
[wrapper agent composition design](../design/phi-wrapper-agent-composition-design.md) §3–§4.

## 1. Adapter layout

```text
<kind>/<provider>/<path…>/          # the vendored component (nf-core or local)
  main.nf  meta.yml  environment.yml  tests/
  wrapper/                          # the adapter: only this makes it callable
    wrapper.yaml                    # required (§ 2)
    main.nf                         # required: the fixed entry point
    params.json                     # required: default parameter values (the only place for defaults)
    nextflow.config                 # optional: profiles (conda, docker, singularity)
    dag.mmd                         # optional: diagram for the UI
    USAGE.md                        # optional: strict 4-section agent usage guide (§ 2.1)
```

`<kind>` is `modules`, `subworkflows`, or `workflows`; `<provider>` is `nf-core` or
`local`. A component without `wrapper/` is not callable. Subworkflows and workflows
include modules by relative path (`../../../modules/…`), which is why installed wrappers
share one tree (§ 4).

## 2. `wrapper.yaml`

| Field     | Required | Rule                                                                                                              |
| --------- | -------- | ----------------------------------------------------------------------------------------------------------------- |
| `id`      | yes      | `<provider>/<kind>/<name>` (e.g. `nf-core/modules/samtools-faidx`); unique across installed wrappers              |
| `name`    | yes      | 1–80 characters, shown to the user and the agent                                                                  |
| `summary` | yes      | 1–300 characters                                                                                                  |
| `params`  | yes      | map `<name>` → param (below); names `^[a-z][a-z0-9_]*$`                                                           |
| `outputs` | yes      | map `<name>` → `{ type, path, primary?, scientificContext? }`; `path` may reference params as `${name}`; at least one `primary: true`; optional `scientificContext` declares semantic matrix/table hints (such as `valueSemantics` and `samplesheetParam`) for downstream tools |

A param is `{ kind, type, required?, description?, minimum?, maximum?, enum? }`:
`kind` is `input`, `output`, or `option`; `type` is a non-empty string (`path`,
`path_glob`, `fasta`, `integer`, `number`, `boolean`, `string`, …); `required` is a
boolean (default `false`); `minimum`/`maximum` only for numeric types; `enum` a list of
strings.

Defaults live **only** in `wrapper/params.json`. `wrapper.yaml` has no `default`,
`entrypoint`, `paramsFile`, environment, or agent hints. Unknown keys are errors.
Top-level keys must appear in canonical order (`id`, `name`, `summary`, `params`,
`outputs`) with UTF-8 LF line endings, 2-space indentation, no tabs, and no trailing
whitespace. Modules whose underlying `main.nf` has no `conda` directive must state
`(Requires Docker/Singularity)` (or `(Requires host <hardware>)`) in `summary`.
`primary: true` outputs must exist after a successful run.

## 2.1 Optional `wrapper/USAGE.md`

Complex or multi-mode wrappers (especially modules relying on free-form `args` flag
combinations) may include an optional `wrapper/USAGE.md` that `wrapper_inspect`
surfaces alongside the manifest. To prevent format drift and context bloat, every
`wrapper/USAGE.md` MUST obey this strict template:

- **Encoding & limits**: UTF-8, LF line endings, no tabs, no trailing whitespace,
  **≤ 60 lines**, **≤ 3,500 bytes**, no hardcoded host paths or secrets.
- **Title**: First non-empty line must be `# <name>` matching `wrapper.yaml`'s `name`.
- **Fixed sections**: Exactly four `## ` sections in this exact order (no extra,
  missing, renamed, or empty `## ` sections; every section must contain `- ` bullets):
  1. `## Modes` — 1–4 canonical invocation patterns (`- **<Mode>**: ...`) with exact
     required params and `args` combinations.
  2. `## Built-in Flags` — CLI flags already injected by `../main.nf` that must not be
     duplicated in `args`.
  3. `## Common Pitfalls` — High-frequency failure or no-op causes and how to avoid them.
  4. `## Runtime` — Supported profiles (`docker`, `singularity`, `conda`, or
     container-only) and key compute/memory caveats.

## 3. Wrapper packages

A wrapper package (`type: wrapper`, package contract § 1) contains:

| Package               | `id`                            | Contents                                                                                                      |
| --------------------- | ------------------------------- | ------------------------------------------------------------------------------------------------------------- |
| a **module family**   | `module-<provider>-<tool>`      | every component under `modules/<provider>/<tool>/` (all subcommands of that tool, with or without `wrapper/`) |
| a **subworkflow**     | `subworkflow-<provider>-<name>` | `subworkflows/<provider>/<name>/`                                                                             |
| a **workflow**        | `workflow-<provider>-<name>`    | `workflows/<provider>/<name>/` (`workflows/<provider>/` itself when it holds one workflow)                    |
| a **scenario bundle** | `bundle-<name>`                 | no files; only `dependsOn`                                                                                    |

`_` in names becomes `-`. A package's files keep their tree-relative paths
(`modules/nf-core/samtools/faidx/wrapper/wrapper.yaml`), next to `phi-package.yaml` and
`files.json` at the package root. A subworkflow or workflow package `dependsOn` every
module family (and subworkflow) its `include` statements reach; the builder computes
this from the includes, and the installer refuses an include that no dependency
provides. Shared support files (container recipes under `images/`, tree-level config)
belong to the package whose components use them; a file used by several packages
goes into a `support-<provider>-<name>` package that they all depend on.

## 4. The wrapper tree

Installed wrapper packages are merged into **one** tree, `~/.phi/wrappers/tree/`,
mirroring the source layout so relative includes keep working unchanged. The installer:

1. refuses a package that would write a path another installed package owns;
2. copies the package's tree files in, verified against its `files.json`;
3. records which paths each package owns (`~/.phi/wrappers/tree.json`), so uninstall
   removes exactly those paths and an upgrade replaces them atomically per package;
4. never edits files it does not own; user-authored wrappers stay in
   `~/.phi/wrappers/custom/` and are not part of the tree.

This replaces the single "wrapper pack" install: there is no whole-tree pack, overlay
pack, or pack-level digest anymore.

## 5. Discovery and enablement

Wrapper tools see wrappers from installed packages that are **enabled**
(`wrapper:<package id>`), plus user-authored wrappers. Enablement defaults: bundled
wrapper packages are enabled (wrapper tools search on demand, so they add no prompt
load); installed and user-authored ones are enabled. Disabling a module family that an
enabled subworkflow depends on also hides that subworkflow, and the UI says why.

## 6. Versioning

`contractVersion` follows the content distribution design §4.4: minor versions are
additive only; anything else needs a decision record and a deprecation window.
