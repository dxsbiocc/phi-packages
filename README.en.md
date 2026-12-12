# Phi Packages

[中文](README.md) | **English**

Phi's independent public content repository, containing source files for installable domain capabilities.

## Current contents

| Content | Count |
| --- | ---: |
| Standalone skills | 21 |
| MCP connector definitions | 31 |
| Composite Phi plugins | 24 |
| Skills within plugins | 33 |
| Wrapper adapters | 2209 |

### Six-domain capability overview

| Domain | Composite Plugins | Paired Omics MCP Servers | Core Skills & Wrapper Capabilities |
| --- | --- | --- | --- |
| Transcriptomics & Single-Cell | `bulk-rna-seq`, `single-cell`, `spatial-transcriptomics` | `transcriptomics`, `omics-sniffer` | Differential expression, scRNA-seq clustering/annotation, spatial transcriptomics, and nf-core workflows |
| Genomics & Epigenomic Regulation | `genomics`, `single-cell-atac`, `chromatin-profiling`, `methylation`, `statistical-genetics` | `epigenomics`, `clinical-variants`, `gene-pathway` | Variant annotation, ENCODE cCREs/conservation/JASPAR motifs, ATAC/ChIP-seq, methylation, and GWAS |
| Protein Structure & Multi-Omics | `proteomics`, `protein-design`, `metabolomics`, `multi-omics` | `protein-structure`, `proteomics`, `metabolomics` | UniProt/AlphaFold DB, Foldseek 3D structural homology search, proteomics/metabolomics quantification, and multi-omics integration |
| Drug Discovery & Clinical Translation | `drug-discovery`, `pharmacogenomics`, `clinical`, `clinical-germline`, `mendelian-randomization` | `drug-chemistry`, `pharmacogenomics`, `cancer-omics`, `clinical-trials` | ChEMBL/PubChem, pharmacogenomics, cancer cohorts, clinical trials search, and Mendelian randomization |
| Immunology, Microbiome & Wet-Lab | `immunoinformatics`, `metagenomics`, `crispr`, `molecular-cloning`, `wetlab-assay` | `omics-sniffer`, `gene-pathway` | Immune repertoire/epitope analysis, metagenomics, CRISPR screens, molecular cloning, and wet-lab assay design |
| Literature, Visualization & Runtime Guardrails | `literature-library`, `visualization` | `literature`, `pubmed`, `biorxiv` | Cross-source literature/preprint retrieval, publication-grade figures, `compute-preflight`, and `credentials` security guardrails |

### End-to-end cross-plugin workflow matrix

| Research Scenario | Chained Plugins / MCP Servers | Typical Outputs |
| --- | --- | --- |
| Non-coding GWAS locus to regulatory mechanism | `statistical-genetics` → `epigenomics` (cCRE / phyloP / JASPAR) → `gene-pathway` → `visualization` | Candidate enhancers, disrupted TF motifs, and publication-grade locus figures |
| 3D structural homology & remote function discovery | `protein-structure` (UniProt / AlphaFold DB / Foldseek 9 DBs) → `protein-design` → `drug-chemistry` | Structural homology hits, domain annotations, and candidate ligand lists |
| Cancer cohort stratification & drug sensitivity | `cancer-omics` + `bulk-rna-seq` → `pharmacogenomics` → `clinical-trials` → `visualization` | Stratified molecular cohorts, PGx evidence, and active clinical trial tables |
| Cross-tissue single-cell immune validation | `omics-sniffer` → `single-cell` → `immunoinformatics` → `literature-library` (PubMed / bioRxiv) | Cross-dataset cell annotations, marker enrichment, and provenance-backed literature synthesis |

```text
resources/
  skills/                Standalone skills, references, and scripts
  connectors/            MCP connector declarations
  plugins/               Visualization, literature-library, single-cell, single-cell-atac, chromatin-profiling, metagenomics, spatial-transcriptomics, metabolomics, protein-design, bulk-rna-seq, proteomics, genomics, clinical, multi-omics, methylation, mendelian-randomization, pharmacogenomics, crispr, molecular-cloning, wetlab-assay, immunoinformatics, drug-discovery, statistical-genetics, and clinical-germline plugins and their components
  wrappers/              Nextflow modules, subworkflows, workflows, and adapters
docs/
  contracts/             Reference snapshots of Phi content contracts
  design/                Content distribution, runtime, and wrapper designs
  decisions/             Recorded distribution decisions
  roadmap/               Reference content distribution implementation plans
SOURCE.json              Import provenance, version, scope, and exclusions
```

Each installable package has its own version. A repository commit or release does not require every package to be upgraded together.

## Relationship to the Phi application

Application repository: [dxsbiocc/phi](https://github.com/dxsbiocc/phi).

The initial import was a snapshot of Git-tracked working-tree files. See [SOURCE.json](SOURCE.json) for the source commit and included uncommitted content. Phi's installable domain content is served from the official `phi-site` registry API by default.

The official source uses `https://phi.omicsagent.cn/api/registry/` ([index.json](https://phi.omicsagent.cn/api/registry/index.json)). Catalog browsing fetches the registry index, icons, and connector metadata; installation downloads the selected archives (SHA-256 verified) and necessary dependencies into managed paths under `~/.phi`. See [publishing instructions](docs/publishing.md) for the registry build scripts and installed paths. Core runtime code, the installer, validators, and application UI remain in the Phi repository.

Phi supplies the official shared environments and application-level palettes; their core definitions are not copied here. Resources required by a plugin remain with that plugin. Contracts and designs under `docs/` are reference snapshots, with Phi remaining the authoritative source. Runtime binaries, installed environments, account credentials, and run outputs were not imported.

## Distribution boundaries

This repository contains skills, connectors, plugins, wrappers, and the resources those components need. The application-level `resources/palettes/` and core `resources/runtime/` trees are outside its distribution scope.

The old local image directory for the differential-expression wrappers has been removed. See [differential-expression dependencies](resources/wrappers/modules/local/differential-expression/README.md) for the dependency migration.

Run the boundary checks with `node --test tests/content-boundaries.test.mjs`.

## Import exclusions and third-party content

- `resources/plugins/office/` was not imported: its included `skills/xlsx/LICENSE.txt` and `skills/pptx/LICENSE.txt` retain proprietary terms restricting copying and third-party distribution, so this release omits the existing composite Office bundle. `skills/pdf/LICENSE.txt` is Apache 2.0; the bundle exclusion does not imply that every component has the same license. The complete bundle can enter this distribution scope after the necessary authorization or replacement of the restricted components. An existing local Office installation remains visible in Phi’s All plugins and Installed lists.
- `resources/skills/create-wrapper/` remains in Phi as a built-in engine authoring skill.
- Imported files retain their original licenses, citations, authors, and upstream provenance. This repository includes upstream content such as nf-core; importing it does not change its existing license terms.
- Content originally authored for this project is licensed under the [MIT License](LICENSE). The imported third-party content described above is not covered by it and remains under its own license and the provenance recorded in [SOURCE.json](SOURCE.json). The visualization plugin's color catalog is one such case; see its [palette notice](resources/plugins/visualization/skills/omics-visualization/references/palettes/NOTICE.md).

See [SOURCE.json](SOURCE.json) for the full scope and [VALIDATION.md](VALIDATION.md) for validation results.

## Content conventions

- Follow the existing directory layout and content formats where possible. Package manifests follow the [Package contract](docs/contracts/package.md).
- Standalone skills live in `resources/skills/<name>/`. `SKILL.md` follows the [Skill contract](docs/contracts/skill.md), and the directory name equals the frontmatter `name`.
- Keep wrapper include targets, support files, and test data together so copying an adapter alone does not leave missing dependencies.
- Check component references when modifying plugins. Local MCP services continue to run in managed environments on the user's machine.
- Do not commit secrets, account configuration, installed environments, or Nextflow run outputs.
- Default package-local `icon.svg`, `icon.png`, `icon.webp`, `icon.jpg`, or `icon.jpeg` files travel with content; see [content icons](docs/content-icons.md) for the convention and existing brand attribution.

## Omics MCP servers

`mcp-servers/` holds fifteen self-hosted read-only biomedical and omics MCP servers (transcriptomics and single-cell, cancer omics, epigenomics, proteomics, metabolomics, pharmacogenomics, unified literature, PubMed, bioRxiv & medRxiv, Clinical Trials, clinical variants, protein structure, gene and pathway, drug chemistry, and the cross-repository Omics Sniffer catalog). All fifteen servers map to public HTTPS gateway routes at `https://phi.omicsagent.cn/{transcriptomics,cancer,epigenomics,proteomics,metabolomics,pharmacogenomics,literature,pubmed,biorxiv,clinical-trials,variants,structures,pathways,chemistry,omics-sniffer}/mcp`, with matching English manifests under `resources/connectors/` (connector count is 31). Both Omics Sniffer and Pharmacogenomics keep code strictly separated from data, reading local Parquet snapshots produced by `data-pipelines/omics-sniffer` and `data-pipelines/pharmacogenomics`. Local stdio/HTTP, Docker co-deployment, and automated Parquet sync steps are in [mcp-servers/README.md](mcp-servers/README.md) and [data-pipelines/omics-sniffer/README.md](data-pipelines/omics-sniffer/README.md).
