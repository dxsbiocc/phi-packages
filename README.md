# Phi Packages

**English** | [简体中文](README.zh-CN.md)

[Website](https://phi.omicsagent.cn) · [Registry Index](https://phi.omicsagent.cn/api/registry/index.json) · [Phi Application](https://github.com/dxsbiocc/phi) · [License (MIT)](LICENSE)

## About

**Phi Packages** is the official public content repository for **[Phi](https://phi.omicsagent.cn)**—an AI-native bioinformatics and biomedical research workbench. It maintains the versioned source code, package contracts, vector icons, and verification suites for Phi's installable domain plugins, standalone skills, Model Context Protocol (MCP) connectors, self-hosted omics MCP servers, and Nextflow workflow wrappers.

Learn more, download the desktop application, or browse the live catalog at **[phi.omicsagent.cn](https://phi.omicsagent.cn)**.

## Repository Inventory

| Category | Count |
| --- | ---: |
| Composite Phi plugins | 25 |
| Skills bundled within plugins | 83 |
| Standalone skills | 20 |
| MCP connector definitions | 32 |
| Self-hosted omics & biomedical MCP servers | 15 |
| Nextflow wrapper adapters | 2,219 |

Each installable package is versioned independently; repository commits and releases do not require lockstep version bumps across packages.

## Domain Plugins

All 25 composite plugins under `resources/plugins/` ship with standardized vector icons, domain-specific skills, execution scripts, and curated reference materials.

### Transcriptomics, Single-Cell & Spatial

| Icon | Plugin | Paired MCP Servers | Core Capabilities |
| :---: | --- | --- | --- |
| <img src="resources/plugins/bulk-rna-seq/icon.svg" width="22" height="22" alt="bulk-rna-seq" /> | [`bulk-rna-seq`](resources/plugins/bulk-rna-seq) | `transcriptomics`, `omics-sniffer` | Differential expression, batch correction, GSEA/ORA, WGCNA, regulon & TME deconvolution |
| <img src="resources/plugins/single-cell/icon.svg" width="22" height="22" alt="single-cell" /> | [`single-cell`](resources/plugins/single-cell) | `transcriptomics`, `omics-sniffer` | scRNA-seq QC, integration, clustering, annotation, trajectory & cell-cell communication |
| <img src="resources/plugins/spatial-transcriptomics/icon.svg" width="22" height="22" alt="spatial-transcriptomics" /> | [`spatial-transcriptomics`](resources/plugins/spatial-transcriptomics) | `transcriptomics`, `omics-sniffer` | Spatial domains, SVG detection, deconvolution, ligand-receptor & neighborhood analysis |
| <img src="resources/plugins/computational-pathology/icon.svg" width="22" height="22" alt="computational-pathology" /> | [`computational-pathology`](resources/plugins/computational-pathology) | `cancer-omics`, `omics-sniffer` | WSI QC & tiling, slide-level pooling, patient-stratified MIL & H&E-spatial registration |

### Genomics & Epigenomic Regulation

| Icon | Plugin | Paired MCP Servers | Core Capabilities |
| :---: | --- | --- | --- |
| <img src="resources/plugins/genomics/icon.svg" width="22" height="22" alt="genomics" /> | [`genomics`](resources/plugins/genomics) | `clinical-variants`, `cancer-omics` | Somatic variant & MAF analysis, mutational signatures, CNV, TMB & survival stratification |
| <img src="resources/plugins/single-cell-atac/icon.svg" width="22" height="22" alt="single-cell-atac" /> | [`single-cell-atac`](resources/plugins/single-cell-atac) | `epigenomics`, `transcriptomics` | scATAC-seq QC, LSI/UMAP, peak calling, motif enrichment, footprinting & gene activity |
| <img src="resources/plugins/chromatin-profiling/icon.svg" width="22" height="22" alt="chromatin-profiling" /> | [`chromatin-profiling`](resources/plugins/chromatin-profiling) | `epigenomics`, `gene-pathway` | ChIP-seq / CUT&Tag peak QC, spike-in normalization, differential binding & motif discovery |
| <img src="resources/plugins/methylation/icon.svg" width="22" height="22" alt="methylation" /> | [`methylation`](resources/plugins/methylation) | `epigenomics`, `gene-pathway` | Array/BS-seq QC, DMP/DMR detection, epigenetic clocks, deconvolution & pathway annotation |
| <img src="resources/plugins/statistical-genetics/icon.svg" width="22" height="22" alt="statistical-genetics" /> | [`statistical-genetics`](resources/plugins/statistical-genetics) | `epigenomics`, `clinical-variants` | GWAS QC & meta-analysis, LD clumping, fine-mapping, colocalization, LDSC & PRS |

### Proteomics, Structure & Multi-Omics

| Icon | Plugin | Paired MCP Servers | Core Capabilities |
| :---: | --- | --- | --- |
| <img src="resources/plugins/proteomics/icon.svg" width="22" height="22" alt="proteomics" /> | [`proteomics`](resources/plugins/proteomics) | `proteomics`, `protein-structure` | DIA/TMT quantification, imputation, differential abundance, PTM/kinase & PPI analysis |
| <img src="resources/plugins/protein-design/icon.svg" width="22" height="22" alt="protein-design" /> | [`protein-design`](resources/plugins/protein-design) | `protein-structure` | UniProt/AlphaFold DB & Foldseek 3D homology search, binder design & structure evaluation |
| <img src="resources/plugins/metabolomics/icon.svg" width="22" height="22" alt="metabolomics" /> | [`metabolomics`](resources/plugins/metabolomics) | `metabolomics`, `gene-pathway` | LC-MS QC, QC-RLSC drift correction, MS2 matching, isotope tracing & pathway enrichment |
| <img src="resources/plugins/multi-omics/icon.svg" width="22" height="22" alt="multi-omics" /> | [`multi-omics`](resources/plugins/multi-omics) | `transcriptomics`, `proteomics`, `metabolomics` | MOFA/DIABLO integration, cross-omics correlation, SNF subtyping & consensus clustering |

### Drug Discovery & Clinical Translation

| Icon | Plugin | Paired MCP Servers | Core Capabilities |
| :---: | --- | --- | --- |
| <img src="resources/plugins/drug-discovery/icon.svg" width="22" height="22" alt="drug-discovery" /> | [`drug-discovery`](resources/plugins/drug-discovery) | `drug-chemistry`, `protein-structure` | ADMET filtering, scaffold/MMP analysis, docking rescoring, QSAR & hit prioritization |
| <img src="resources/plugins/pharmacogenomics/icon.svg" width="22" height="22" alt="pharmacogenomics" /> | [`pharmacogenomics`](resources/plugins/pharmacogenomics) | `pharmacogenomics`, `cancer-omics` | Dose-response modeling, drug sensitivity biomarkers, synergy scoring & leak-free CV |
| <img src="resources/plugins/clinical/icon.svg" width="22" height="22" alt="clinical" /> | [`clinical`](resources/plugins/clinical) | `clinical-trials`, `cancer-omics` | Survival/competing-risk modeling, PSM/IPTW, meta-analysis, RCS, nomograms & sample size |
| <img src="resources/plugins/clinical-germline/icon.svg" width="22" height="22" alt="clinical-germline" /> | [`clinical-germline`](resources/plugins/clinical-germline) | `clinical-variants`, `pharmacogenomics` | ACMG/AMP classification, trio segregation, SV/CNV interpretation & PGx star-allele calling |
| <img src="resources/plugins/mendelian-randomization/icon.svg" width="22" height="22" alt="mendelian-randomization" /> | [`mendelian-randomization`](resources/plugins/mendelian-randomization) | `epigenomics`, `clinical-variants` | Instrument harmonization, IVW/Egger/MR-PRESSO, MVMR, Steiger filtering & mediation MR |

### Immunology, Microbiome & Wet-Lab

| Icon | Plugin | Paired MCP Servers | Core Capabilities |
| :---: | --- | --- | --- |
| <img src="resources/plugins/immunoinformatics/icon.svg" width="22" height="22" alt="immunoinformatics" /> | [`immunoinformatics`](resources/plugins/immunoinformatics) | `omics-sniffer`, `gene-pathway` | TCR/BCR repertoire diversity, motif enrichment, HLA typing & neoantigen prioritization |
| <img src="resources/plugins/metagenomics/icon.svg" width="22" height="22" alt="metagenomics" /> | [`metagenomics`](resources/plugins/metagenomics) | `omics-sniffer`, `gene-pathway` | Decontamination, alpha/beta/UniFrac diversity, compositional DA, MAG QC & AMR traits |
| <img src="resources/plugins/crispr/icon.svg" width="22" height="22" alt="crispr" /> | [`crispr`](resources/plugins/crispr) | `gene-pathway` | sgRNA library design, off-target scoring, screen QC/essentiality, editing & GI analysis |
| <img src="resources/plugins/molecular-cloning/icon.svg" width="22" height="22" alt="molecular-cloning" /> | [`molecular-cloning`](resources/plugins/molecular-cloning) | `gene-pathway` | Primer/Golden Gate/Gibson design, restriction mapping, codon optimization & Sanger QC |
| <img src="resources/plugins/wetlab-assay/icon.svg" width="22" height="22" alt="wetlab-assay" /> | [`wetlab-assay`](resources/plugins/wetlab-assay) | `gene-pathway` | qPCR ΔΔCt, ELISA 4PL/5PL standard curves, enzyme kinetics, plate QC & assay power |

### Literature, Visualization & Runtime Guardrails

| Icon | Plugin | Paired MCP Servers | Core Capabilities |
| :---: | --- | --- | --- |
| <img src="resources/plugins/literature-library/icon.svg" width="22" height="22" alt="literature-library" /> | [`literature-library`](resources/plugins/literature-library) | `literature`, `pubmed`, `biorxiv` | Multi-database literature/preprint retrieval, citation synthesis & local library indexing |
| <img src="resources/plugins/visualization/icon.svg" width="22" height="22" alt="visualization" /> | [`visualization`](resources/plugins/visualization) | — | Publication-grade scientific figures, multi-panel layouts & journal-compliant palettes |

## Cross-Plugin End-to-End Workflows

| Research Scenario | Chained Plugins / MCP Servers | Typical Deliverables |
| --- | --- | --- |
| Non-coding GWAS locus to regulatory mechanism | `statistical-genetics` → `epigenomics` (cCRE / phyloP / JASPAR) → `gene-pathway` → `visualization` | Candidate enhancers, disrupted TF motifs, and publication-grade locus figures |
| 3D structural homology & remote function discovery | `protein-structure` (UniProt / AlphaFold DB / Foldseek) → `protein-design` → `drug-chemistry` | Structural homology hits, domain annotations, and candidate ligand lists |
| Cancer cohort stratification & drug sensitivity | `cancer-omics` + `bulk-rna-seq` + `computational-pathology` → `pharmacogenomics` → `clinical-trials` → `visualization` | Stratified molecular/histology cohorts, PGx evidence, and active clinical trial tables |
| Cross-tissue single-cell immune validation | `omics-sniffer` → `single-cell` → `immunoinformatics` → `literature-library` (PubMed / bioRxiv) | Cross-dataset cell annotations, marker enrichment, and provenance-backed literature synthesis |

## Repository Structure

```text
resources/
  plugins/               25 composite domain plugins (skills, scripts, icons, and per-plugin tests/)
  skills/                20 standalone skills, references, and scripts
  connectors/            32 MCP connector manifests and icons
  wrappers/              2,219 Nextflow module, subworkflow, and workflow adapters
mcp-servers/             15 self-hosted read-only biomedical & omics MCP servers + HTTPS gateway
data-pipelines/          Offline Parquet snapshot builders for Omics Sniffer and Pharmacogenomics
docs/
  contracts/             Reference snapshots of Phi package, skill, and wrapper contracts
  design/                Content distribution, runtime, and wrapper architecture documents
  decisions/             Recorded distribution decisions
  roadmap/               Content distribution implementation plans
SOURCE.json              Import provenance, version, scope, and exclusions
```

## Self-Hosted Omics MCP Servers

`mcp-servers/` contains 15 self-hosted, read-only biomedical and omics MCP servers: transcriptomics & single-cell, cancer omics, epigenomics, proteomics, metabolomics, pharmacogenomics, unified literature, PubMed, bioRxiv & medRxiv, Clinical Trials, clinical variants, protein structure, gene & pathway, drug chemistry, and the cross-repository Omics Sniffer catalog.

All 15 services are exposed under `https://phi.omicsagent.cn/{transcriptomics,cancer,epigenomics,proteomics,metabolomics,pharmacogenomics,literature,pubmed,biorxiv,clinical-trials,variants,structures,pathways,chemistry,omics-sniffer}/mcp` with corresponding connector manifests under `resources/connectors/`. Omics Sniffer and Pharmacogenomics strictly separate code from data by reading read-only Parquet snapshots generated by `data-pipelines/omics-sniffer` and `data-pipelines/pharmacogenomics`. See [mcp-servers/README.md](mcp-servers/README.md) and [data-pipelines/omics-sniffer/README.md](data-pipelines/omics-sniffer/README.md) for local stdio/HTTP, Docker deployment, and Parquet synchronization instructions.

## Relationship to the Phi Application

- **Application repository**: [dxsbiocc/phi](https://github.com/dxsbiocc/phi)
- **Official website**: [phi.omicsagent.cn](https://phi.omicsagent.cn)
- **Official registry API**: `https://phi.omicsagent.cn/api/registry/` ([index.json](https://phi.omicsagent.cn/api/registry/index.json))

Catalog browsing fetches the registry index, icons, and connector metadata; installing a package downloads SHA-256-verified archives and required dependencies into managed paths under `~/.phi`. Core runtime code, installers, validators, shared environments, application-level palettes, and the desktop UI remain in the Phi application repository. See [docs/publishing.md](docs/publishing.md) for registry build scripts and installation paths, and [SOURCE.json](SOURCE.json) for import provenance.

## Distribution Boundaries & Third-Party Content

- **Scope**: This repository distributes only skills, connectors, plugins, wrappers, and their package-local assets. Application-level `resources/palettes/` and core `resources/runtime/` are excluded. Run boundary verification with `node --test tests/content-boundaries.test.mjs`.
- **Differential-expression wrappers**: The legacy local image directory has been removed; see [differential-expression dependencies](resources/wrappers/modules/local/differential-expression/README.md).
- **Exclusions**: `resources/plugins/office/` is omitted from public distribution because `skills/xlsx/LICENSE.txt` and `skills/pptx/LICENSE.txt` carry proprietary redistribution restrictions (`skills/pdf/LICENSE.txt` is Apache 2.0). `resources/skills/create-wrapper/` remains in Phi as a built-in engine skill.
- **Licensing**: Original content authored for this project is licensed under the [MIT License](LICENSE). Imported upstream content (such as nf-core modules and third-party color palettes documented in [NOTICE.md](resources/plugins/visualization/skills/omics-visualization/references/palettes/NOTICE.md)) retains its original licenses, citations, and provenance recorded in [SOURCE.json](SOURCE.json).

## Content Conventions & Verification

- Package manifests conform to the [Package contract](docs/contracts/package.md); standalone skills in `resources/skills/<name>/SKILL.md` conform to the [Skill contract](docs/contracts/skill.md) with directory name matching frontmatter `name`.
- Wrappers retain their include targets, helper files, and test data alongside adapters.
- Package-local `icon.svg`, `icon.png`, `icon.webp`, `icon.jpg`, or `icon.jpeg` files travel with packages; see [docs/content-icons.md](docs/content-icons.md) for icon conventions and brand attribution.
- Do not commit secrets, account credentials, installed environments, or Nextflow run outputs.
- Verify repository contracts and portability with:

```bash
node --test tests/contracts.test.mjs tests/skills.test.mjs tests/plugin-portability.test.mjs tests/content-boundaries.test.mjs
```

See [VALIDATION.md](VALIDATION.md) for initial snapshot validation records.
