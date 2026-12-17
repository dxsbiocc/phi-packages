# FAIR Data, Code Availability & Software Submission Checklist

Load this reference ONLY when planning data/code deposition, auditing human-data privacy boundaries, or drafting Data & Code Availability statements.

## 1. Domain Repository Routing Matrix

| Data Type | Open-Access Repositories | Controlled-Access (Human Identifiable) |
| --- | --- | --- |
| **Bulk / scRNA-seq / Spatial / Epigenomics** | **GEO** / **ArrayExpress** (processed) + **SRA** / **ENA** / **GSA** (raw) | **EGA**, **dbGaP**, **GSA-Human** (raw reads + sensitive clinical metadata) |
| **WGS / WES / Variants** | **ENA** / **SRA** / **EVA** (non-human / consented open) | **EGA**, **dbGaP**, **GSA-Human** |
| **Proteomics / Metabolomics** | **PRIDE** / **MassIVE** / **iProX**; **MetaboLights** / **Metabolomics Workbench** | Institutional DAC + controlled portal |
| **Microscopy / Bioimaging** | **BioImage Archive (BIA)**, **IDR**, **EMPIAR** | De-identified DICOM / controlled archive |
| **Tabular Source Data / Clinical** | **Zenodo**, **Dryad**, **Figshare**, Journal Source Data | **Vivli**, **YODA**, **dbGaP** |
| **Analysis Code & Notebooks** | **GitHub/GitLab** + **versioned Zenodo / Software Heritage DOI** | Same (never commit PHI or API keys!) |

## 2. Structured Availability Statement Sections (Nature-Portfolio Style)

Separate Data Availability and Code Availability cleanly into four verifiable subsections:
1. **Newly Generated Datasets**: Exact repository name + accession (`[GEO GSE###### TBD]`) + release status (public vs reviewer token).
2. **Controlled-Access Human Data**: Controlled repository (`EGA`/`dbGaP`/`GSA-Human`), IRB/ethics protocol ID, Data Access Committee (DAC) contact, eligibility criteria, and typical review turnaround time.
3. **Reanalyzed Public Datasets**: Every reused external accession (`GSE`, `TCGA`, `PRJNA`, `PXD`, `PDB`) with source citation.
4. **Source Data & Custom Code**: Source Data table mapping to main/extended figures + public repository URL + immutable version tag/Zenodo DOI + OSI license (`MIT`, `Apache-2.0`, `BSD-3-Clause`).

## 3. Hard Compliance Rules & Software Submission Checklist

- **Privacy Hard Stop**: Never deposit identifiable human raw reads (`FASTQ/BAM/VCF`), PHI, or regulated human genetic resources into open repositories; require controlled-access repository + IRB ID + DAC contact & response timeline.
- **No Generic "Upon Reasonable Request"**: Flag as non-compliant unless backed by documented legal/ethical restriction + DAC contact.
- **Zero Fake Accessions**: Use `[GEO GSE###### TBD]`, `[HRA###### TBD]`, `[ZENODO DOI TBD]` until minted.
- **Software Submission Checklist** (mandatory for methods/computational papers):
  - [ ] Pinned runtime/environment manifest (`environment.yml`, `pyproject.toml`, `renv.lock`, or `Dockerfile`) with exact versions.
  - [ ] Open-source `LICENSE` file and `CITATION.cff` / Zenodo archived release DOI.
  - [ ] Minimal runnable demo dataset + expected output + documented runtime/hardware requirements.
  - [ ] Explicit random seeds for stochastic steps and zero hardcoded local paths, credentials, or PHI.
