NCI Imaging Data Commons (IDC) is a cloud-based repository of publicly available cancer imaging data (radiology CT, MR, PET, and whole-slide digital pathology) hosted by the National Cancer Institute with harmonized DICOM metadata, AI segmentations, and clinical tables.

### Capabilities

- Discover public cancer imaging collections and derived analysis results by cancer type, imaging modality (`CT`, `MR`, `PT`, `SM`, `SEG`, `RTSTRUCT`), anatomical site, or collection ID.
- Ground filter values and inspect cohort counts, storage sizes, and attribute distributions before downloading DICOM files.
- Run read-only SQL metadata queries across IDC index tables (`index`, `collections_index`, `analysis_results_index`, modality indices, and clinical tables).
- Inspect per-collection data licenses (`CC BY`, `CC BY-NC` commercial-use restrictions), data provenance, and ready-to-use academic citations.
- Generate browser-based DICOM viewer URLs and `SeriesInstanceUID` cohort manifests for downstream download via `idc-index` or public S3/GCS buckets.

### Research & Workflow Use Cases

- Assemble modality- and anatomy-filtered radiology or digital pathology cohorts for AI training, radiomics, or multimodal oncology studies.
- Pair cancer imaging series with matched TCGA/CPTAC/clinical cohort metadata and genomics/transcriptomics datasets.
- Audit licensing compatibility (commercial vs non-commercial `CC BY-NC` subsets) and provenance before redistributing or training models on public DICOM data.
- Generate standardized citations and persistent viewer links for manuscripts and reproducible research notebooks.

### Usage Notes

- No sign-in or API key is required to query the hosted NCI IDC Streamable HTTP MCP server (`https://api.imaging.datacommons.cancer.gov/mcp`).
- The MCP server handles discovery, metadata queries, cohort building, licenses, and citations; for downloading DICOM image files or local pixel/tiling analysis, pair it with the `imaging-data-commons` skill (`idc-index` or direct public S3/GCS access).
- Homepage: [NCI Imaging Data Commons](https://portal.imaging.datacommons.cancer.gov/). Upstream skill & docs: [imaging-data-commons-skill](https://github.com/ImagingDataCommons/imaging-data-commons-skill). Citation: Fedorov et al., *RadioGraphics* 43(12), 2023 (`https://doi.org/10.1148/rg.230180`).
