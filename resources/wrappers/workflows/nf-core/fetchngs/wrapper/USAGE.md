# nf-core/fetchngs

## Modes
- Public NGS retrieval: Provide `input` text file of SRA/ENA/GEO/DDBJ/BioProject accessions (one per line).
- Auto-samplesheet generation: Set `nf_core_pipeline` (e.g. `rnaseq`, `atacseq`, `sarek`) to emit a ready-to-run samplesheet for downstream nf-core workflows.
- Metadata-only dry run: Set `skip_download=true` to inspect study metadata before downloading large FASTQs.

## Built-in Flags
- Queries ENA/SRA APIs, downloads FASTQs with MD5 verification via `download_method` (`ftp`, `aspera`, `sratools`), and generates pipeline-ready CSVs.
- Writes verified FASTQs and `samplesheet.csv` into `outdir`.

## Common Pitfalls
- Requires outbound internet access on the compute node (will fail on air-gapped HPC compute nodes; run on a login/data-transfer node).
- When `nf_core_pipeline='rnaseq'`, `nf_core_rnaseq_strandedness` defaults to `auto`; verify strandedness before downstream runs.
- Large BioProjects can exceed local disk quota—check total size with `skip_download=true` first.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (100% Conda-capable).
- Low CPU/RAM requirement (2–4 CPUs, 8 GB RAM); bottleneck is network bandwidth and disk space.
