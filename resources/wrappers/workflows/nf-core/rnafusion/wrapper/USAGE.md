# nf-core/rnafusion

## Modes
- Multi-caller fusion detection: Provide `input` CSV and select comma-separated `tools` (e.g. `arriba,starfusion,fusioncatcher,squid`).
- Fast clinical preset: Run `tools='arriba,starfusion'` for high sensitivity/specificity with manageable runtime.

## Built-in Flags
- Runs selected RNA fusion callers, aggregates consensus calls via Fusion-Report/FusionInspector, and generates HTML/MultiQC reports.
- Publishes per-caller and merged fusion TSVs plus visualization PDFs in `outdir`.

## Common Pitfalls
- Each caller requires pre-built reference databases under `genomes_base` (CTAT resource lib for STAR-Fusion, Arriba blacklist/protein domains, FusionCatcher DB).
- Only GRCh38/GRCh37 human references are supported out of the box by most fusion caller databases.
- STAR-Fusion and Arriba require >= 40–64 GB RAM for human STAR alignment.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles (100% Conda-capable).
- Allocate >= 48–64 GB RAM and fast local scratch for STAR-Fusion.
