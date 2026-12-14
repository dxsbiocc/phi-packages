---
name: methylation-annotation
description: >-
  Annotate Differentially Methylated Regions (DMRs) or Cytosines (DMCs) against
  a reference GTF/GFF3 (Promoter, GeneBody, Downstream, Distal_Intergenic +
  nearest gene symbol and signed TSS distance) and optional CpG Island BED
  (Island, Shore, Shelf, OpenSea), with optional hypergeometric GMT ORA against
  the assayed CpG gene universe. Use after methylation-dmr.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - Methylation
---

# Role & Scope

Map called DMRs or coordinate-bearing DMCs onto genomic features (`Promoter`, `GeneBody`, `Downstream`, `Distal_Intergenic`), CpG island contexts (`Island`, `Shore`, `Shelf`, `OpenSea`), nearest gene symbols, and optional target-gene pathway over-representation analysis (ORA). Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run `meth_annotate.py` directly from the plugin for standard GTF + CpG Island + GMT annotation. If you need custom enhancer BED overlays or custom promoter definitions in standalone project scripts, copy `scripts/meth_annotate.py` + `../../../lib/_common.py` into `<project>/scripts/`, adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `meth_annotate.py` | GTF/GFF3 genomic feature & TSS annotation, CpG Island context classification, and assayed-universe GMT ORA | [Usage](#meth_annotatepy) |

---

## `meth_annotate.py`

### When to Use
- Run on `dmr_regions.tsv` (preferred) or coordinate-bearing `dmc_results.tsv` from `methylation-dmr`.
- Always pass `--all_tested_table results/dmr/dmc_results.tsv` whenever `--gmt` is supplied so the ORA background universe matches the assayed CpG gene set rather than the full GTF genome.

### How to Use
```bash
python ./scripts/meth_annotate.py \
  --input results/dmr/dmr_regions.tsv \
  --gtf ref/genes.gtf.gz \
  --cpg_islands ref/cpg_islands.bed \
  --gmt ref/hallmark.gmt \
  --all_tested_table results/dmr/dmc_results.tsv \
  --output_dir results/annotation
```
Verify `genomic_feature_counts`, `cpg_island_context_counts`, `ora_summary`, `annotated_methylation.tsv`, and `meth-genomic-context.png` in stdout JSON.

---

# Pitfalls & Troubleshooting

- **CpG-density bias in methylation ORA**: Genes with dense CpG-island promoters have a higher prior probability of containing a DMC (Geeleher et al., 2013). Always supply `--all_tested_table` for the assayed gene universe and note Wallenius non-central hypergeometric (`missMethyl`/`gometh`) sensitivity when probe-count bias is severe.
- **Promoter vs gene-body polarity**: Distinguish `Promoter` (`Island`/`Shore`) hypermethylation (classically repressive) from `GeneBody` hypermethylation (frequently positively correlated with active transcription) when interpreting target genes.
- **Chromosome naming (`chr17` vs `17`)**: `meth_annotate.py` automatically reconciles `chr` prefix mismatches between input coordinates and GTF gene records.
