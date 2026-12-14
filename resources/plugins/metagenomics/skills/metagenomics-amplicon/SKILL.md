---
name: metagenomics-amplicon
description: >-
  Downstream phylogenetic beta diversity for 16S/18S/ITS amplicon ASV tables
  and rooted trees exported from nf-core/ampliseq or QIIME 2/DADA2: exact
  Weighted, Unweighted, and Generalized UniFrac (GUniFrac + ape), PCoA,
  vegan::adonis2 PERMANOVA, and betadisper PERMDISP.
phi:
  environment: plugin:metagenomics
  tools: ./tools.yaml
  attachTo:
    - Metagenomics
---

# Role & Scope

Perform downstream phylogenetic beta diversity (**Weighted, Unweighted, and Generalized UniFrac** via `GUniFrac` + `ape` + `vegan`) on ASV tables and rooted phylogenetic trees, then hand ASV/genus matrices to `metagenomics-profiling` (`mg_decontam.R`, `mg_diversity.R`, `mg_differential.R`, `mg_network.R`, `mg_plot.R`). Full CLI flags live in [tools.yaml](tools.yaml).

> **Heavy Upstream Boundary (Use Wrappers)**: Raw 16S/ITS FASTQ primer trimming, DADA2/Deblur denoising, chimera removal, taxonomy classification, and phylogenetic tree construction must run through **`nf-core/workflows/ampliseq`** (documented in `metagenomics-workflow`), not inside this plugin.

**Workspace rule**: Run `mg_unifrac.R` directly from the plugin for standard UniFrac analysis. For custom tree pruning or multi-covariate UniFrac `adonis2`, copy `scripts/mg_unifrac.R` + `../../lib/_common.R` into `<project>/scripts/`, adapt it, and run the workspace copy. Never edit plugin files.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `mg_unifrac.R` | Exact Weighted, Unweighted & Generalized UniFrac (`GUniFrac`), PCoA, `adonis2` & `betadisper` | [Usage](#mg_unifracr) |

---

## `mg_unifrac.R`

### When to Use
- Inputs are an ASV/OTU × sample count matrix and a rooted Newick tree (`.nwk`/`.tre`) exported from `nf-core/ampliseq` or QIIME 2/DADA2.

### How to Use
```bash
Rscript ./scripts/mg_unifrac.R \
  --asv_table data/asv_counts.tsv \
  --tree data/rooted_tree.nwk \
  --metric weighted \
  --metadata data/samples.tsv --group_col group \
  --permutations 999 \
  --output_dir results/unifrac
```

---

# Pitfalls & Troubleshooting

- **Strict ASV-to-tip matching**: Check `n_asvs_matched` in stdout JSON; ID mismatches silently drop phylogenetic signal.
- **Hypervariable region mismatch**: Ensure the upstream `nf-core/ampliseq` classifier matches the sequenced 16S region (e.g. V3–V4 vs V4).
- **Paired 16S + shotgun cohorts**: Keep 16S ASV/genus matrices and shotgun species matrices separate and compare ecological conclusions rather than merging counts.
