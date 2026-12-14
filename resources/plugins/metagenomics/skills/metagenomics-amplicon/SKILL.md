---
name: metagenomics-amplicon
description: >-
  Downstream phylogenetic and community analysis for 16S/ITS amplicon ASV
  tables and rooted phylogenetic trees exported from nf-core/ampliseq or
  QIIME 2/DADA2: exact Weighted and Unweighted UniFrac beta diversity,
  PCoA ordination, PERMANOVA and PERMDISP dispersion testing, plus hand-off
  guidance to metagenomics-profiling (mg_rarefaction, mg_differential,
  mg_network, mg_plot) and paired 16S + shotgun studies. Use for 16S, ITS,
  amplicon, ASV, UniFrac, DADA2, QIIME 2, or ampliseq downstream analysis.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - Metagenomics
---

# Role & Scope

Bridge upstream 16S/ITS amplicon processing (`nf-core/ampliseq` or QIIME 2/DADA2 exports) with exact phylogenetic beta diversity (**Weighted & Unweighted UniFrac**) and the shared downstream tools in `metagenomics-profiling` (`mg_rarefaction`, `mg_diversity`, `mg_differential`, `mg_multivariable`, `mg_network`, `mg_classify`, `mg_plot`). Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard steps directly from the plugin. When custom logic is needed, copy the script and `../../../lib/_common.py` into `<project>/scripts/`, adapt the copy, and never edit plugin files.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `amplicon_unifrac.py` | Exact Normalized Weighted & Unweighted UniFrac distance matrices, PCoA, PERMANOVA & PERMDISP | [Usage](#amplicon_unifracpy) |

---

## `amplicon_unifrac.py`

### When to Use
- Inputs are an ASV/OTU × sample count matrix and a **rooted** Newick phylogenetic tree exported from `nf-core/ampliseq` or QIIME 2/DADA2.
- Aligns ASV identifiers strictly with tree tip labels (`n_asvs_matched`) and computes both Weighted and Unweighted UniFrac matrices, plus PCoA, PERMANOVA, and PERMDISP on `--metric`.

### How to Use
```bash
python ./scripts/amplicon_unifrac.py \
  --asv_table data/asv_counts.tsv \
  --tree data/rooted_tree.nwk \
  --metric weighted \
  --metadata data/metadata.tsv --group_col group \
  --permutations 999 --seed 12345 \
  --output_dir results/unifrac
```
Verify `n_asvs_matched`, `permanova`, `permdisp`, `weighted-unifrac.tsv`, `unweighted-unifrac.tsv`, and the PCoA figure in stdout JSON. Hand the ASV/genus count matrix to `metagenomics-profiling` for rarefaction, differential abundance, networks, and composition plots.

---

# Pitfalls & Troubleshooting

1. **Hypervariable-region classifier mismatch**: Verify the sequenced region (e.g. V3–V4 vs V4 vs full-length 16S) before running `nf-core/ampliseq` or QIIME 2 taxonomy assignment; a V4-only classifier applied to V3–V4 reads silently distorts genus abundances.
2. **Strict ID alignment**: Never merge ASV tables by row position; check `n_asvs_matched` in stdout JSON to ensure ASV IDs match tree tips.
3. **Rooted tree required**: UniFrac depends on root placement; supply a midpoint-rooted or outgroup-rooted tree (e.g. `rooted-tree.nwk`).
4. **Paired 16S + shotgun cohorts**: Keep 16S ASV/genus matrices and shotgun species matrices separate and compare ecological conclusions rather than merging counts across assays.
