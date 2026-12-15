---
name: metabolomics-annotation-pathway
description: >-
  Metabolite feature grouping, MS1/MS2 annotation, and pathway/lipid-class
  enrichment: 13C isotope, ESI pos/neg adduct & neutral-loss pseudospectrum
  grouping and exact-mass matching (MSI Level 3), MSP/MGF MS2 cosine library
  matching with mirror plots (MSI Level 2), on-demand Reactome ChEBI mapping
  download (CC0), and hypergeometric ORA, mummichog m/z permutation, and
  lipid-class enrichment.
phi:
  environment: plugin:metabolomics
  tools: ./tools.yaml
  attachTo:
    - Metabolomics
---

# Role & Scope

Translate statistically significant LC-MS features into putative metabolite annotations (with strict MSI/Schymanski confidence levels) and biological pathway or lipid-class enrichments. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard scripts directly from the plugin. Whenever you need custom adduct lists, custom lipid-class regexes, or custom pathway universes, copy the script + `../../../lib/_common.R` into `<project>/scripts/`, adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `mb_annotate.R` | `13C` isotope, ESI pos/neg adduct & neutral-loss grouping + optional exact-mass DB match (MSI Level 3) | [Usage](#mb_annotater) |
| `mb_ms2_match.R` | MSP/MGF MS/MS spectral library cosine matching + top mirror spectrum plot (MSI Level 2) | [Usage](#mb_ms2_matchr) |
| `mb_fetch_pathways.R` | On-demand download of open CC0 Reactome `ChEBI2Reactome` mappings (ask user consent first) | [Usage](#mb_fetch_pathwaysr) |
| `mb_pathway.R` | Pathway ORA (`ids`), mummichog m/z permutation (`masses`), or lipid-class enrichment (`lipid_class`) | [Usage](#mb_pathwayr) |
| `mb_isotope_tracing.R` | SIRM `13C`/`15N`/`2H` natural-abundance MID correction, Fractional Contribution & Welch flux-shift test | [Usage](#mb_isotope_tracingr) |

---

## `mb_annotate.R`

### When to Use
- Group co-eluting `13C` isotopes, ESI adducts (`[M+H]+`, `[M+Na]+`, `[M+NH4]+`, `[M+K]+` in positive mode; `[M-H]-`, `[M+Cl]-`, `[M+FA-H]-`, `[M+Hac-H]-` in negative mode), and neutral losses (`-H2O`, `-CO2`, `-NH3`) into pseudospectra (`pcgroup`).
- Optionally match against a user-supplied exact-mass compound database (`--compound_db`).
- Always report results as **MSI Level 3 (putative MS1 annotation)** — never as confirmed identifications.

### How to Use
```bash
Rscript ./scripts/mb_annotate.R \
  --input results/univariate/univariate_results.tsv \
  --polarity pos --ppm 10 --rt_tol 5 \
  --compound_db data/hmdb_masses.tsv \
  --output_dir results/annotation
```
Verify `ms1_annotations.tsv` (and `ms1_db_matches.tsv` if `--compound_db` was provided) in stdout JSON.

---

## `mb_ms2_match.R`

### When to Use
- Query MS/MS spectra (`.mgf` from `mb_xcms.R` or `.msp` from MS-DIAL/MZmine) and a user-supplied reference spectral library (`.msp`/`.mgf` from MassBank, MoNA, or GNPS) are available.
- Always report results as **MSI Level 2 (putative spectral library identification)**; Level 1 requires orthogonal RT + MS2 confirmation against an authentic standard.

### How to Use
```bash
Rscript ./scripts/mb_ms2_match.R \
  --query results/xcms/ms2_spectra.mgf \
  --library references/massbank_pos.msp \
  --precursor_ppm 10 --frag_ppm 20 --min_score 0.70 --min_matched_peaks 3 \
  --output_dir results/ms2
```
Verify `ms2_matches.tsv` and `ms2_top_mirror.png` in stdout JSON.

---

## `mb_fetch_pathways.R`

### When to Use
- No local pathway mapping file is provided and you need open CC0 Reactome `ChEBI` metabolite-to-pathway mappings.
- **Consent rule**: Inform the user of the download source (`reactome.org`, CC0 license, ~1–5 MB) and obtain approval before running.

### How to Use
```bash
Rscript ./scripts/mb_fetch_pathways.R \
  --species "Homo sapiens" --level lowest --id_style both \
  --output_dir references/pathways
```
Verify `reactome_chebi_pathways.tsv` and SHA-256 checksum in stdout JSON.

---

## `mb_pathway.R`

### When to Use
- `--mode ids`: Hypergeometric ORA on annotated metabolite IDs (`CHEBI`, `KEGG`, `HMDB`) with a user-supplied or Reactome `--mapping`.
- `--mode masses`: Mummichog-style permutation enrichment directly on unannotated `m/z` features using `--compound_db` + `--mapping`.
- `--mode lipid_class`: Lipid headgroup class over-representation (`PC`, `PE`, `TG`, `DG`, `Cer`, `SM`, `LPC`, `LPE`, `CL`, `CAR`, `CE`, `FA`, etc.) directly from a lipidomics univariate table (no external database required).

### How to Use
```bash
# ID-based pathway ORA
Rscript ./scripts/mb_pathway.R \
  --input results/univariate/univariate_results.tsv \
  --mode ids --mapping references/pathways/reactome_chebi_pathways.tsv \
  --id_col chebi_id --p_cutoff 0.05 \
  --output_dir results/pathway_ora

# Lipid-class enrichment (zero external DB)
Rscript ./scripts/mb_pathway.R \
  --input results/univariate/univariate_results.tsv \
  --mode lipid_class --id_col name --p_cutoff 0.05 \
  --output_dir results/lipid_enrichment
```
Verify `pathway_enrichment.tsv` and `pathway_dotplot.png` in stdout JSON.

---

## `mb_isotope_tracing.R`

### When to Use
- Stable Isotope-Resolved Metabolomics (SIRM) experiments using `13C`, `15N`, or `2H` tracers where raw isotopologue peak areas (`M+0`..`M+N`) require natural-abundance binomial matrix inversion (Fernandez 1996 / AccuCor 2017) before computing Mass Isotopologue Distributions (MID) and Fractional Contribution ($\text{FC} = \frac{1}{N}\sum k \cdot m_k$).

### How to Use
```bash
Rscript ./scripts/mb_isotope_tracing.R \
  --input data/isotopologues.tsv \
  --metadata data/sample_metadata.tsv \
  --metabolite_col metabolite --isotopologue_col isotopologue \
  --group_col condition --case Treated --control Control \
  --tracer 13C --correct_natural true --fdr 0.05 \
  --output_dir results/isotope_tracing
```
Verify `n_metabolites`, `n_significant`, `corrected_mid.tsv`, `fractional_contribution.tsv`, `flux_diff_results.tsv`, and `isotope_tracing_summary.png` in stdout JSON.

---

# Pitfalls & Troubleshooting

- **Conflating MSI Level 3 / Level 2 with Level 1**: Exact-mass matches (`mb_annotate.R`) suffer from structural isomers (e.g. leucine vs isoleucine, glucose vs fructose) and are strictly Level 3. MS2 library matches (`mb_ms2_match.R`) are Level 2. Never claim confirmed identification without authentic standard RT + MS2 validation.
- **Wrong `--polarity`**: Running `--polarity pos` on negative-mode data shifts every neutral mass estimate by ~2.0145 Da (`+H` vs `-H`), yielding 0 true database matches. Confirm ESI polarity before running `mb_annotate.R` or `mb_pathway.R --mode masses`.
- **ID namespace mismatch in `mb_pathway.R --mode ids`**: `CHEBI:15377` vs `15377` or `HMDB0000122` vs `C00031` will yield 0 overlaps. Check ID prefixes with `mb_inspect.R` first; `mb_fetch_pathways.R --id_style both` writes both `CHEBI:`-prefixed and bare numeric IDs.
