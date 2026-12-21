---
name: crispr-editing-quant
description: >-
  Quantify CRISPR amplicon editing outcomes (NHEJ indels, frameshift fraction,
  HDR efficiency, and base-editing C>T/A>G bystander windows) from CRISPResso2
  allele frequency tables or aligned read summaries.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - Crispr
---

# Role & Scope

Quantify CRISPR amplicon editing outcomes (NHEJ indels, frameshift fraction, HDR efficiency, and base-editing C>T/A>G bystander windows) from CRISPResso2 allele frequency tables or aligned read summaries. Full CLI flags and defaults live in [tools.yaml](tools.yaml). Raw targeted-amplicon FASTQ alignment, optional UMI consensus, and clonality quantification belong in the upstream `nf-core/workflows/crisprseq` v2.3.0 wrapper (`--analysis targeted`; fetch public cohorts via `local/modules/sra-fastq-fetch --target_pipeline crisprseq`).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `crispr_editing_quant.py` | Quantify post-editing outcomes (frameshift/in-frame indels, HDR, base-editing & bystander rates) from amplicon or CRISPResso2 tables | [Usage](#crispr_editing_quantpy) |

---

## `crispr_editing_quant.py`

### When to Use
- Quantify post-editing genome modification outcomes from raw amplicon allele tables/FASTAs or nf-core/modules/crispresso2 allele frequency tables, distinguishing Unmodified WT, productive Frameshift Indel KO, In-frame Indel, Pure Substitution, clean HDR, and Imperfect HDR, plus indel size spectrum and protospacer CBE/ABE target vs bystander rates.

### How to Use
```bash
python ./scripts/crispr_editing_quant.py \
  --amplicon_seq <amplicon_seq> \
  --guide_seq <guide_seq> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

# Pitfalls & Troubleshooting

- **Amplicon alignment & guide-window bounds**: Always verify `--amplicon_seq` and `--guide_seq` match the sequenced strand; a reverse-complement mismatch silently shifts cut-site coordinates and undercounts indels.
- **Base-editing bystander & indel byproducts**: In CBE/ABE modes, inspect both `max_be_target_conversion_pct` and `be_bystander_edit_pct` alongside `indel_byproduct_pct`—high target conversion with high bystander edits may alter unintended amino acids.
- **Imperfect HDR vs clean HDR**: Distinguish exact HDR (`hdr_pct`) from imperfect HDR (`imperfect_hdr_pct`, HDR SNVs accompanied by NHEJ indels) and verify read depth (`total_reads >= 1000`) before comparing conditions.
