---
name: germline-structural-pgx
description: >-
  Integrate germline CNV/SV calls with SNV/indel candidates (including
  compound heterozygotes and ACMG/ClinGen dosage sensitivity) and call CPIC
  pharmacogenomic star alleles and metabolizer phenotypes.
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - ClinicalGermline
---

# Role & Scope

Integrate germline CNV/SV calls with SNV/indel candidates (including compound heterozygotes and ACMG/ClinGen dosage sensitivity) and call CPIC pharmacogenomic star alleles and metabolizer phenotypes. Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `germ_cnv_sv_integrate.py` | Score germline CNV/SV calls under ClinGen/ACMG 2020 dosage criteria and detect compound-heterozygous SNV+DEL pairs | [Usage](#germ_cnv_sv_integratepy) |
| `germ_pgx_star_allele.py` | Resolve CPIC star-allele diplotypes, Activity Scores, metabolizer phenotypes, and CPIC Level A prescribing alerts | [Usage](#germ_pgx_star_allelepy) |
| `germ_roh_upd.py` | Detect autosomal Runs of Homozygosity (ROH, F_ROH) and audit trio VCFs per chromosome for maternal/paternal Uniparental Disomy (UPD) | [Usage](#germ_roh_updpy) |
| `germ_mtdna_heteroplasmy.py` | Audit mitochondrial DNA (chrM/MT) heteroplasmy, MITOMAP Confirmed Pathogenic variants, and trio maternal transmission | [Usage](#germ_mtdna_heteroplasmypy) |
| `germ_roh_upd.py` | Detect autosomal Runs of Homozygosity (ROH, F_ROH) and audit trio VCFs per chromosome for maternal/paternal Uniparental Disomy (UPD) | [Usage](#germ_roh_updpy) |
| `germ_roh_upd.py` | Detect autosomal Runs of Homozygosity (ROH, F_ROH) and audit trio VCFs per chromosome for maternal/paternal Uniparental Disomy (UPD) | [Usage](#germ_roh_updpy) |
| `germ_roh_upd.py` | Detect autosomal Runs of Homozygosity (ROH, F_ROH) and audit trio VCFs per chromosome for maternal/paternal Uniparental Disomy (UPD) | [Usage](#germ_roh_updpy) |
| `germ_roh_upd.py` | Detect autosomal Runs of Homozygosity (ROH, F_ROH) and audit trio VCFs per chromosome for maternal/paternal Uniparental Disomy (UPD) | [Usage](#germ_roh_updpy) |

---

## `germ_cnv_sv_integrate.py`

### When to Use
- Score germline CNV/SV calls (DEL, DUP, INV, BND) using ClinGen/ACMG 2020 Riggs dosage-sensitivity criteria and cross-reference rare coding SNVs to uncover trans-acting SNV + exon-DEL compound heterozygotes.

### How to Use
```bash
python ./scripts/germ_cnv_sv_integrate.py \
  --sv_calls <sv_calls> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `germ_pgx_star_allele.py`

### When to Use
- Resolve CPIC star-allele diplotypes, Activity Scores, metabolizer and transporter phenotypes, and CPIC Level A clinical dosing alerts across CYP2C19, CYP2D6, CYP2C9, VKORC1, SLCO1B1, DPYD, TPMT, NUDT15, and UGT1A1 from pre-called diplotypes or rsID/VCF genotypes.

### How to Use
```bash
python ./scripts/germ_pgx_star_allele.py \
  --genotypes <genotypes> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

# Pitfalls & Troubleshooting

- Short-read VCF-based star-allele calling cannot reliably resolve complex CYP2D6 hybrid/deletion/duplication structural haplotypes without dedicated copy-number/long-read confirmation.
- Verify exact coordinate build consistency between SNV and CNV/SV callsets before compound-het matching.
