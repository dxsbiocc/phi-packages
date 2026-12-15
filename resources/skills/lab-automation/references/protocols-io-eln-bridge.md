# Dry-Wet Lab & ELN / protocols.io Standard Bridge

This reference defines pure-protocol, zero-hardware-driver bridge formats connecting computational design, automated liquid-handling scripts (Opentrons / PyLabRobot), Electronic Lab Notebooks (ELN: Benchling, RSpace, eLabFTW), **protocols.io** structured SOPs, and downstream Phi data-analysis / provenance tools.

## Contents

- [1. Zero-Hardware-Driver Boundary (Strict)](#1-zero-hardware-driver-boundary-strict)
- [2. protocols.io-Compatible Structured SOP Schema](#2-protocolsio-compatible-structured-sop-schema)
- [3. Dry-to-Wet & Wet-to-Dry Handoff Contract](#3-dry-to-wet--wet-to-dry-handoff-contract)
- [4. Deviation & Audit-Trail Rules](#4-deviation--audit-trail-rules)

## 1. Zero-Hardware-Driver Boundary (Strict)

- **Generate and audit only**: Emit structured SOPs (JSON + Markdown), plate maps (`plate_map.csv`), reagent fill tables (`reagent_fill.csv`), ELN run-record templates (`eln_run_record.json`), and static dry-run simulation checklists.
- **Never directly actuate physical instruments**: Do not import vendor USB/serial drivers, send live motion commands to robots, or issue unverified write calls to production LIMS/ELN servers. Every wet-lab execution remains under explicit human operator sign-off.

## 2. protocols.io-Compatible Structured SOP Schema

When a user requests an ELN-ready SOP or **protocols.io** export, emit both a human-readable Markdown SOP and a structured JSON payload (`protocol_sop.json`) aligned with protocols.io public protocol components:

```json
{
  "schema_version": "1.0.0",
  "standard": "protocols.io-compatible-sop",
  "title": "96-Well RT-qPCR Setup with Latin-Square Controls (OT-2)",
  "description": "Concise objective, assay type, and biological scope.",
  "version": "1.0.0",
  "license": "CC-BY-4.0",
  "doi": null,
  "before_start": [
    "Run opentrons_simulate on protocol.py and confirm zero warnings.",
    "Equilibrate frozen master mix on ice; centrifuge plates 1 min at 500 x g."
  ],
  "safety_warnings": [
    {
      "hazard_type": "chemical",
      "reagent": "DMSO (100% stock)",
      "precaution": "Wear nitrile gloves; keep final assay concentration <= 0.5% v/v."
    }
  ],
  "materials": [
    {
      "name": "2x SYBR Green qPCR Master Mix",
      "vendor": "[TBD]",
      "catalog_number": "[TBD]",
      "lot_number": "[OPERATOR_FILL]",
      "stock_concentration": "2x",
      "required_volume_ul": 1250,
      "dead_volume_and_overage_ul": 250,
      "storage_temp_c": -20
    }
  ],
  "equipment_and_labware": [
    {
      "role": "Liquid handler",
      "model": "Opentrons OT-2 (API 2.19)",
      "deck_slot": "deck",
      "labware_load_name": null
    },
    {
      "role": "Destination assay plate",
      "model": "Bio-Rad 96-Well PCR Plate",
      "deck_slot": "2",
      "labware_load_name": "biorad_96_wellplate_200ul_pcr"
    }
  ],
  "steps": [
    {
      "step_id": "S1",
      "section": "Reagent Preparation",
      "title": "Load master mix reservoir",
      "description": "Transfer 1,500 uL master mix (1,250 uL net + 250 uL overage) into trough A1 on Slot 1.",
      "duration_sec": 180,
      "temperature_c": 4,
      "volume_ul": 1500,
      "pipette_or_tool": "Manual P1000",
      "new_tip_policy": "always",
      "critical_checkpoint": "Verify no air bubbles at trough bottom before deck start.",
      "expected_outcome": "Meniscus covers full trough base with >= 15% reserve."
    }
  ],
  "linked_files": {
    "protocol_script": "protocol.py",
    "protocol_script_sha256": "<sha256_or_TBD>",
    "plate_map_csv": "plate_map.csv",
    "reagent_fill_csv": "reagent_fill.csv"
  }
}
```

### Mandatory SOP Completeness Checks

Before delivering a `protocol_sop.json` or Markdown SOP:
1. Every reagent referenced in `steps[]` appears in `materials[]` with explicit `required_volume_ul` and `dead_volume_and_overage_ul`.
2. Every hazardous, light-sensitive, or viscous reagent has a matching entry in `safety_warnings[]` or `before_start[]`.
3. Every time- or temperature-critical step records explicit numeric `duration_sec` and `temperature_c` (never vague `"briefly"` or `"room temp"` without a numeric range).
4. Operator-filled run fields (`lot_number`, `instrument_serial`, `operator`, `run_date`) use explicit `[OPERATOR_FILL]` placeholders rather than fabricated IDs.

## 3. Dry-to-Wet & Wet-to-Dry Handoff Contract

Bridge automated liquid-handling plans cleanly to bench execution and back into Phi statistical/bioinformatics workflows without manual re-keying.

### 3.1 Dry -> Wet: ELN Run Record Template (`eln_run_record.json`)

Emit an ELN run-record stub alongside every protocol so the bench scientist captures lot numbers, instrument state, and deviations in a machine-readable format:

```json
{
  "run_id": "RUN-YYYYMMDD-001",
  "protocol_title": "96-Well RT-qPCR Setup with Latin-Square Controls",
  "protocol_version": "1.0.0",
  "protocol_script_sha256": "<sha256>",
  "simulation_verified": {
    "command": "opentrons_simulate protocol.py",
    "passed": null,
    "verified_by": "[OPERATOR_FILL]"
  },
  "execution_metadata": {
    "operator": "[OPERATOR_FILL]",
    "run_date_iso": "[OPERATOR_FILL]",
    "instrument_serial": "[OPERATOR_FILL]",
    "ambient_temp_c": null,
    "tip_box_lots": ["[OPERATOR_FILL]"],
    "reagent_lots": {}
  },
  "deviations": [
    {
      "step_id": "S4",
      "affected_wells": ["C07"],
      "category": "pipetting_bubble | volume_adjustment | incubation_drift | skipped_well | other",
      "description": "[OPERATOR_FILL if any deviation occurred]",
      "recommended_qc_flag": "EXCLUDE_BUBBLE | FLAG_DRIFT | OK"
    }
  ],
  "outputs": {
    "plate_map_csv": "plate_map.csv",
    "raw_instrument_export": "[OPERATOR_FILL]",
    "raw_instrument_export_sha256": "[OPERATOR_FILL]"
  }
}
```

### 3.2 Wet -> Dry: Unified Plate-Map & QC Handoff Columns

Standardize `plate_map.csv` so downstream Phi tools ingest experimental metadata directly:

| Column | Required | Description & Downstream Consumer |
|---|---|---|
| `well_id` | Yes | Zero-padded or standard well coordinate (`A01`–`H12` / `A01`–`P24`). |
| `sample_id` | Yes | Biological unit identifier (donor/patient/line/clone) — never conflate with technical replicate. |
| `condition` | Yes | Treatment, vehicle (`DMSO_0.5pct`), positive control (`POS_CTRL`), or blank (`NTC` / `BLANK`). |
| `role` | Yes | Controlled vocabulary: `sample`, `vehicle`, `positive_control`, `negative_control`, `standard`, `moat`. |
| `concentration` | Conditional | Numeric concentration for dose-response, synergy, or standard curves (`NA` for blanks/moat). |
| `concentration_unit` | Conditional | Explicit unit (`uM`, `nM`, `ng/mL`, `copies/uL`). |
| `solvent_pct` | Conditional | Final solvent `% v/v` (e.g., `0.5` for DMSO) to audit solvent balance across arms. |
| `tech_replicate` | Yes | Technical replicate index (`1`, `2`, `3`) within `sample_id` x `condition`. |
| `block_id` | Recommended | Latin-square or randomized block index for spatial drift adjustment. |
| `qc_flag` | Yes | Propagated from `eln_run_record.json` `deviations[]` (`OK`, `EXCLUDE_BUBBLE`, `FLAG_DRIFT`, `SKIPPED`). |

### 3.3 Downstream Phi Integration Map

- **HTS Plate QC (`pharmacogenomics` -> `pgx_hts_qc`)**: Consumes `well_id`, `role`, `condition`, `concentration`, `block_id`, and `qc_flag` to compute $Z'$-factor, SSMD, and spatial `B-score` without misclassifying moat or flagged wells.
- **RT-qPCR Quantification (`wetlab-assay` -> `wa_qpcr_quant`)**: Consumes `well_id`, `sample_id`, `condition` (e.g., `NTC` for no-template controls), `role` (`negative_control` / `standard` / `sample`), `tech_replicate`, and `qc_flag` for $\Delta\Delta C_t$ and efficiency-corrected quantification.
- **Immunoassay Curve Fitting (`wetlab-assay` -> `wa_immunoassay_curve`)**: Consumes `well_id`, `condition` (e.g., `BLANK`), `role` (`standard` / `negative_control` / `sample`), `concentration`, `concentration_unit`, and `qc_flag` for 4PL/5PL calibration curves.
- **Research Provenance (`research-provenance`)**: Record `protocol_script_sha256`, `plate_map_csv` SHA-256, `raw_instrument_export_sha256`, and `eln_run_record.json` deviations in `research_ledger.json` so wet-lab deviations propagate transparently into final manuscript claims.

## 4. Deviation & Audit-Trail Rules

1. **Never silently omit failed wells**: Any well affected by a clogged tip, visible bubble, mis-dispense, or lid condensation MUST remain in `plate_map.csv` with a non-`OK` `qc_flag` and a matching entry in `eln_run_record.json` `deviations[]`.
2. **Preserve lot & version traceability**: When re-running a protocol with a new reagent lot or updated script, increment `protocol_version` and generate a new `run_id` rather than overwriting the prior ELN run record.
3. **Markdown ELN Export**: For ELNs that accept Markdown (Benchling, eLabFTW, RSpace, Obsidian), mirror `protocol_sop.json` into clean sections: `Header Metadata`, `Before Starting & Safety`, `Reagent & Volume Ledger`, `Numbered Procedure (with Checkpoints)`, `Plate Map Summary`, and `Operator Sign-Off & Deviations`.
