Drug Chemistry connects to the EMBL-EBI ChEMBL REST API and openFDA (`api.fda.gov`) to search bioactive small molecules, physicochemical descriptors, IC50/Ki/Kd assay bioactivities, target mechanisms of action, FDA-approved drug labels, and FAERS spontaneous adverse event reports.

### Capabilities

- Search ChEMBL compounds by name, synonym, or SMILES/InChIKey and inspect molecule properties (MW, ALogP, PSA, Ro5).
- Query ChEMBL quantitative bioactivities (IC50, Ki, Kd, EC50) and curated drug-target mechanisms of action.
- Search FDA prescription drug labeling (indications, boxed warnings, contraindications, adverse reactions).
- Summarize openFDA FAERS spontaneous adverse event reaction counts with reporting-volume caveats.

### Tools

| Tool | Description |
| --- | --- |
| `usage_terms` | Return usage terms, licenses, and FAERS reporting caveats for ChEMBL and openFDA. |
| `chembl_search_molecules` | Search ChEMBL compounds by preferred name, synonym, or identifier. |
| `chembl_get_molecule` | Retrieve molecular structures, Ro5 descriptors, and clinical phase for a ChEMBL ID. |
| `chembl_get_activities` | Retrieve IC50/Ki/Kd/EC50 bioactivity records by molecule or target ChEMBL ID. |
| `chembl_get_mechanisms` | Retrieve curated mechanism-of-action and target annotations for a ChEMBL molecule. |
| `openfda_search_labels` | Search FDA prescription drug labels for indications, warnings, and dosing context. |
| `openfda_adverse_events` | Query FAERS adverse event reaction counts for a drug name. |

### Usage Notes

- No sign-in or API key is required. Hosted read-only by [Phi Packages](https://github.com/dxsbiocc/phi-packages).
- FAERS counts reflect spontaneous reporting volume rather than true population incidence rates.
