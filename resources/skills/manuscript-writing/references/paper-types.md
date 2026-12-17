# Five Scientific Paper Types & Narrative Arcs

Load this reference when choosing the narrative arc for a manuscript (`manuscript-writing`) or adapting a paper into a talk (`paper-to-slides`). Record the selected type in `research_ledger.json` under `publishing.paper_type`.

## 1. Narrative Arc Routing Matrix

| `paper_type` | Core Question | Results Progression | Mandatory Proof Bar |
| --- | --- | --- | --- |
| **`discovery`** (Mechanistic / Biological) | *What phenomenon occurs and how does it work?* | Observation in primary system -> Orthogonal validation -> Perturbation / rescue mechanism -> Physiological or clinical relevance | Independent biological replicates (`n`), negative/rescue controls, calibrated causal verbs (`L1`–`L6`) |
| **`methods`** (Algorithm / Tool / Assay) | *What fails today and how does our method outperform?* | Problem & failure mode of existing tools -> Method architecture -> Systematic benchmark across diverse datasets -> Ablation & sensitivity -> Real-world biological/clinical case study | Leak-free benchmark splits, runtime/memory scaling, ablation study, open reproducible code |
| **`resource`** (Atlas / Cohort / Database) | *What gap in community data does this resource fill?* | Cohort/atlas scope & QC -> Structural/molecular taxonomy -> Cross-cohort comparability -> 2–3 showcase biological discoveries enabled by the resource | Strict QC metrics, FAIR deposition plan, clear access/reuse documentation |
| **`clinical`** (Trial / Cohort / Biomarker) | *Does the intervention or model improve clinical outcomes/decisions?* | Cohort/trial flow & baseline Table 1 -> Primary endpoint effect (`HR`/`OR`/`RD` + `95% CI`) -> Subgroup & sensitivity checks -> External validation / calibration & DCA | Pre-specified primary endpoint, EQUATOR checklist (`CONSORT 2025`, `STROBE`, `TRIPOD+AI`), absolute + relative risk |
| **`review`** (Systematic / Scoping / Perspective) | *What does the body of evidence actually support and where does it disagree?* | Explicit scope & search/inclusion criteria -> Thematic evidence synthesis -> Explicit contradiction & bias appraisal -> Open questions & testable agenda | PRISMA flow (for systematic reviews), transparent inclusion/exclusion, no cherry-picking |

## 2. Structural Pitfalls by Paper Type

- **`discovery` pitfall**: Overclaiming causality from observational correlation without perturbation/rescue.
- **`methods` pitfall**: Benchmarking only on synthetic data or tuning hyperparameters on test cohorts (data leakage).
- **`resource` pitfall**: Dumping descriptive catalogs without demonstrating a concrete downstream use case.
- **`clinical` pitfall**: Reporting relative risk or AUC alone without absolute event rates, calibration, or clinical utility.
- **`review` pitfall**: Listing papers chronologically ("Author A found X; Author B found Y") instead of synthesizing mechanisms and adjudicating conflicts.
