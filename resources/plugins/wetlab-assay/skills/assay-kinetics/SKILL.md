---
name: assay-kinetics
description: >-
  Fit Michaelis-Menten, Hill, and substrate-inhibition enzyme kinetics
  (`Vmax`, `Km`, `kcat`, `nH`) and saturation/competitive ligand-binding
  curves (`Kd`, `Bmax`, `Ki` via Cheng-Prusoff).
phi:
  environment: phi:base@1
  tools: ./tools.yaml
  attachTo:
    - WetlabAssay
---

# Role & Scope

Fit Michaelis-Menten, Hill, and substrate-inhibition enzyme kinetics (`Vmax`, `Km`, `kcat`, `nH`) and saturation/competitive ligand-binding curves (`Kd`, `Bmax`, `Ki` via Cheng-Prusoff). Full CLI flags and defaults live in [tools.yaml](tools.yaml).

**Workspace rule**: Run standard analysis steps directly from the plugin to avoid extra copy overhead. Whenever you need custom logic or standalone reproducible project scripts, copy the script + `../../../lib/_common.py` into `<project>/scripts/` (`cp <skill_dir>/scripts/<script>.py <skill_dir>/../../../lib/_common.py <project>/scripts/`), adapt it, and run the workspace copy. Never edit files inside the plugin directory.

# Tools

| Tool | Purpose | Jump |
| --- | --- | --- |
| `wa_enzyme_kinetics.py` | Fit Michaelis-Menten, Hill, substrate-inhibition, and competitive/uncompetitive/mixed inhibition models via AICc comparison | [Usage](#wa_enzyme_kineticspy) |
| `wa_binding_kinetics.py` | Fit SPR/BLI 1:1 Langmuir association/dissociation kinetics (k_on, k_off, K_D) and steady-state isotherms with R_max diagnostics | [Usage](#wa_binding_kineticspy) |

---

## `wa_enzyme_kinetics.py`

### When to Use
- Steady-state Michaelis-Menten and Hill enzyme kinetics, optional progress-curve initial-velocity (v0) extraction, AICc-ranked global reversible inhibitor mechanism discrimination (Competitive, Uncompetitive, Noncompetitive, Mixed), kcat/Km, and Cheng-Prusoff Ki.

### How to Use
```bash
python ./scripts/wa_enzyme_kinetics.py \
  --kinetics_data <kinetics_data> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

## `wa_binding_kinetics.py`

### When to Use
- Global 1:1 Langmuir SPR/BLI binding kinetics (kon, koff, KD, t1/2, Rmax) across multi-concentration sensorgrams with reduced chi^2, mass-transport and slow-off-rate diagnostics, and steady-state equilibrium KD_eq isotherm cross-validation.

### How to Use
```bash
python ./scripts/wa_binding_kinetics.py \
  --sensorgrams <sensorgrams> \
  --output_dir <output_dir>
```
Verify the structured JSON output on stdout and inspect generated tables, figures, and artifact descriptors before proceeding.

---

# Pitfalls & Troubleshooting

- **Steady-state & initial-velocity assumptions**: Michaelis-Menten and inhibition fits assume initial linear velocity (`[S] >> [E]`, `<10%` substrate depletion); validate progress-curve linearity before interpreting `K_m` and `V_max`.
- **Inhibition mechanism selection via AICc**: Compare competitive, uncompetitive, non-competitive, and mixed inhibition models using `AICc` and Akaike weights rather than visual Lineweaver-Burk plots, which distort low-`[S]` error.
- **SPR/BLI mass-transport & `R_max` diagnostics**: In `wa_binding_kinetics.py`, verify 1:1 Langmuir residuals are random, `k_off` shows measurable decay during dissociation, and fitted `R_max` is physically consistent with ligand immobilization level.
