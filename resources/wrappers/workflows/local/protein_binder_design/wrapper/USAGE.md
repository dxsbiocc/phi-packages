# Protein Binder Design Pipeline

## Modes
- `predictor='boltz'` (default): RFdiffusion3 backbone generation -> ProteinMPNN sequence design -> Boltz-2 structure/affinity validation.
- `predictor='af3'`: Uses AlphaFold3 (`af3_model_dir` required) instead of Boltz-2 for complex structure validation.
- Small-molecule binder mode: Supply `ligand` (CCD/SMILES/SDF) alongside `input_structure` and `contig`.

## Built-in Flags
- Chains RFdiffusion3, ProteinMPNN, and Boltz-2/AF3 automatically with standardized intermediate PDB/FASTA handoff.
- Publishes ranked design PDBs, confidence metrics (`ipTM`, `pLDDT`, `PAE`), and summary tables into `outdir`.

## Common Pitfalls
- Model weight directories (`rfd3_weights_dir`, `mpnn_weights_dir`, `boltz_cache_dir` or `af3_model_dir`) must be pre-staged on the host.
- Invalid `contig` syntax (e.g. overlapping residue ranges or missing chain IDs) causes RFdiffusion3 to fail immediately.
- GPU nodes are required for practical throughput; CPU fallback is orders of magnitude slower.

## Runtime
- Supports `singularity`, `docker`, and `conda` profiles; GPU acceleration requires `--nv` / `--gpus all` on the compute host.
- All weight directories should be mounted read-only into containers.
