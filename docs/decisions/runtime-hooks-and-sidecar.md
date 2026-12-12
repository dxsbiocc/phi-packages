# ADR: Phi Runtime Hooks and Interactive Sidecar Protocol (Draft)

- **Status**: Proposed (Draft)
- **Date**: 2026-12-12
- **Scope**: Phi Desktop / Agent Runtime and the `phi-packages` plugin ecosystem

## 1. Context and Goals

`phi-packages` already provides deterministic parameter validation, secret redaction, and resource-budget guards via `phikit`, `compute-preflight`, and the MCP Runtime. However, two platform-level capabilities in multi-step bioinformatics workflows belong in the Phi runtime contract rather than ad-hoc prompt instructions inside individual skills:

1. **Automatic Provenance**: Every tool invocation, file read/write, and external query should emit an append-only lineage record without relying on manual bookkeeping.
2. **Heavy Interactive Views (Sidecar)**: 3D protein structures (PDBe Mol*), single-cell embeddings, spatial tissue overlays, and genome tracks cannot be fully explored via static PNGs alone and need a sandboxed local Sidecar protocol.

## 2. Decision 1: `PostToolUse` Automatic Provenance Hook

### 2.1 Trigger and Storage Path

After every tool call completes (shell commands, Python/R scripts, and MCP tool invocations), the Phi runtime triggers a `PostToolUse` hook and appends one structured JSON line to:

```text
.phi/audit_lineage.jsonl
```

### 2.2 Lineage Record Schema

```json
{
  "schema_version": "1.0",
  "timestamp_utc": "2026-12-12T08:00:00Z",
  "session_id": "sess_01",
  "tool_name": "mcp:protein-structure/alphafold_get_prediction",
  "status": "ok",
  "duration_ms": 412,
  "inputs_redacted": { "uniprot_accession": "P04637" },
  "input_files": [
    { "path": "data/query.pdb", "size_bytes": 148200, "sha256": "..." }
  ],
  "output_files": [
    { "path": "results/summary.tsv", "size_bytes": 4210, "sha256": "..." }
  ],
  "environment": { "platform": "darwin-arm64", "plugin": "protein-design" }
}
```

### 2.3 Security and Performance Guardrails

- **Redact before persistence**: All `inputs_redacted`, error excerpts, and environment references must pass through isomorphic secret redaction (`redactSecrets` in TypeScript / `phikit.redact.redact_secrets` in Python) before writing to `.phi/audit_lineage.jsonl`; raw API keys, Bearer tokens, and passwords are never persisted.
- **Streaming SHA-256 with size cap**: File hashing must stream in chunks. Files larger than `PHI_HASH_MAX_BYTES` (default `536870912`, 512 MiB) skip full hashing and record `"sha256": null, "hash_skipped_reason": "exceeds_max_bytes"` so large BAM/FASTQ/H5AD files never stall execution.
- **Fault isolation**: Hook I/O failures log a redacted stderr warning and never abort the primary tool response.

## 3. Decision 2: Interactive `Sidecar` Protocol

### 3.1 Manifest Contract (`sidecar.json`)

Plugins or tools producing interactive views write a `sidecar.json` manifest in the output directory, which Phi Desktop detects and renders in a sandboxed side panel:

```json
{
  "schema_version": "1.0",
  "viewer_type": "pdbe-molstar",
  "title": "TP53 AlphaFold Structure (P04637)",
  "primary_asset": {
    "path": "structures/AF-P04637-F1-model_v4.cif",
    "format": "mmcif",
    "sha256": "..."
  },
  "overlays": [
    { "type": "plddt_confidence", "source": "structures/AF-P04637-F1-confidence_v4.json" }
  ],
  "fallback_static_preview": "figures/tp53_structure.png",
  "readonly": true
}
```

### 3.2 Initial Viewer Types

| `viewer_type` | Primary Use Case | Underlying Asset Formats | Static Fallback |
| --- | --- | --- | --- |
| `pdbe-molstar` | 3D protein structures, binding pockets, structural alignments | `.cif`, `.pdb`, `.bcif` | Rendered PNG |
| `single-cell-explorer` | UMAP/t-SNE embeddings and gene-expression overlays | `.h5ad` indexed slice / `.parquet` | Static UMAP PNG |
| `spatial-viewer` | Spatial transcriptomics tissue images and expression heatmaps | OME-TIFF / `.zarr` + coordinate table | Static tissue overlay PNG |
| `genome-tracks` | Non-coding regulatory intervals, cCREs, and conservation tracks | `.bed`, `.bigWig`, `.vcf.gz` | Static track PNG |

### 3.3 Security Boundaries

- **Local read-only sandbox**: Viewers may only read workspace-relative paths explicitly declared in `sidecar.json`, rejecting `..` path traversal and arbitrary remote script execution.
- **Graceful headless fallback**: In CLI or headless environments, tools must still emit `fallback_static_preview` or structured summary tables so workflows remain complete without a GUI.

## 4. Rollout Plan

1. Implement the `PostToolUse` listener and `.phi/audit_lineage.jsonl` rotation policy in the Phi Desktop runtime repository.
2. Add `sidecar.json` schema validation tests to `phi-packages`.
3. Enable `pdbe-molstar` and `single-cell-explorer` manifest emission first in `protein-structure` and `single-cell` workflows.
