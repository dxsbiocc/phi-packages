---
name: compute-preflight
description: "Probe local CPU cores, available RAM, free disk space, and GPU/MPS acceleration before launching heavy bioinformatics jobs (Nextflow pipelines, large single-cell .h5ad/.rds integration, spatial transcriptomics, metagenomics, or protein structure jobs). Returns deterministic thread count, memory ceiling, disk headroom check, and OOM risk warnings via scripts/check_resources.py. Use for 资源预检, 内存检查, 线程配置, OOM 预防, compute preflight, hardware check."
license: MIT
metadata: {"version": "1.0.0", "category": "工作流与运维", "license": "MIT"}
phi:
  environment: phi:python@1
---

# Compute Resource Preflight

Prevent mid-run OOM kills, thread oversubscription, and disk exhaustion by probing actual local hardware headroom before launching memory- or I/O-intensive bioinformatics analyses.

## When to Run

Run `scripts/check_resources.py` via `skill_run` automatically before:
- Launching Nextflow pipelines (`launch-workflow`) or processing FASTQ / BAM directories `> 5 GB` (`--workload_tier heavy`).
- Loading or integrating single-cell or spatial matrices (`.h5ad`, `.rds`, `.h5`) `> 500 MB` (`--workload_tier medium` or `heavy`).
- Running metagenomics assembly/taxonomic profiling or local GPU/MPS structural inference.

## How to Run (`skill_run`)

```bash
python scripts/check_resources.py \
  --work_dir . \
  --workload_tier medium \
  --input_size_mb 1200
```

| Flag | Required | Default | Description |
| --- | --- | --- | --- |
| `--work_dir` | No | `.` | Working directory whose filesystem free space is checked |
| `--workload_tier` | No | `medium` | Expected compute tier: `light`, `medium`, or `heavy` |
| `--input_size_mb` | No | — | Optional primary input dataset/directory size in MB (`>= 0`) |

Returns a single JSON object on stdout (schema: [schemas/check-resources-result.json](schemas/check-resources-result.json)) containing `cpu_logical`, `cpu_physical`, `ram_total_gb`, `ram_available_gb`, `disk_free_gb`, `gpu_available`, `gpu_backend`, `recommended_threads`, `max_memory_gb`, `disk_headroom_ok`, and `risk_warnings`.

## How to Apply the Result

1. Pass `recommended_threads` to worker/thread flags (`--cpus`, `n_jobs`, `workers`, Nextflow `--max_cpus`).
2. Pass `max_memory_gb` to memory caps (Nextflow `--max_memory`, Java `-Xmx`, R/Python chunk sizes).
3. If `disk_headroom_ok` is `false` or `risk_warnings` is non-empty, alert the user before starting the job and suggest backed/streaming mode (`backed='r'`), subsampling, or freeing disk space.
