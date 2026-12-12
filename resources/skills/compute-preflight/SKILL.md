---
name: compute-preflight
description: "Probe local CPU cores, available RAM, free disk space, and GPU/MPS acceleration before launching heavy bioinformatics jobs (Nextflow pipelines, large single-cell .h5ad/.rds integration, spatial transcriptomics, metagenomics, or protein structure jobs). Returns deterministic thread count, memory ceiling, disk headroom check, and OOM risk warnings via sys_check_resources. Use for 资源预检, 内存检查, 线程配置, OOM 预防, compute preflight, hardware check."
license: MIT
metadata: {"version": "1.0.0", "category": "工作流与运维", "license": "MIT"}
phi:
  environment: phi:python@1
  attachTo:
    - main
  toolPrefix: sys
  scripts:
    - name: check_resources
      description: >-
        Zero-dependency cross-platform probe returning CPU cores, total/available
        RAM, free disk space, GPU/MPS availability, recommended_threads,
        max_memory_gb, disk_headroom_ok, and risk_warnings.
      run: [python, ./scripts/check_resources.py]
      args:
        type: object
        additionalProperties: false
        properties:
          work_dir:
            type: string
            format: input-path
            description: Working directory whose filesystem free space should be checked (default project root).
          workload_tier:
            type: string
            enum: [light, medium, heavy]
            description: Expected compute tier (light, medium, or heavy; default medium).
          input_size_mb:
            type: number
            minimum: 0
            description: Optional size in MB of the primary input dataset or FASTQ/matrix directory.
      approval: read
      output: ./schemas/check-resources-result.json
      timeoutSeconds: 30
---

# Compute Resource Preflight

Prevent mid-run OOM kills, thread oversubscription, and disk exhaustion by probing actual local hardware headroom before launching memory- or I/O-intensive bioinformatics analyses.

## When to Run `sys_check_resources`

Run `sys_check_resources` automatically before:
- Launching Nextflow pipelines (`launch-workflow`) or processing FASTQ / BAM directories `> 5 GB` (`workload_tier: "heavy"`).
- Loading or integrating single-cell or spatial matrices (`.h5ad`, `.rds`, `.h5`) `> 500 MB` (`workload_tier: "medium"` or `"heavy"`).
- Running metagenomics assembly/taxonomic profiling or local GPU/MPS structural inference.

## How to Apply the Result

1. Pass `recommended_threads` to worker/thread flags (`--cpus`, `n_jobs`, `workers`, Nextflow `--max_cpus`).
2. Pass `max_memory_gb` to memory caps (Nextflow `--max_memory`, Java `-Xmx`, R/Python chunk sizes).
3. If `disk_headroom_ok` is `false` or `risk_warnings` is non-empty, alert the user before starting the job and suggest backed/streaming mode (`backed='r'`), subsampling, or freeing disk space.
