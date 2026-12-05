#!/usr/bin/env python3
"""Zero-cold-start in-memory chain runner for scanpy-workflow (sc_py_run_chain).

Executes multiple steps from assets/fragments/*.py inside a single Python process,
eliminating repeated interpreter startup and intermediate .h5ad serialization I/O.
Resolves step dependencies and parameter defaults from assets/steps.json so the
chain stays strictly isomorphic to step-by-step tools and rendered notebooks.
"""
from __future__ import annotations

import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _common import (
    emit,
    fail,
    flag_bool,
    flag_int,
    flag_req,
    flag_str,
    flag_vec,
    info,
    parse_flags,
    script_dir,
    sorted_levels,
    write_object,
)
from _fragments import run_fragments


def load_steps_registry() -> dict:
    path = os.path.join(script_dir(), "..", "assets", "steps.json")
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def resolve_steps(registry: dict, requested: list[str], include_save: bool) -> list[str]:
    step_order = [s["id"] for s in registry["steps"]]
    req_map = {s["id"]: list(s.get("requires", [])) for s in registry["steps"]}
    valid = set(step_order)
    unknown = [s for s in requested if s not in valid]
    if unknown:
        fail("unknown step(s): " + ", ".join(unknown))

    needed: set[str] = set()

    def _visit(sid: str) -> None:
        if sid in needed:
            return
        needed.add(sid)
        for dep in req_map.get(sid, []):
            _visit(dep)

    for sid in requested:
        _visit(sid)

    ordered = [s for s in step_order if s in needed and s != "save"]
    if include_save and "save" in valid:
        ordered.append("save")
    return ordered


def build_namespace(
    registry: dict,
    input_path: str,
    output: str | None,
    figures_dir: str | None,
    tables_dir: str | None,
    seed: int,
    config_overrides: dict,
) -> dict:
    params = {k: v.get("default") for k, v in registry.get("parameters", {}).items()}
    params.update(config_overrides)

    # Normalize resolution to list[float] as expected by cluster.py fragment
    res = params.get("resolution", [0.8])
    if isinstance(res, (int, float)):
        params["resolution"] = [float(res)]
    elif isinstance(res, list):
        params["resolution"] = [float(x) for x in res]

    params["data_path"] = input_path
    params["output_object"] = output
    params["figures_dir"] = figures_dir if figures_dir is not None else params.get("figures_dir")
    params["tables_dir"] = tables_dir if tables_dir is not None else params.get("tables_dir")
    params["seed"] = seed if "seed" not in config_overrides else int(config_overrides["seed"])
    params["project_name"] = params.get("project_name") or "phi"
    params["emit"] = emit
    params["tool_input"] = input_path
    params["tool_output"] = output
    return params


def main() -> None:
    flags = parse_flags()
    registry = load_steps_registry()

    input_path = flag_req(flags, "input")
    output = flag_str(flags, "output")
    module = flag_str(flags, "module")
    req_steps = flag_vec(flags, "steps")
    config_path = flag_str(flags, "config")
    figures_dir = flag_str(flags, "figures_dir")
    tables_dir = flag_str(flags, "tables_dir")
    checkpoint_after = set(flag_vec(flags, "checkpoint_after"))
    seed = flag_int(flags, "seed", 42)
    dry_run = flag_bool(flags, "dry_run", False)

    if module and req_steps:
        fail("pass either --module or --steps, not both")
    if not module and not req_steps:
        fail("pass either --module (1-9) or --steps")

    if module:
        presets = registry.get("presets", {})
        if str(module) not in presets:
            fail(f"unknown --module {module}; available: {', '.join(sorted(presets.keys()))}")
        requested = list(presets[str(module)]["steps"])
    else:
        requested = list(req_steps)

    config_overrides: dict = {}
    if config_path:
        if not os.path.isfile(config_path):
            fail("config file not found: " + config_path)
        try:
            with open(config_path, encoding="utf-8") as fh:
                loaded = json.load(fh)
            if not isinstance(loaded, dict):
                fail("config JSON must be an object")
            config_overrides = loaded
        except json.JSONDecodeError as exc:
            fail(f"invalid config JSON: {exc}")

    include_save = bool(output)
    resolved_steps = resolve_steps(registry, requested, include_save=include_save)
    namespace = build_namespace(
        registry=registry,
        input_path=input_path,
        output=output,
        figures_dir=figures_dir,
        tables_dir=tables_dir,
        seed=seed,
        config_overrides=config_overrides,
    )

    non_setup_steps = [s for s in resolved_steps if s not in ("setup", "load", "save")]
    skipped_cold_starts = max(0, len(non_setup_steps) - 1)

    if dry_run:
        emit(
            {
                "input": input_path,
                "output": output,
                "dry_run": True,
                "module": int(module) if module and module.isdigit() else None,
                "resolved_steps": resolved_steps,
                "executed_steps": [],
                "checkpoints_written": [],
                "skipped_cold_starts": skipped_cold_starts,
                "figures": [],
                "notes": ["dry_run enabled: no fragments were executed"],
            }
        )
        return

    t0 = time.monotonic()
    per_step_ms: dict[str, int] = {}
    executed: list[str] = []
    checkpoints_written: list[str] = []
    ckpt_dir = os.path.dirname(os.path.abspath(output)) if output else os.getcwd()

    try:
        for step in resolved_steps:
            st0 = time.monotonic()
            run_fragments([step], namespace)
            per_step_ms[step] = int(round((time.monotonic() - st0) * 1000))
            executed.append(step)
            if step in checkpoint_after and "adata" in namespace:
                ckpt_path = os.path.join(ckpt_dir, f"checkpoint_{step}.h5ad")
                write_object(namespace["adata"], ckpt_path)
                checkpoints_written.append(ckpt_path)
    except ValueError as err:
        fail(str(err))
    except Exception as err:
        fail(f"chain failed during step '{executed[-1] if executed else resolved_steps[0]}': {err}")

    elapsed_ms = int(round((time.monotonic() - t0) * 1000))
    adata = namespace.get("adata")
    shape = (
        {"cells": int(adata.n_obs), "genes": int(adata.n_vars)}
        if adata is not None
        else None
    )

    cluster_summary = []
    for col in namespace.get("cluster_columns") or []:
        if adata is not None and col in adata.obs.columns:
            counts = adata.obs[col].value_counts()
            cluster_summary.append(
                {
                    "column": col,
                    "clusters": int(len(counts)),
                    "sizes": [
                        {"cluster": name, "cells": int(counts[name])}
                        for name in sorted_levels(counts.index)
                    ],
                }
            )

    fig_dict = namespace.get("figure_paths") or {}
    figures = [p for p in fig_dict.values() if isinstance(p, str) and os.path.isfile(p)]

    emit(
        {
            "input": input_path,
            "output": output if output and os.path.isfile(output) else None,
            "dry_run": False,
            "module": int(module) if module and module.isdigit() else None,
            "resolved_steps": resolved_steps,
            "executed_steps": executed,
            "checkpoints_written": checkpoints_written,
            "skipped_cold_starts": skipped_cold_starts,
            "elapsed_ms": elapsed_ms,
            "per_step_ms": per_step_ms,
            "shape": shape,
            "clusters": cluster_summary,
            "embeddings": list(namespace.get("embeddings") or []),
            "figures": figures,
            "notes": list(namespace.get("analysis_notes") or []),
        }
    )


if __name__ == "__main__":
    main()
