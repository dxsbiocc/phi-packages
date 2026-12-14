#!/usr/bin/env python3
"""Containerized MOFA+ (mofapy2) variational Bayes training runner.

Accepts a views CSV/TSV manifest (`view,path,likelihood`) or comma-separated
`name=path` view specifications, optional sample metadata with a group column
for multi-group MOFA+, trains `mofapy2.run.entry_point.entry_point()`, and
exports:
  - <prefix>.mofa2.hdf5         (consumed downstream by R `MOFA2::load_model()`)
  - <prefix>.factors.tsv        (posterior factor expectations Z)
  - <prefix>.variance_explained.tsv
  - <prefix>.run_summary.json
"""

from __future__ import annotations

import argparse
import csv
import json
import os
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import h5py
import numpy as np
import pandas as pd


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Train a MOFA+ (mofapy2) multi-omics factor model.")
    p.add_argument("--views_sheet", required=True, help="CSV/TSV with columns: view,path[,likelihood]")
    p.add_argument("--metadata", default=None, help="Optional sample metadata TSV/CSV")
    p.add_argument("--sample_col", default="sample", help="Sample ID column in metadata")
    p.add_argument("--group_col", default=None, help="Optional multi-group column in metadata")
    p.add_argument("--num_factors", type=int, default=10, help="Number of latent factors K")
    p.add_argument("--convergence_mode", default="medium", choices=["fast", "medium", "slow"])
    p.add_argument("--maxiter", type=int, default=1000, help="Maximum variational EM iterations")
    p.add_argument("--scale_views", action="store_true", help="Scale each view to unit variance")
    p.add_argument("--scale_groups", action="store_true", help="Scale each group to unit variance")
    p.add_argument("--spikeslab_weights", action="store_true", default=True, help="Use spike-and-slab sparsity on weights")
    p.add_argument("--ard_factors", action="store_true", default=True, help="Use ARD prior on factors")
    p.add_argument("--gpu_mode", action="store_true", help="Enable GPU acceleration (requires CuPy/CUDA)")
    p.add_argument("--seed", type=int, default=42, help="Random seed")
    p.add_argument("--prefix", default="mofa2", help="Output file prefix")
    return p.parse_args()


def read_table(path: str) -> pd.DataFrame:
    sep = "," if path.lower().endswith(".csv") else "\t"
    return pd.read_csv(path, sep=sep)


def load_views(sheet_path: str) -> List[Tuple[str, pd.DataFrame, str]]:
    sheet = read_table(sheet_path)
    cols = {c.lower().strip(): c for c in sheet.columns}
    if "view" not in cols or "path" not in cols:
        raise ValueError("views_sheet must contain columns 'view' and 'path' (optional: 'likelihood').")
    views: List[Tuple[str, pd.DataFrame, str]] = []
    sheet_dir = Path(sheet_path).resolve().parent
    for _, row in sheet.iterrows():
        vname = str(row[cols["view"]]).strip()
        vpath = str(row[cols["path"]]).strip()
        if not os.path.exists(vpath):
            basename_cand = Path(vpath).name
            if os.path.exists(basename_cand):
                vpath = basename_cand
            elif not os.path.isabs(vpath):
                cand = sheet_dir / vpath
                if cand.exists():
                    vpath = str(cand)
        lik = str(row[cols["likelihood"]]).strip().lower() if "likelihood" in cols and pd.notna(row[cols["likelihood"]]) else "gaussian"
        if lik not in {"gaussian", "poisson", "bernoulli"}:
            raise ValueError(f"Unsupported likelihood '{lik}' for view '{vname}'.")
        sep = "," if vpath.lower().endswith(".csv") else "\t"
        df = pd.read_csv(vpath, sep=sep, index_col=0)
        df = df.apply(pd.to_numeric, errors="coerce")
        df.index = df.index.astype(str)
        df.columns = df.columns.astype(str)
        views.append((vname, df, lik))
    if len(views) < 2:
        raise ValueError("MOFA+ requires at least 2 omics views in views_sheet.")
    return views


def main() -> None:
    args = parse_args()
    from mofapy2.run.entry_point import entry_point

    views = load_views(args.views_sheet)
    # Union of all samples across views (MOFA+ natively handles missing views!)
    all_samples: List[str] = []
    seen = set()
    for _, df, _ in views:
        for s in df.columns:
            if s not in seen:
                seen.add(s)
                all_samples.append(s)

    groups_map: Dict[str, str] = {s: "group0" for s in all_samples}
    if args.metadata and args.group_col:
        meta = read_table(args.metadata)
        scol = args.sample_col if args.sample_col in meta.columns else meta.columns[0]
        if args.group_col in meta.columns:
            meta[scol] = meta[scol].astype(str)
            for _, r in meta.iterrows():
                sid = r[scol]
                if sid in groups_map and pd.notna(r[args.group_col]):
                    groups_map[sid] = str(r[args.group_col])

    # Build long-format DataFrame for mofapy2
    records = []
    for vname, df, _ in views:
        # Stack features x samples into long format (drop NaN entries; MOFA+ treats missing natively)
        stacked = df.stack(dropna=True).reset_index()
        stacked.columns = ["feature", "sample", "value"]
        stacked["view"] = vname
        stacked["group"] = stacked["sample"].map(groups_map).fillna("group0")
        records.append(stacked[["sample", "group", "feature", "view", "value"]])
    long_df = pd.concat(records, ignore_index=True)

    ent = entry_point()
    ent.set_data_options(scale_groups=args.scale_groups, scale_views=args.scale_views)
    ent.set_data_df(long_df, likelihoods=[lik for _, _, lik in views])
    ent.set_model_options(
        factors=args.num_factors,
        spikeslab_weights=args.spikeslab_weights,
        ard_factors=args.ard_factors,
        ard_weights=True,
    )
    ent.set_train_options(
        iter=args.maxiter,
        convergence_mode=args.convergence_mode,
        dropR2=0.001,
        gpu_mode=args.gpu_mode,
        seed=args.seed,
        verbose=True,
    )
    ent.build()
    ent.run()

    hdf5_path = f"{args.prefix}.mofa2.hdf5"
    ent.save(outfile=hdf5_path, save_data=True)

    # Extract factor expectations & variance explained from saved HDF5
    factor_rows = []
    ve_rows = []
    with h5py.File(hdf5_path, "r") as hf:
        groups = list(hf["samples"].keys())
        for g in groups:
            s_names = [x.decode("utf-8") if isinstance(x, bytes) else str(x) for x in hf["samples"][g][:]]
            z_mat = hf["expectations"]["Z"][g][:]  # shape: (K, N_g)
            k_eff = z_mat.shape[0]
            for i, sid in enumerate(s_names):
                row = {"sample": sid, "group": g}
                for k in range(k_eff):
                    row[f"Factor{k + 1}"] = float(z_mat[k, i])
                factor_rows.append(row)
        if "variance_explained" in hf and "r2_per_factor" in hf["variance_explained"]:
            r2_grp = hf["variance_explained"]["r2_per_factor"]
            for g in r2_grp.keys():
                for v in r2_grp[g].keys():
                    vals = r2_grp[g][v][:]
                    for k, val in enumerate(vals):
                        ve_rows.append({"group": g, "view": v, "factor": f"Factor{k + 1}", "r2_pct": float(val)})

    pd.DataFrame(factor_rows).to_csv(f"{args.prefix}.factors.tsv", sep="\t", index=False)
    pd.DataFrame(ve_rows).to_csv(f"{args.prefix}.variance_explained.tsv", sep="\t", index=False)

    summary = {
        "model_hdf5": hdf5_path,
        "n_views": len(views),
        "views": [{"view": v, "n_features": int(df.shape[0]), "n_samples": int(df.shape[1]), "likelihood": lik} for v, df, lik in views],
        "n_union_samples": len(all_samples),
        "num_factors_requested": args.num_factors,
        "convergence_mode": args.convergence_mode,
        "gpu_mode": bool(args.gpu_mode),
        "seed": args.seed,
    }
    with open(f"{args.prefix}.run_summary.json", "w", encoding="utf-8") as fh:
        json.dump(summary, fh, indent=2)


if __name__ == "__main__":
    main()
