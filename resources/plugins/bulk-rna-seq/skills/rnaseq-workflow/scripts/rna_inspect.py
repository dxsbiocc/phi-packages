#!/usr/bin/env python3
"""Describe expression matrices, sample designs, DE tables, and GMT files."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from _common import emit, fail, read_de_table, read_expression_matrix, read_gmt, read_metadata


def check_collinearity(meta, group_col, batch_col):
    columns = [group_col, batch_col]
    missing_columns = sorted(set(columns) - set(meta.columns))
    if missing_columns:
        return None, f"Additive design unchecked. Missing columns: {missing_columns}"
    labels = meta[columns].replace(r"^\s*$", np.nan, regex=True)
    if labels.empty or labels.isna().any().any():
        return None, "Additive design unchecked. Group or batch labels are missing."
    if labels.nunique().lt(2).any():
        return None, "Additive design unchecked. Group and batch columns each need at least two levels."

    group = meta[group_col].astype(str)
    batch = meta[batch_col].astype(str)
    ct = pd.crosstab(group, batch)
    # Treatment coding of the additive categorical model ~ batch + group.
    design = np.column_stack((
        np.ones(len(meta)),
        pd.get_dummies(batch, drop_first=True, dtype=float).to_numpy(),
        pd.get_dummies(group, drop_first=True, dtype=float).to_numpy(),
    ))
    rank = int(np.linalg.matrix_rank(design))
    n_columns = design.shape[1]
    result = {
        "group_col": group_col,
        "batch_col": batch_col,
        "rank": rank,
        "n_columns": n_columns,
        "confounded": rank < n_columns,
        "crosstab": {str(g): {str(b): int(ct.loc[g, b]) for b in ct.columns} for g in ct.index},
    }
    warning = None
    if result["confounded"]:
        warning = f"CONFOUNDED DESIGN: ~ {batch_col} + {group_col} has rank {rank} of {n_columns}."
    return result, warning


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--matrix", help="Gene x sample expression/count matrix TSV/CSV.")
    ap.add_argument("--metadata", help="Sample metadata TSV/CSV.")
    ap.add_argument("--sample_col", default=None)
    ap.add_argument("--group_col", default="condition")
    ap.add_argument("--batch_col", default=None)
    ap.add_argument("--de_table", help="Optional existing DESeq2/edgeR/limma DE result table.")
    ap.add_argument("--gmt", help="Optional GMT gene-set file.")
    args = ap.parse_args()

    if not (args.matrix or args.de_table or args.metadata or args.gmt):
        fail("provide at least one of --matrix, --de_table, --metadata, or --gmt")

    report = {"tool": "rna_inspect", "warnings": []}

    matrix_samples = None
    if args.matrix:
        p = Path(args.matrix)
        if not p.is_file():
            fail(f"matrix file not found: {p}")
        df = read_expression_matrix(p)
        values = df.to_numpy(dtype=float)
        if df.empty or not np.isfinite(values).all():
            fail("expression matrix must be non-empty and contain only finite values")
        matrix_samples = df.columns.tolist()
        dup_genes = int(df.index.duplicated().sum())
        col_sums = df.sum(axis=0)
        min_value = float(values.min())
        report["matrix"] = {
            "path": str(p),
            "n_genes": int(df.shape[0]),
            "n_samples": int(df.shape[1]),
            "samples": matrix_samples,
            "duplicate_genes": dup_genes,
            "all_zero_genes": int(np.all(values == 0, axis=1).sum()),
            "min_value": min_value,
            "max_value": float(values.max()),
            "all_nonnegative_integers": min_value >= 0 and bool(np.equal(values, np.trunc(values)).all()),
            "min_col_sum": float(col_sums.min()),
            "median_col_sum": float(col_sums.median()),
            "max_col_sum": float(col_sums.max()),
        }
        if dup_genes > 0:
            report["warnings"].append(f"Matrix has {dup_genes} duplicate gene IDs.")

    if args.metadata:
        mp = Path(args.metadata)
        if not mp.is_file():
            fail(f"metadata file not found: {mp}")
        meta = read_metadata(mp, sample_col=args.sample_col)
        meta_info = {
            "path": str(mp),
            "n_rows": int(len(meta)),
            "columns": meta.columns.tolist(),
        }
        design_meta = meta
        missing_in_meta = []
        if matrix_samples is not None:
            sample_ids = set(matrix_samples)
            missing_in_meta = [s for s in matrix_samples if s not in meta.index]
            extra_in_meta = [s for s in meta.index if s not in sample_ids]
            meta_info["missing_matrix_samples"] = missing_in_meta
            meta_info["extra_metadata_samples"] = extra_in_meta
            if missing_in_meta:
                report["warnings"].append(f"Metadata missing matrix samples: {missing_in_meta}")
            design_meta = meta.loc[meta.index.isin(sample_ids)]
        duplicate_samples = design_meta.index[design_meta.index.duplicated()].unique().tolist()
        if duplicate_samples:
            report["warnings"].append(f"Metadata has duplicate sample IDs: {duplicate_samples}")
        if args.group_col in design_meta.columns:
            meta_info["group_counts"] = {
                str(group): int(count) for group, count in design_meta[args.group_col].value_counts().items()
            }
        if args.batch_col and (missing_in_meta or duplicate_samples):
            report["warnings"].append(
                "Additive design unchecked until missing or duplicate metadata samples are resolved."
            )
        elif args.batch_col:
            collinearity, warning = check_collinearity(design_meta, args.group_col, args.batch_col)
            if collinearity is not None:
                meta_info["batch_collinearity"] = collinearity
            if warning:
                report["warnings"].append(warning)
        report["metadata"] = meta_info

    if args.de_table:
        dp = Path(args.de_table)
        if not dp.is_file():
            fail(f"DE table not found: {dp}")
        de = read_de_table(dp)
        sig_05 = int(((de["padj"] < 0.05) & (de["log2fc"].abs() >= 1.0)).sum()) if de["padj"].notna().any() else 0
        report["de_table"] = {
            "path": str(dp),
            "n_genes": int(len(de)),
            "n_sig_padj005_lfc1": sig_05,
            "n_up_padj005_lfc1": int(((de["padj"] < 0.05) & (de["log2fc"] >= 1.0)).sum()) if de["padj"].notna().any() else 0,
            "n_down_padj005_lfc1": int(((de["padj"] < 0.05) & (de["log2fc"] <= -1.0)).sum()) if de["padj"].notna().any() else 0,
        }

    if args.gmt:
        gs = read_gmt(args.gmt)
        sizes = [len(v) for v in gs.values()]
        report["gmt"] = {
            "path": str(args.gmt),
            "n_gene_sets": int(len(gs)),
            "min_set_size": int(min(sizes)),
            "median_set_size": float(np.median(sizes)),
            "max_set_size": int(max(sizes)),
        }

    emit(report)


if __name__ == "__main__":
    main()
