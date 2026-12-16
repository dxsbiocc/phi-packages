#!/usr/bin/env python3
"""scatac_markers: Differential chromatin accessibility (marker peaks/tiles) per cluster."""

from __future__ import annotations

import os
import sys
from pathlib import Path

import click
import pandas as pd

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_LIB_DIR = os.path.abspath(os.path.join(_SCRIPT_DIR, "..", "..", "..", "lib"))
sys.path.insert(0, _LIB_DIR if os.path.isfile(os.path.join(_LIB_DIR, "_common.py")) else _SCRIPT_DIR)
from _common import emit, handle_errors, info, obs_to_pandas, open_snap, redirect_to_stderr


@click.command()
@click.option("--input", "input_path", required=True, help="Input peak/tile .h5ad with cluster labels.")
@click.option("--output_dir", required=True, help="Output directory for marker_regions.tsv.")
@click.option("--group_by", default="leiden", show_default=True, help="obs column defining clusters or cell types.")
@click.option("--pvalue", type=float, default=0.05, show_default=True, help="Adjusted p-value cutoff.")
@handle_errors
def main(
    input_path: str,
    output_dir: str,
    group_by: str,
    pvalue: float,
) -> None:
    """Identify cluster-specific differentially accessible regions (DARs)."""
    import snapatac2 as snap

    out_dir = Path(output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    with open_snap(input_path, backed="r") as adata:
        if group_by not in list(obs_to_pandas(adata).columns):
            raise ValueError(f"group_by '{group_by}' not in adata.obs.")
        if adata.n_vars == 0:
            raise ValueError("Input .h5ad has 0 features; run scatac_preprocess or scatac_peaks first.")

        info(f"Computing marker regions by '{group_by}'")
        with redirect_to_stderr():
            marker_dict = snap.tl.marker_regions(adata, groupby=group_by, pvalue=pvalue)

        rows = []
        counts_per_group: dict[str, int] = {}
        for grp, regions in marker_dict.items():
            reg_list = list(regions)
            counts_per_group[str(grp)] = len(reg_list)
            for r in reg_list:
                rows.append({"group": str(grp), "region": str(r)})

    df = pd.DataFrame(rows)
    tbl_path = out_dir / "scatac_marker_regions.tsv"
    df.to_csv(tbl_path, sep="\t", index=False, encoding="utf-8")

    result = {
        "input": input_path,
        "group_by": group_by,
        "pvalue": float(pvalue),
        "n_groups": len(counts_per_group),
        "n_marker_regions_total": int(len(df)),
        "markers_per_group": counts_per_group,
        "tables": [str(tbl_path)],
    }
    emit(result, tool="scatac_markers", input_path=input_path)


if __name__ == "__main__":
    main()
