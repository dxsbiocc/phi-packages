#!/usr/bin/env python3
"""st_inspect: Inspect Visium/HD, Stereo-seq (.gef/.gem), Xenium/CosMx/MERSCOPE, or .h5ad spatial datasets."""

from __future__ import annotations

import os
import sys

import click

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_LIB_DIR = os.path.abspath(os.path.join(_SCRIPT_DIR, "..", "..", "..", "lib"))
sys.path.insert(0, _LIB_DIR if os.path.isfile(os.path.join(_LIB_DIR, "_common.py")) else _SCRIPT_DIR)
from _common import emit, handle_errors, infer_value_semantics, info, load_spatial_adata, save_adata


@click.command()
@click.option("--input", "input_path", required=True, help="Spatial .h5ad, Visium/HD dir/.h5, Stereo-seq .gef/.gem, or Xenium/CosMx/MERSCOPE dir.")
@click.option("--output", "output_path", default=None, help="Optional .h5ad path to save standardized spatial AnnData.")
@click.option(
    "--platform",
    type=click.Choice(["auto", "visium", "visium_hd", "stereoseq", "xenium", "cosmx", "merscope"]),
    default="auto",
    show_default=True,
    help="Spatial platform hint.",
)
@click.option("--bin_size", type=int, default=None, help="Stereo-seq square bin size (e.g. 20 or 50).")
@click.option("--cellbin", is_flag=True, default=False, help="Load Stereo-seq SAW cellbin segmented cells.")
@handle_errors
def main(
    input_path: str,
    output_path: str | None,
    platform: str,
    bin_size: int | None,
    cellbin: bool,
) -> None:
    """Inspect a spatial transcriptomics dataset and optionally save a standardized .h5ad."""
    info(f"Loading spatial input {input_path} (platform={platform})")
    adata, detected_platform = load_spatial_adata(input_path, platform=platform, bin_size=bin_size, cellbin=cellbin)

    has_spatial = "spatial" in adata.obsm
    has_image = "spatial" in adata.uns and isinstance(adata.uns["spatial"], dict) and len(adata.uns["spatial"]) > 0
    x_sem = infer_value_semantics(adata.X)
    mt_human = int(adata.var_names.str.contains(r"^MT-", regex=True).sum())
    mt_mouse = int(adata.var_names.str.contains(r"^mt-", regex=True).sum())
    inferred_species = "human" if mt_human >= mt_mouse and mt_human > 0 else ("mouse" if mt_mouse > 0 else "unknown")

    ready = ["st_qc", "st_preprocess"]
    if has_spatial:
        ready.extend(["st_spatial", "st_niche", "st_communication"])
    if any(c.startswith("leiden") or c in ("cluster", "cell_type", "niche") for c in adata.obs.columns):
        ready.extend(["st_markers", "st_annotate", "st_deconvolve", "st_trajectory"])

    saved = save_adata(adata, output_path) if output_path else None
    result = {
        "input": input_path,
        "output": saved,
        "platform": detected_platform,
        "n_obs": int(adata.n_obs),
        "n_genes": int(adata.n_vars),
        "x_semantics": x_sem,
        "has_counts_layer": "counts" in adata.layers,
        "has_lognorm_layer": "lognorm" in adata.layers,
        "has_spatial_coords": has_spatial,
        "has_tissue_image": has_image,
        "layers": sorted(str(k) for k in adata.layers.keys()),
        "obsm": sorted(str(k) for k in adata.obsm.keys()),
        "obs_columns": [str(c) for c in adata.obs.columns],
        "inferred_species": inferred_species,
        "ready_steps": ready,
    }
    emit(result, tool="st_inspect", input_path=input_path)


if __name__ == "__main__":
    main()
