#!/usr/bin/env python3
"""Chaperone-aligned structural geometry, clash, secondary-structure, and RMSD metrics.

Ports three RosettaCommons/chaperone InlineMetricBlocks using Biotite + SciPy:
1. ``src/blocks/metrics/clash.py``: non-bonded backbone heavy-atom clashes via cKDTree
   (excludes hetero atoms so amino-acid ligands like ORN never trigger false clashes).
2. ``src/blocks/metrics/secondary_structure.py``: P-SEA SSE composition (helix/sheet/loop)
   via ``biotite.structure.annotate_sse`` + auto-scaled pLDDT low-confidence fraction.
3. ``src/blocks/metrics/rmsd.py``: Kabsch CA / backbone RMSD against an optional
   reference design structure via ``biotite.structure.superimpose``.
"""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

import biotite.structure as struc
import click
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "lib"))
from _common import (  # noqa: E402
    collect_structure_files,
    emit,
    fail,
    infer_plddt_values,
    is_protein_atom_mask,
    load_structure,
    protein_sequence_fingerprint,
    write_artifact,
)

BACKBONE_ATOMS = ("N", "CA", "C", "O")
SSE_MAP = {"a": "H", "b": "E", "c": "L"}
MIN_DIST_NEIGHBOURS = 16


def _compute_backbone_clashes(
    arr: struc.AtomArray,
    *,
    cutoff: float = 1.5,
    seq_sep: int = 1,
) -> dict[str, Any]:
    prot = arr[is_protein_atom_mask(arr)]
    bb = prot[np.isin(prot.atom_name, BACKBONE_ATOMS) & (prot.element != "H")]
    n_atoms = len(bb)
    n_residues = int(struc.get_residue_count(bb)) if n_atoms else 0
    if n_atoms < 2:
        return {
            "n_residues": n_residues,
            "n_bb_clashes": None,
            "bb_clash_rate": None,
            "min_bb_dist": None,
        }

    coords = bb.coord.astype(np.float64)
    tree = cKDTree(coords)
    ins = bb.ins_code.astype(str) if "ins_code" in bb.get_annotation_categories() else np.full(n_atoms, "")
    _, res_ordinal = np.unique(
        np.stack([bb.chain_id.astype(str), bb.res_id.astype(str), ins], axis=1),
        axis=0,
        return_inverse=True,
    )

    def _non_bonded(i_idx: np.ndarray, j_idx: np.ndarray) -> np.ndarray:
        same_res = res_ordinal[i_idx] == res_ordinal[j_idx]
        same_chain = bb.chain_id[i_idx] == bb.chain_id[j_idx]
        close_seq = same_chain & (np.abs(bb.res_id[i_idx].astype(int) - bb.res_id[j_idx].astype(int)) <= seq_sep)
        return ~(same_res | close_seq)

    pairs = np.array(sorted(tree.query_pairs(r=cutoff)), dtype=int)
    if pairs.size:
        n_clashes = int(_non_bonded(pairs[:, 0], pairs[:, 1]).sum())
    else:
        n_clashes = 0

    k = min(MIN_DIST_NEIGHBOURS, n_atoms)
    dists, nbrs = tree.query(coords, k=k)
    src = np.repeat(np.arange(n_atoms), k)
    dst = nbrs.ravel()
    d_flat = dists.ravel()
    valid = (src != dst) & _non_bonded(src, dst)
    min_dist = float(d_flat[valid].min()) if valid.any() else None

    return {
        "n_residues": n_residues,
        "n_bb_clashes": n_clashes,
        "bb_clash_rate": round(float(n_clashes / n_residues), 5) if n_residues else None,
        "min_bb_dist": round(min_dist, 4) if min_dist is not None else None,
    }


def _compute_sse_and_plddt(
    arr: struc.AtomArray,
    *,
    plddt_threshold: float = 70.0,
) -> dict[str, Any]:
    prot = arr[is_protein_atom_mask(arr)]
    if len(prot) == 0:
        return {
            "fraction_helix": None,
            "fraction_sheet": None,
            "fraction_loop": None,
            "mean_plddt": None,
            "fraction_low_plddt": None,
        }

    sse = struc.annotate_sse(prot)
    labels = np.array([SSE_MAP.get(str(c), "L") for c in sse])
    n_res = len(labels)
    out: dict[str, Any] = {
        "fraction_helix": round(float(np.mean(labels == "H")), 4) if n_res else None,
        "fraction_sheet": round(float(np.mean(labels == "E")), 4) if n_res else None,
        "fraction_loop": round(float(np.mean(labels == "L")), 4) if n_res else None,
        "mean_plddt": None,
        "fraction_low_plddt": None,
    }

    plddt_atoms = infer_plddt_values(prot)
    if plddt_atoms is not None:
        starts = struc.get_residue_starts(prot)
        ends = np.append(starts[1:], len(prot))
        res_plddt = np.array([float(np.nanmean(plddt_atoms[s:e])) for s, e in zip(starts, ends)])
        out["mean_plddt"] = round(float(np.nanmean(res_plddt)), 2)
        out["fraction_low_plddt"] = round(float(np.mean(res_plddt < plddt_threshold)), 4)

    return out


def _compute_ca_rmsd(arr: struc.AtomArray, ref: struc.AtomArray, chains: list[str] | None) -> float | None:
    def _extract_ca(a: struc.AtomArray) -> struc.AtomArray:
        m = is_protein_atom_mask(a) & (a.atom_name == "CA")
        if chains:
            m = m & np.isin(a.chain_id, chains)
        return a[m]

    ca_mob = _extract_ca(arr)
    ca_ref = _extract_ca(ref)
    if len(ca_mob) < 3 or len(ca_ref) < 3:
        return None

    # Pair by exact (chain_id, res_id, ins_code); fallback to sequential pairing when lengths match
    mob_ins = ca_mob.ins_code.astype(str) if "ins_code" in ca_mob.get_annotation_categories() else [""] * len(ca_mob)
    ref_ins = ca_ref.ins_code.astype(str) if "ins_code" in ca_ref.get_annotation_categories() else [""] * len(ca_ref)
    mob_map = {(str(c), int(r), str(ic).strip()): i for i, (c, r, ic) in enumerate(zip(ca_mob.chain_id, ca_mob.res_id, mob_ins))}
    ref_map = {(str(c), int(r), str(ic).strip()): i for i, (c, r, ic) in enumerate(zip(ca_ref.chain_id, ca_ref.res_id, ref_ins))}
    common = sorted(set(mob_map) & set(ref_map))
    if len(common) >= 3:
        m_sub = ca_mob[[mob_map[k] for k in common]]
        r_sub = ca_ref[[ref_map[k] for k in common]]
    elif len(ca_mob) == len(ca_ref):
        m_sub = ca_mob
        r_sub = ca_ref
    else:
        return None

    res = struc.superimpose(r_sub, m_sub)
    if isinstance(res, tuple):
        fitted = res[0]
    else:
        fitted = res.apply(m_sub)
    return round(float(struc.rmsd(r_sub, fitted)), 4)


@click.command(context_settings={"help_option_names": ["-h", "--help"]})
@click.option("--structure", required=True, type=click.Path(exists=True, path_type=Path), help="Single PDB/mmCIF structure or directory of structures.")
@click.option("--output_dir", "--output-dir", required=True, type=click.Path(path_type=Path), help="Directory for structure_metrics.tsv and .phi-artifact.json.")
@click.option("--reference", default="", type=str, help="Optional reference PDB/mmCIF for Kabsch CA RMSD (e.g. RFD3 backbone).")
@click.option("--chains", default="", type=str, help="Optional comma-separated chain IDs to restrict metrics (e.g. B).")
@click.option("--clash_cutoff", "--clash-cutoff", default=1.5, type=float, show_default=True, help="Backbone non-bonded heavy-atom clash cutoff in Angstrom (Chaperone default 1.5).")
@click.option("--plddt_threshold", "--plddt-threshold", default=70.0, type=float, show_default=True, help="Per-residue pLDDT threshold below which a residue counts as disordered.")
def main(
    structure: Path,
    output_dir: Path,
    reference: str,
    chains: str,
    clash_cutoff: float,
    plddt_threshold: float,
) -> None:
    """Compute Chaperone-aligned backbone clashes, P-SEA SSE, pLDDT disorder, and Kabsch CA RMSD."""
    files = collect_structure_files(structure)
    if not files:
        fail(f"No PDB/mmCIF files found at {structure}")

    chain_list = [c.strip() for c in chains.split(",") if c.strip()] or None
    ref_arr = load_structure(Path(reference), include_bonds=False) if reference else None

    rows: list[dict[str, Any]] = []
    for fpath in files:
        try:
            arr = load_structure(fpath, include_bonds=False)
            if chain_list:
                arr = arr[np.isin(arr.chain_id, chain_list)]
            row: dict[str, Any] = {
                "design_id": fpath.stem,
                "file": str(fpath),
                "sequence_fingerprint": protein_sequence_fingerprint(arr),
            }
            row.update(_compute_backbone_clashes(arr, cutoff=clash_cutoff))
            row.update(_compute_sse_and_plddt(arr, plddt_threshold=plddt_threshold))
            if ref_arr is not None:
                row["ca_rmsd"] = _compute_ca_rmsd(arr, ref_arr, chain_list)
            row["status"] = "ok"
            rows.append(row)
        except Exception as exc:  # noqa: BLE001
            rows.append({"design_id": fpath.stem, "file": str(fpath), "status": f"error: {exc}"})

    output_dir.mkdir(parents=True, exist_ok=True)
    out_tsv = output_dir / "structure_metrics.tsv"
    df = pd.DataFrame(rows)
    df.to_csv(out_tsv, sep="\t", index=False)

    ok_df = df[df["status"] == "ok"]
    metrics = {
        "n_structures": int(len(df)),
        "n_ok": int(len(ok_df)),
        "n_clash_free": int((ok_df["n_bb_clashes"] == 0).sum()) if "n_bb_clashes" in ok_df and len(ok_df) else 0,
        "median_helix": round(float(ok_df["fraction_helix"].dropna().median()), 4) if "fraction_helix" in ok_df and ok_df["fraction_helix"].notna().any() else None,
        "median_plddt": round(float(ok_df["mean_plddt"].dropna().median()), 2) if "mean_plddt" in ok_df and ok_df["mean_plddt"].notna().any() else None,
        "median_ca_rmsd": round(float(ok_df["ca_rmsd"].dropna().median()), 4) if "ca_rmsd" in ok_df and ok_df["ca_rmsd"].notna().any() else None,
    }

    sidecar = write_artifact(
        output_dir,
        tool_name="pd_structure_metrics",
        title="Protein Structure Geometry, Clash & SSE Metrics",
        summary=f"Evaluated {metrics['n_ok']}/{metrics['n_structures']} structures (clash-free: {metrics['n_clash_free']}).",
        table_files=[out_tsv],
        inputs=[structure] + ([Path(reference)] if reference else []),
        params={"chains": chain_list, "clash_cutoff": clash_cutoff, "plddt_threshold": plddt_threshold},
        metrics=metrics,
    )
    emit({"output_tsv": str(out_tsv), "artifact": str(sidecar), "metrics": metrics})


if __name__ == "__main__":
    main()
