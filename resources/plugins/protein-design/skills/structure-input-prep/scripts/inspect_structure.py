#!/usr/bin/env python3
"""Inspect a PDB or mmCIF structure file using Biotite (Chaperone debugging-inputs aligned).

Reports exact protein chain IDs, residue numbering ranges, insertion codes, internal
numbering gaps, canonical protein sequence fingerprints, non-water HETATM ligands, and
flags multi-ligand same-chain conflicts that break RFD3 -> AF3/Boltz2 RMSD pairing.
"""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

import biotite.structure as struc
import click
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "lib"))
from _common import (  # noqa: E402
    AA3_TO_1,
    MODIFIED_POLYMER_AA,
    STANDARD_AA,
    VIRTUAL_RESNAMES,
    WATER_RESNAMES,
    emit,
    fail,
    is_protein_atom_mask,
    load_structure,
    protein_sequence_fingerprint,
)


def inspect_structure(path: Path) -> dict[str, Any]:
    arr = load_structure(path, include_bonds=False)
    prot_mask = is_protein_atom_mask(arr)

    chains_out: list[dict[str, Any]] = []
    prot = arr[prot_mask]
    for cid in sorted(set(str(c) for c in prot.chain_id)):
        c_arr = prot[prot.chain_id == cid]
        starts = struc.get_residue_starts(c_arr)
        has_ins = "ins_code" in c_arr.get_annotation_categories()

        seen: dict[tuple[int, str], str] = {}
        ordered_keys: list[tuple[int, str]] = []
        for s in starts:
            rid = int(c_arr.res_id[s])
            ic = str(c_arr.ins_code[s]).strip() if has_ins else ""
            if ic in (".", "?"):
                ic = ""
            key = (rid, ic)
            if key not in seen:
                seen[key] = str(c_arr.res_name[s]).upper()
                ordered_keys.append(key)

        unique_rids = sorted({k[0] for k in ordered_keys})
        gaps: list[str] = []
        for prev, curr in zip(unique_rids, unique_rids[1:]):
            if curr - prev > 1:
                gaps.append(f"{prev + 1}-{curr - 1}")
        ins_codes = [f"{rid}{ic}" for rid, ic in ordered_keys if ic]
        seq = "".join(AA3_TO_1.get(seen[k], "X") for k in ordered_keys)
        chains_out.append({
            "chain_id": cid,
            "length": len(ordered_keys),
            "min_resseq": unique_rids[0],
            "max_resseq": unique_rids[-1],
            "gaps": gaps,
            "insertion_codes": ins_codes,
            "sequence": seq,
        })

    # Inspect non-water ligands / hetero components per chain (excluding polymer MSE)
    ligands_out: list[dict[str, Any]] = []
    ligands_per_chain: dict[str, list[str]] = {}
    for cid in sorted(set(str(c) for c in arr.chain_id)):
        c_arr = arr[arr.chain_id == cid]
        starts = struc.get_residue_starts(c_arr)
        ends = np.append(starts[1:], len(c_arr))
        for s, e in zip(starts, ends):
            rn = str(c_arr.res_name[s]).upper()
            rid = int(c_arr.res_id[s])
            is_het = bool(c_arr.hetero[s]) if hasattr(c_arr, "hetero") else (rn not in STANDARD_AA)
            if rn in MODIFIED_POLYMER_AA:
                continue
            if not is_het and rn in STANDARD_AA:
                continue
            if rn in WATER_RESNAMES:
                continue
            atom_count = int(e - s)
            heavy_count = int(np.sum(c_arr.element[s:e] != "H"))
            ligands_out.append({
                "chain_id": cid,
                "resname": rn,
                "resseq": rid,
                "atom_count": atom_count,
                "heavy_atom_count": heavy_count,
            })
            if rn not in VIRTUAL_RESNAMES:
                ligands_per_chain.setdefault(cid, []).append(f"{rn}:{rid}")

    warnings_list: list[str] = []
    for ch in chains_out:
        if ch["insertion_codes"]:
            warnings_list.append(
                f"Chain {ch['chain_id']} has insertion codes ({', '.join(ch['insertion_codes'][:5])}). "
                "Verify RFD3 contig indices carefully or renumber before motif scaffolding."
            )
    for cid, ligs in sorted(ligands_per_chain.items()):
        if len(ligs) > 1:
            warnings_list.append(
                f"Chain {cid} contains multiple ligands ({', '.join(ligs)}). "
                "Per Chaperone debugging-inputs, RFD3 preserves the single chain while AF3 splits "
                "ligands onto separate chains (B, C, D...), causing RMSD pairing mismatches. "
                "Run pd_prepare_structure --split_ligands true to separate them onto unique chains."
            )

    return {
        "file": str(path),
        "format": path.suffix.lower().lstrip("."),
        "n_atoms": int(len(arr)),
        "n_protein_chains": len(chains_out),
        "sequence_fingerprint": protein_sequence_fingerprint(arr),
        "chains": chains_out,
        "ligands": ligands_out,
        "warnings": warnings_list,
    }


@click.command(context_settings={"help_option_names": ["-h", "--help"]})
@click.option("--input", "input_path", required=True, type=click.Path(exists=True, path_type=Path), help="Path to PDB (.pdb) or mmCIF (.cif/.mmcif) structure file.")
def main(input_path: Path) -> None:
    """Inspect PDB/mmCIF chains, numbering gaps, sequence fingerprint, and HETATM ligands."""
    try:
        result = inspect_structure(input_path)
    except Exception as exc:  # noqa: BLE001
        fail(f"Failed to inspect structure {input_path}: {exc}")
    emit(result)


if __name__ == "__main__":
    main()
