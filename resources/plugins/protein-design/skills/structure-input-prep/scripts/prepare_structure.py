#!/usr/bin/env python3
"""Prepare and repair PDB/mmCIF inputs before RFD3/MPNN/AF3/Boltz2 runs.

Ports the RosettaCommons/chaperone `debugging-inputs` multi-ligand chain-splitting
repair: ensures every non-water, non-ORI ligand sits on its own unique chain ID so
RFD3 and AF3/Boltz2 assign identical chain IDs for downstream RMSD and pocket metrics.
Also supports stripping waters and filtering to selected chains.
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
    MODIFIED_POLYMER_AA,
    STANDARD_AA,
    VIRTUAL_RESNAMES,
    WATER_RESNAMES,
    emit,
    fail,
    load_structure,
    save_structure,
)

CHAIN_ALPHABET = "BCDEFGHIJKLMNOPQRSTUVWXYZ0123456789abcdefghijklmnopqrstuvwxyz"


def prepare_structure(
    input_path: Path,
    output_path: Path,
    *,
    split_ligands: bool = True,
    remove_waters: bool = True,
    keep_chains: list[str] | None = None,
) -> dict[str, Any]:
    arr = load_structure(input_path, include_bonds=False)
    n_atoms_in = int(len(arr))

    if remove_waters:
        water_mask = np.isin(np.char.upper(arr.res_name.astype(str)), list(WATER_RESNAMES))
        arr = arr[~water_mask]

    if keep_chains:
        arr = arr[np.isin(arr.chain_id, keep_chains)]
        if len(arr) == 0:
            fail(f"No atoms remaining after filtering to keep_chains={keep_chains}")

    reassignments: list[dict[str, Any]] = []
    if split_ligands:
        chain_ids = arr.chain_id.astype("U4").copy()
        used_chains = set(str(c) for c in np.unique(chain_ids))

        for c in list(dict.fromkeys(str(x) for x in arr.chain_id)):
            mask = arr.chain_id == c
            chain_atoms = arr[mask]
            starts = struc.get_residue_starts(chain_atoms)
            ends = np.append(starts[1:], len(chain_atoms))
            res_names = [str(chain_atoms.res_name[s]).upper() for s in starts]
            is_het = [
                bool(chain_atoms.hetero[s]) if hasattr(chain_atoms, "hetero") else (rn not in STANDARD_AA)
                for s, rn in zip(starts, res_names)
            ]

            has_protein = any(((not h) and (rn in STANDARD_AA)) or (rn in MODIFIED_POLYMER_AA) for h, rn in zip(is_het, res_names))
            lig_indices = [
                i for i, (h, rn) in enumerate(zip(is_het, res_names))
                if (h or rn not in STANDARD_AA)
                and rn not in MODIFIED_POLYMER_AA
                and rn not in WATER_RESNAMES
                and rn not in VIRTUAL_RESNAMES
            ]

            # If protein + ligand share a chain, move ALL ligands off the protein chain.
            # If only ligands share a chain, keep the first ligand and move the rest.
            to_move = lig_indices if has_protein else lig_indices[1:]
            if not to_move:
                continue

            global_indices = np.where(mask)[0]
            for lig_idx in to_move:
                s, e = int(starts[lig_idx]), int(ends[lig_idx])
                new_chain = next((ch for ch in CHAIN_ALPHABET if ch not in used_chains), None)
                if new_chain is None:
                    fail("Exhausted available single-character chain IDs while splitting ligands.")
                used_chains.add(new_chain)
                chain_ids[global_indices[s:e]] = new_chain
                reassignments.append({
                    "resname": res_names[lig_idx],
                    "resseq": int(chain_atoms.res_id[s]),
                    "old_chain": c,
                    "new_chain": new_chain,
                    "n_atoms": int(e - s),
                })

        arr.chain_id = chain_ids

    save_structure(arr, output_path)
    return {
        "input": str(input_path),
        "output": str(output_path),
        "n_atoms_in": n_atoms_in,
        "n_atoms_out": int(len(arr)),
        "waters_removed": int(n_atoms_in - len(arr)) if remove_waters and not keep_chains else None,
        "split_ligands": split_ligands,
        "ligand_reassignments": reassignments,
        "final_chains": sorted(set(str(c) for c in arr.chain_id)),
    }


@click.command(context_settings={"help_option_names": ["-h", "--help"]})
@click.option("--input", "input_path", required=True, type=click.Path(exists=True, path_type=Path), help="Input PDB or mmCIF structure file.")
@click.option("--output", "output_path", required=True, type=click.Path(path_type=Path), help="Output repaired PDB or mmCIF path.")
@click.option("--split_ligands", "--split-ligands", default=True, type=bool, show_default=True, help="Split ligands sharing a chain onto unique chain IDs (Chaperone debugging-inputs fix).")
@click.option("--remove_waters", "--remove-waters", default=True, type=bool, show_default=True, help="Strip solvent water molecules (HOH/WAT/DOD).")
@click.option("--keep_chains", "--keep-chains", default="", type=str, help="Optional comma-separated chain IDs to retain before splitting.")
def main(
    input_path: Path,
    output_path: Path,
    split_ligands: bool,
    remove_waters: bool,
    keep_chains: str,
) -> None:
    """Clean a PDB/mmCIF structure and split multi-ligand chains for RFD3/AF3/Boltz2 compatibility."""
    chains = [c.strip() for c in keep_chains.split(",") if c.strip()] or None
    try:
        res = prepare_structure(
            input_path,
            output_path,
            split_ligands=split_ligands,
            remove_waters=remove_waters,
            keep_chains=chains,
        )
    except Exception as exc:  # noqa: BLE001
        fail(f"Failed to prepare structure: {exc}")
    emit(res)


if __name__ == "__main__":
    main()
