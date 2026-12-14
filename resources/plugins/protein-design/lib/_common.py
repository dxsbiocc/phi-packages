"""Shared Biotite I/O, Chaperone-aligned helpers, and Phi artifact utilities for protein-design."""

from __future__ import annotations

import hashlib
import json
import os
import shlex
import sys
import warnings
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import biotite.structure as struc
import biotite.structure.info as info
import biotite.structure.io.pdb as pdb_io
import biotite.structure.io.pdbx as pdbx_io
import numpy as np

WATER_RESNAMES = {"HOH", "WAT", "DOD", "H2O"}
VIRTUAL_RESNAMES = {"ORI"}
AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M",
}
STANDARD_AA = set(AA3_TO_1.keys()) - {"MSE"}
MODIFIED_POLYMER_AA = {"MSE"}
MAX_LOCAL_STRUCTURES = 2000


def emit(payload: dict[str, Any]) -> None:
    """Write structured JSON result to stdout."""
    sys.stdout.write(json.dumps(payload, indent=2, ensure_ascii=False) + "\n")
    sys.stdout.flush()


def fail(msg: str, exit_code: int = 1) -> None:
    """Emit structured JSON error and exit."""
    emit({"error": msg})
    raise SystemExit(exit_code)


def load_structure(path: Path, *, include_bonds: bool = False) -> struc.AtomArray:
    """Load model 1 of a PDB or mmCIF file as a Biotite AtomArray.

    Defaults to ``include_bonds=False`` following RosettaCommons/chaperone's
    debugging-inputs guidance to avoid ``InvalidFileError: Atom IDs are not
    strictly increasing`` on external PDB/MCSA files.
    """
    suffix = path.suffix.lower()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        if suffix == ".pdb":
            f = pdb_io.PDBFile.read(str(path))
            arr = f.get_structure(model=1, extra_fields=["b_factor"], include_bonds=include_bonds)
        elif suffix in (".cif", ".mmcif"):
            f = pdbx_io.CIFFile.read(str(path))
            arr = pdbx_io.get_structure(
                f,
                model=1,
                extra_fields=["b_factor"],
                use_author_fields=True,
                include_bonds=include_bonds,
            )
        else:
            raise ValueError(f"Unsupported structure format: {path.suffix} (expected .pdb, .cif, or .mmcif)")

    if isinstance(arr, struc.AtomArrayStack):
        arr = arr[0]

    # Filter alternate conformations: keep blank, A, or 1 if present
    if "altloc_id" in arr.get_annotation_categories():
        alt = np.asarray(arr.altloc_id, dtype=str)
        keep = np.isin(alt, ["", ".", "?", "A", "1"])
        if keep.any():
            arr = arr[keep]

    # Ensure element annotation is populated
    if "element" not in arr.get_annotation_categories() or np.any(arr.element == ""):
        arr.set_annotation("element", struc.infer_elements(arr))

    return arr


def save_structure(arr: struc.AtomArray, path: Path) -> None:
    """Write a Biotite AtomArray to PDB or mmCIF based on file extension."""
    path.parent.mkdir(parents=True, exist_ok=True)
    suffix = path.suffix.lower()
    if suffix == ".pdb":
        out = pdb_io.PDBFile()
        out.set_structure(arr)
        out.write(str(path))
    elif suffix in (".cif", ".mmcif"):
        out = pdbx_io.CIFFile()
        pdbx_io.set_structure(out, arr)
        out.write(str(path))
    else:
        raise ValueError(f"Unsupported output structure format: {path.suffix}")


def collect_structure_files(target: Path, *, max_files: int = MAX_LOCAL_STRUCTURES) -> list[Path]:
    """Collect a single structure file or all PDB/mmCIF files in a directory with local-host guard."""
    if target.is_file():
        return [target]
    if target.is_dir():
        files = sorted(
            p for p in target.iterdir()
            if p.is_file() and p.suffix.lower() in (".pdb", ".cif", ".mmcif")
        )
        if len(files) > max_files:
            fail(
                f"Directory contains {len(files)} structures (> local-host cap {max_files}). "
                "Batch-score large structure sets via local/modules/protein-metrics Nextflow wrapper instead."
            )
        return files
    fail(f"Structure path not found: {target}")
    return []


def is_protein_atom_mask(arr: struc.AtomArray) -> np.ndarray:
    """Identify protein polymer atoms (canonical amino acids plus MSE selenomethionine)."""
    aa_mask = struc.filter_amino_acids(arr)
    res_upper = np.char.upper(arr.res_name.astype(str))
    mod_mask = np.isin(res_upper, list(MODIFIED_POLYMER_AA))
    if hasattr(arr, "hetero"):
        hetero = np.asarray(arr.hetero, dtype=bool)
        return (aa_mask & ~hetero) | mod_mask
    return aa_mask | mod_mask


def protein_sequence_fingerprint(arr: struc.AtomArray) -> str:
    """Build Chaperone order-collection canonical sequence fingerprint: ``A:MKT...|B:DPV...``.

    Non-protein chains (ligands, ions, waters) are excluded so molecular identity
    matches synthesized protein sequences regardless of filenames or cycling lineage.
    """
    prot = arr[is_protein_atom_mask(arr)]
    if len(prot) == 0:
        return ""
    parts: list[str] = []
    for chain_id in sorted(set(str(c) for c in prot.chain_id)):
        c_atoms = prot[prot.chain_id == chain_id]
        starts = struc.get_residue_starts(c_atoms)
        seq = "".join(AA3_TO_1.get(str(c_atoms.res_name[s]).upper(), "X") for s in starts)
        if seq:
            parts.append(f"{chain_id}:{seq}")
    return "|".join(parts)


def infer_plddt_values(arr: struc.AtomArray, *, min_signal: float = 50.0) -> np.ndarray | None:
    """Auto-scale per-atom B-factors to 0-100 pLDDT following Chaperone secondary_structure.py.

    Rules:
    - max(bf) <= 1.5 -> assume 0-1 scale (RF3/ESMFold); multiply by 100.
    - max(bf) >= min_signal -> assume 0-100 scale (AF3/Boltz2); use as-is.
    - otherwise (crystal B-factor or unpopulated) -> return None.
    """
    bf = getattr(arr, "b_factor", None)
    if bf is None or len(bf) == 0:
        return None
    bf_arr = np.asarray(bf, dtype=float)
    finite = bf_arr[np.isfinite(bf_arr)]
    if len(finite) == 0:
        return None
    max_bf = float(finite.max())
    if max_bf <= 0.0:
        return None
    if max_bf <= 1.5:
        return bf_arr * 100.0
    if max_bf >= min_signal:
        return bf_arr
    return None


def mixed_vdw_radii(arr: struc.AtomArray) -> np.ndarray:
    """Compute VdW radii following Chaperone utils/rasa.py (_mixed_vdw_radii).

    Uses protor radii (implicit H) for canonical protein/nucleic acid atoms and
    single-element Bondi radii for ligands/hetero atoms.
    """
    if "element" not in arr.get_annotation_categories() or np.any(arr.element == ""):
        arr.set_annotation("element", struc.infer_elements(arr))

    aa = set(info.amino_acid_names())
    na = set(info.nucleotide_names())
    hetero_arr = np.asarray(arr.hetero, dtype=bool) if hasattr(arr, "hetero") else np.zeros(len(arr), dtype=bool)
    radii = np.empty(len(arr), dtype=float)
    for i, (res, name, elem, het) in enumerate(zip(arr.res_name, arr.atom_name, arr.element, hetero_arr)):
        try:
            if (not het) and (str(res) in aa or str(res) in na):
                radii[i] = info.vdw_radius_protor(str(res), str(name))
            else:
                raise KeyError
        except KeyError:
            r = info.vdw_radius_single(str(elem))
            radii[i] = float(r) if r is not None else 1.70
    return radii


def write_artifact(
    out_dir: Path,
    *,
    tool_name: str,
    title: str,
    summary: str,
    table_files: list[Path],
    inputs: list[Path],
    params: dict[str, Any],
    metrics: dict[str, Any],
    next_steps: list[str] | None = None,
) -> Path:
    """Write Contract-1.0.0 .phi-artifact.json sidecar."""
    artifacts = []
    for f in table_files:
        if f.exists():
            artifacts.append({
                "path": str(f.name),
                "kind": "table",
                "format": f.suffix.lstrip(".") or "tsv",
                "bytes": f.stat().st_size,
                "sha256": hashlib.sha256(f.read_bytes()).hexdigest()[:16],
            })
    sidecar = {
        "schemaVersion": "1.0.0",
        "plugin": "protein-design",
        "tool": tool_name,
        "title": title,
        "summary": summary,
        "createdAt": datetime.now(timezone.utc).isoformat(),
        "command": " ".join(shlex.quote(a) for a in sys.argv),
        "inputs": [str(p) for p in inputs],
        "params": params,
        "metrics": metrics,
        "artifacts": artifacts,
        "nextSteps": next_steps or [],
    }
    sidecar_path = out_dir / ".phi-artifact.json"
    sidecar_path.write_text(json.dumps(sidecar, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return sidecar_path
