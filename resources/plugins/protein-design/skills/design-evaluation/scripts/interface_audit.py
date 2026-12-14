#!/usr/bin/env python3
"""Biotite & Chaperone-aligned 3D protein-protein interface and ligand-pocket audit.

Replaces pure-stdlib hand-rolled geometry with Biotite (`biotite.structure.sasa`,
`cKDTree`) and ports RosettaCommons/chaperone:
- ``src/blocks/utils/rasa.py``: mixed protor/element VdW radii SASA & ligand RASA
- ``src/blocks/metrics/ligand_pocket.py``: ligand pocket shell, coverage, contact entropy,
  polar support, and protein-ligand clash counts
- PPI interface metrics: dSASA (A^2), hydrophobic buried fraction, inter-chain H-bonds,
  salt bridges, steric clashes, buried unsatisfied polar atoms, hotspot recovery,
  interface pLDDT, and PASS/WARN/FAIL tiering.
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
    mixed_vdw_radii,
    protein_sequence_fingerprint,
    write_artifact,
)

POS_ATOMS: dict[str, set[str]] = {"LYS": {"NZ"}, "ARG": {"NH1", "NH2", "NE"}, "HIS": {"ND1", "NE2"}}
NEG_ATOMS: dict[str, set[str]] = {"ASP": {"OD1", "OD2"}, "GLU": {"OE1", "OE2"}}
HBOND_ACCEPTOR_ONLY: dict[str, set[str]] = {
    "*": {"O", "OXT"}, "ASP": {"OD1", "OD2"}, "GLU": {"OE1", "OE2"}, "ASN": {"OD1"}, "GLN": {"OE1"},
}
HBOND_DONOR_ONLY: dict[str, set[str]] = {
    "*": {"N"}, "LYS": {"NZ"}, "ARG": {"NE", "NH1", "NH2"}, "TRP": {"NE1"}, "ASN": {"ND2"}, "GLN": {"NE2"},
}
DEFAULT_MAX_ASA: dict[str, float] = {
    "C": 24.0, "N": 15.0, "O": 18.0, "S": 24.0, "P": 24.0,
    "F": 18.0, "CL": 24.0, "BR": 28.0, "I": 32.0,
    "MG": 20.0, "ZN": 18.0, "CA": 24.0, "FE": 20.0, "MN": 20.0, "H": 8.0,
}


def _polar_roles(resname: str, atom_name: str, elem: str) -> tuple[bool, bool]:
    if elem not in ("N", "O"):
        return False, False
    if atom_name == "N" and resname == "PRO":
        return False, False
    if atom_name in HBOND_ACCEPTOR_ONLY["*"] or atom_name in HBOND_ACCEPTOR_ONLY.get(resname, set()):
        return False, True
    if atom_name in HBOND_DONOR_ONLY["*"] or atom_name in HBOND_DONOR_ONLY.get(resname, set()):
        return True, False
    return True, True


def _can_hbond(res1: str, atom1: str, el1: str, res2: str, atom2: str, el2: str) -> bool:
    d1, a1 = _polar_roles(res1, atom1, el1)
    d2, a2 = _polar_roles(res2, atom2, el2)
    return (d1 and a2) or (a1 and d2)


def _normalized_entropy(values: np.ndarray) -> float:
    vals = np.asarray(values, dtype=float)
    vals = vals[vals > 0]
    if len(vals) <= 1:
        return float(len(vals))
    p = vals / vals.sum()
    return float(-(p * np.log(p)).sum() / np.log(len(vals)))


def _audit_ppi_complex(
    arr: struc.AtomArray,
    *,
    binder_chains: list[str] | None,
    target_chains: list[str] | None,
    hotspots: set[str],
    contact_cutoff: float,
    hbond_cutoff: float,
    clash_cutoff: float,
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    heavy = arr[arr.element != "H"]
    prot = heavy[is_protein_atom_mask(heavy)]
    chain_ids = sorted(set(str(c) for c in prot.chain_id))
    if len(chain_ids) < 2:
        raise ValueError(f"Expected >=2 protein chains for PPI interface audit, found {chain_ids}")

    if not binder_chains:
        b_chain = min(chain_ids, key=lambda c: (int(np.sum(prot.chain_id == c)), c))
        b_set = {b_chain}
    else:
        b_set = set(binder_chains)
    t_set = set(target_chains) if target_chains else (set(chain_ids) - b_set)
    overlap = b_set & t_set
    if overlap:
        raise ValueError(f"binder_chains and target_chains must be disjoint, overlap: {sorted(overlap)}")

    b_mask = np.isin(prot.chain_id, list(b_set))
    t_mask = np.isin(prot.chain_id, list(t_set))
    b_arr = prot[b_mask]
    t_arr = prot[t_mask]
    if len(b_arr) == 0 or len(t_arr) == 0:
        raise ValueError(f"Empty binder ({sorted(b_set)}) or target ({sorted(t_set)}) chain selection")

    complex_arr = prot[b_mask | t_mask]
    sasa_complex = struc.sasa(complex_arr, probe_radius=1.4, vdw_radii=mixed_vdw_radii(complex_arr), point_number=100)
    sasa_b_free = struc.sasa(b_arr, probe_radius=1.4, vdw_radii=mixed_vdw_radii(b_arr), point_number=100)
    sasa_t_free = struc.sasa(t_arr, probe_radius=1.4, vdw_radii=mixed_vdw_radii(t_arr), point_number=100)

    b_in_cplx_mask = np.isin(complex_arr.chain_id, list(b_set))
    sasa_b_bound = sasa_complex[b_in_cplx_mask]
    sasa_t_bound = sasa_complex[~b_in_cplx_mask]

    dsasa_b = np.maximum(0.0, sasa_b_free - sasa_b_bound)
    dsasa_t = np.maximum(0.0, sasa_t_free - sasa_t_bound)
    dsasa_total = float((dsasa_b.sum() + dsasa_t.sum()) / 2.0)

    hydro_b = np.isin(b_arr.element, ("C", "S"))
    hydro_t = np.isin(t_arr.element, ("C", "S"))
    hydro_buried = float((dsasa_b[hydro_b].sum() + dsasa_t[hydro_t].sum()) / 2.0)
    hydro_frac = hydro_buried / dsasa_total if dsasa_total > 0 else 0.0

    # Fast cKDTree inter-chain contact / H-bond / salt-bridge / clash search
    tree_t = cKDTree(t_arr.coord.astype(np.float64))
    tree_b = cKDTree(b_arr.coord.astype(np.float64))
    pairs = tree_b.query_ball_tree(tree_t, r=max(contact_cutoff, 4.0))

    b_iface_res: set[str] = set()
    t_iface_res: set[str] = set()
    hbond_pairs: set[tuple[str, str]] = set()
    salt_pairs: set[tuple[str, str]] = set()
    b_hbonded_atoms: set[int] = set()
    t_hbonded_atoms: set[int] = set()
    n_clashes = 0
    contact_rows: list[dict[str, Any]] = []
    seen_res_pairs: dict[tuple[str, str], float] = {}

    for bi, t_list in enumerate(pairs):
        if not t_list:
            continue
        b_coord = b_arr.coord[bi]
        b_res_key = f"{b_arr.chain_id[bi]}{int(b_arr.res_id[bi])}"
        b_rn = str(b_arr.res_name[bi]).upper()
        b_an = str(b_arr.atom_name[bi]).upper()
        b_el = str(b_arr.element[bi]).upper()

        for ti in t_list:
            dist = float(np.linalg.norm(b_coord - t_arr.coord[ti]))
            t_res_key = f"{t_arr.chain_id[ti]}{int(t_arr.res_id[ti])}"
            t_rn = str(t_arr.res_name[ti]).upper()
            t_an = str(t_arr.atom_name[ti]).upper()
            t_el = str(t_arr.element[ti]).upper()

            if dist <= contact_cutoff:
                b_iface_res.add(b_res_key)
                t_iface_res.add(t_res_key)
                rp = (b_res_key, t_res_key)
                if rp not in seen_res_pairs or dist < seen_res_pairs[rp]:
                    seen_res_pairs[rp] = dist
            if dist < clash_cutoff:
                n_clashes += 1
            if dist <= hbond_cutoff and _can_hbond(b_rn, b_an, b_el, t_rn, t_an, t_el):
                hbond_pairs.add((f"{b_res_key}:{b_an}", f"{t_res_key}:{t_an}"))
                b_hbonded_atoms.add(bi)
                t_hbonded_atoms.add(ti)
            if dist <= 4.0:
                b_pos = b_an in POS_ATOMS.get(b_rn, set())
                b_neg = b_an in NEG_ATOMS.get(b_rn, set())
                t_pos = t_an in POS_ATOMS.get(t_rn, set())
                t_neg = t_an in NEG_ATOMS.get(t_rn, set())
                if (b_pos and t_neg) or (b_neg and t_pos):
                    salt_pairs.add((b_res_key, t_res_key))

    # Buried unsatisfied polar atoms at the interface (buried by >= 2 A^2, final SASA < 5 A^2, no inter-chain H-bond)
    b_unsat = sum(
        1 for i in range(len(b_arr))
        if str(b_arr.element[i]).upper() in ("N", "O")
        and dsasa_b[i] >= 2.0 and sasa_b_bound[i] < 5.0 and i not in b_hbonded_atoms
    )
    t_unsat = sum(
        1 for i in range(len(t_arr))
        if str(t_arr.element[i]).upper() in ("N", "O")
        and dsasa_t[i] >= 2.0 and sasa_t_bound[i] < 5.0 and i not in t_hbonded_atoms
    )

    hotspot_hits = len(hotspots & t_iface_res) if hotspots else None
    hotspot_cov = round(hotspot_hits / len(hotspots), 4) if hotspots else None

    plddt_b = infer_plddt_values(b_arr)
    binder_plddt = round(float(np.nanmean(plddt_b)), 2) if plddt_b is not None else None
    iface_plddt = None
    if plddt_b is not None and b_iface_res:
        b_keys = np.array([f"{c}{int(r)}" for c, r in zip(b_arr.chain_id, b_arr.res_id)])
        imask = np.isin(b_keys, list(b_iface_res))
        if imask.any():
            iface_plddt = round(float(np.nanmean(plddt_b[imask])), 2)

    tier = "PASS"
    if n_clashes > 2 or dsasa_total < 400.0 or (iface_plddt is not None and iface_plddt < 70.0):
        tier = "FAIL"
    elif n_clashes > 0 or dsasa_total < 600.0 or len(hbond_pairs) < 2 or (b_unsat + t_unsat) > 6:
        tier = "WARN"

    for (bk, tk), d in sorted(seen_res_pairs.items()):
        contact_rows.append({"binder_residue": bk, "target_residue": tk, "min_dist_A": round(d, 3)})

    summary = {
        "mode": "ppi",
        "binder_chains": ",".join(sorted(b_set)),
        "target_chains": ",".join(sorted(t_set)),
        "dsasa_A2": round(dsasa_total, 2),
        "hydrophobic_buried_frac": round(hydro_frac, 4),
        "n_binder_iface_res": len(b_iface_res),
        "n_target_iface_res": len(t_iface_res),
        "n_hbonds": len(hbond_pairs),
        "n_salt_bridges": len(salt_pairs),
        "n_clashes": n_clashes,
        "n_buried_unsat_polar": int(b_unsat + t_unsat),
        "hotspot_hits": hotspot_hits,
        "hotspot_recovery": hotspot_cov,
        "binder_plddt": binder_plddt,
        "interface_plddt": iface_plddt,
        "interface_tier": tier,
    }
    return summary, contact_rows


def _audit_ligand_pocket(
    arr: struc.AtomArray,
    *,
    ligand_resnames: list[str],
    contact_cutoff: float,
    hbond_cutoff: float,
    clash_cutoff: float,
) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    """Port of Chaperone utils/rasa.py + metrics/ligand_pocket.py."""
    working = arr.copy()
    working.bonds = None
    lig_upper = [r.upper() for r in ligand_resnames]
    lig_mask = np.isin(np.char.upper(working.res_name.astype(str)), lig_upper) & (working.element != "H")
    prot_mask = is_protein_atom_mask(working) & (~lig_mask) & (working.element != "H")

    ligand = working[lig_mask]
    protein = working[prot_mask]
    if len(ligand) == 0:
        raise ValueError(f"Ligand residue(s) {lig_upper} not found in structure")
    if len(protein) == 0:
        raise ValueError("No protein heavy atoms found in structure")

    # Ligand RASA via Biotite SASA with mixed protor/element VdW radii
    combined = working[prot_mask | lig_mask]
    sasa_vals = struc.sasa(combined, probe_radius=1.4, vdw_radii=mixed_vdw_radii(combined), point_number=100)
    lig_in_comb = np.isin(np.char.upper(combined.res_name.astype(str)), lig_upper)
    lig_asa = sasa_vals[lig_in_comb]
    rasa_vals = np.array([
        asa / DEFAULT_MAX_ASA.get(str(el).upper(), 24.0)
        for asa, el in zip(lig_asa, combined.element[lig_in_comb])
    ], dtype=float)

    # Ligand-protein distances & pocket shell
    dists = np.linalg.norm(protein.coord[:, None, :] - ligand.coord[None, :, :], axis=2)
    min_dist = float(dists.min())
    n_clashes = int((dists < clash_cutoff).sum())
    per_atom_contacts = (dists <= contact_cutoff).sum(axis=0)
    covered_frac = float(np.mean(per_atom_contacts > 0))
    contact_entropy = _normalized_entropy(per_atom_contacts)

    shell_idx = np.flatnonzero(dists.min(axis=1) <= contact_cutoff)
    shell_res = sorted({f"{protein.chain_id[i]}{int(protein.res_id[i])}:{protein.res_name[i]}" for i in shell_idx})

    # Polar contacts (N/O/S protein atoms within hbond_cutoff of ligand N/O/S atoms)
    p_polar = np.isin(protein.element, ("N", "O", "S"))
    l_polar = np.isin(ligand.element, ("N", "O", "S"))
    n_polar_contacts = int((dists[np.ix_(p_polar, l_polar)] <= hbond_cutoff).sum()) if (p_polar.any() and l_polar.any()) else 0

    contact_rows = [
        {"ligand_atom": str(ligand.atom_name[j]), "element": str(ligand.element[j]), "n_protein_contacts": int(per_atom_contacts[j]), "atom_rasa": round(float(rasa_vals[j]), 4)}
        for j in range(len(ligand))
    ]

    tier = "PASS"
    if n_clashes > 1 or covered_frac < 0.5:
        tier = "FAIL"
    elif n_clashes > 0 or float(np.nanmean(rasa_vals)) > 0.35:
        tier = "WARN"

    summary = {
        "mode": "ligand_pocket",
        "ligand_resnames": ",".join(lig_upper),
        "n_ligand_heavy_atoms": int(len(ligand)),
        "ligand_total_asa_A2": round(float(np.nansum(lig_asa)), 2),
        "mean_ligand_atom_rasa": round(float(np.nanmean(rasa_vals)), 4),
        "ligand_buried_frac": round(float(max(0.0, 1.0 - np.nanmean(rasa_vals))), 4),
        "ligand_atom_coverage": round(covered_frac, 4),
        "contact_entropy": round(contact_entropy, 4),
        "n_pocket_shell_res": len(shell_res),
        "n_polar_contacts": n_polar_contacts,
        "min_prot_lig_dist_A": round(min_dist, 4),
        "n_clashes": n_clashes,
        "interface_tier": tier,
    }
    return summary, contact_rows


@click.command(context_settings={"help_option_names": ["-h", "--help"]})
@click.option("--structure", required=True, type=click.Path(exists=True, path_type=Path), help="Single PDB/mmCIF complex or directory of complexes.")
@click.option("--output_dir", "--output-dir", required=True, type=click.Path(path_type=Path), help="Output directory for interface_audit.tsv and interface_contacts.tsv.")
@click.option("--binder_chains", "--binder-chains", default="", type=str, help="Comma-separated binder chain IDs (auto-selects shortest chain in PPI mode).")
@click.option("--target_chains", "--target-chains", default="", type=str, help="Comma-separated target chain IDs (defaults to remaining chains in PPI mode).")
@click.option("--ligand_resnames", "--ligand-resnames", default="", type=str, help="Optional comma-separated ligand residue code(s) to run Chaperone ligand-pocket RASA audit instead of PPI mode.")
@click.option("--hotspots", default="", type=str, help="Optional comma-separated target hotspot residues (e.g. A45,A48,A52).")
@click.option("--contact_cutoff", "--contact-cutoff", default=4.5, type=float, show_default=True, help="Heavy-atom contact cutoff in Angstrom.")
@click.option("--hbond_cutoff", "--hbond-cutoff", default=3.5, type=float, show_default=True, help="Polar N/O contact / H-bond cutoff in Angstrom.")
@click.option("--clash_cutoff", "--clash-cutoff", default=2.2, type=float, show_default=True, help="Inter-chain / protein-ligand heavy-atom clash cutoff in Angstrom.")
def main(
    structure: Path,
    output_dir: Path,
    binder_chains: str,
    target_chains: str,
    ligand_resnames: str,
    hotspots: str,
    contact_cutoff: float,
    hbond_cutoff: float,
    clash_cutoff: float,
) -> None:
    """Audit 3D PPI interfaces (Biotite dSASA/H-bonds/clashes) or small-molecule ligand pockets (Chaperone RASA/enclosure)."""
    files = collect_structure_files(structure)
    if not files:
        fail(f"No PDB/mmCIF files found at {structure}")

    b_list = [c.strip() for c in binder_chains.split(",") if c.strip()] or None
    t_list = [c.strip() for c in target_chains.split(",") if c.strip()] or None
    lig_list = [c.strip().upper() for c in ligand_resnames.split(",") if c.strip()]
    hotspot_set = {h.strip().replace(":", "") for h in hotspots.split(",") if h.strip()}

    rows: list[dict[str, Any]] = []
    all_contacts: list[dict[str, Any]] = []
    for fpath in files:
        try:
            arr = load_structure(fpath, include_bonds=False)
            if lig_list:
                summary, contacts = _audit_ligand_pocket(
                    arr,
                    ligand_resnames=lig_list,
                    contact_cutoff=contact_cutoff,
                    hbond_cutoff=hbond_cutoff,
                    clash_cutoff=clash_cutoff,
                )
            else:
                summary, contacts = _audit_ppi_complex(
                    arr,
                    binder_chains=b_list,
                    target_chains=t_list,
                    hotspots=hotspot_set,
                    contact_cutoff=contact_cutoff,
                    hbond_cutoff=hbond_cutoff,
                    clash_cutoff=clash_cutoff,
                )
            rows.append({
                "design_id": fpath.stem,
                "file": str(fpath),
                "sequence_fingerprint": protein_sequence_fingerprint(arr),
                **summary,
                "status": "ok",
            })
            for c in contacts:
                all_contacts.append({"design_id": fpath.stem, **c})
        except Exception as exc:  # noqa: BLE001
            rows.append({"design_id": fpath.stem, "file": str(fpath), "status": f"error: {exc}"})

    output_dir.mkdir(parents=True, exist_ok=True)
    audit_tsv = output_dir / "interface_audit.tsv"
    contacts_tsv = output_dir / "interface_contacts.tsv"
    df = pd.DataFrame(rows)
    df.to_csv(audit_tsv, sep="\t", index=False)
    contact_cols = (
        ["design_id", "ligand_atom", "element", "n_protein_contacts", "atom_rasa"]
        if lig_list
        else ["design_id", "binder_residue", "target_residue", "min_dist_A"]
    )
    contacts_df = pd.DataFrame(all_contacts, columns=contact_cols) if not all_contacts else pd.DataFrame(all_contacts)
    contacts_df.to_csv(contacts_tsv, sep="\t", index=False)

    ok_df = df[df["status"] == "ok"]
    tier_counts = ok_df["interface_tier"].value_counts().to_dict() if "interface_tier" in ok_df else {}
    metrics = {
        "n_structures": int(len(df)),
        "n_ok": int(len(ok_df)),
        "mode": "ligand_pocket" if lig_list else "ppi",
        "tier_counts": {str(k): int(v) for k, v in tier_counts.items()},
    }
    sidecar = write_artifact(
        output_dir,
        tool_name="pd_interface_audit",
        title="3D Interface & Ligand-Pocket Biophysical Audit",
        summary=f"Audited {metrics['n_ok']}/{metrics['n_structures']} complexes in {metrics['mode']} mode.",
        table_files=[audit_tsv, contacts_tsv],
        inputs=[structure],
        params={
            "binder_chains": b_list,
            "target_chains": t_list,
            "ligand_resnames": lig_list or None,
            "contact_cutoff": contact_cutoff,
            "hbond_cutoff": hbond_cutoff,
            "clash_cutoff": clash_cutoff,
        },
        metrics=metrics,
    )
    emit({"audit_tsv": str(audit_tsv), "contacts_tsv": str(contacts_tsv), "artifact": str(sidecar), "metrics": metrics})


if __name__ == "__main__":
    main()
