#!/usr/bin/env python3
"""Validate an RFdiffusion3 JSON specification or contig string, optionally
cross-checking chains, residue bounds, and ligands against a target PDB/mmCIF.
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path
from typing import Any

import click

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "lib"))
from _common import emit  # noqa: E402
from inspect_structure import inspect_structure  # noqa: E402

FIXED_SEG_RE = re.compile(r"^([A-Za-z][A-Za-z0-9]?)(-?\d+)(?:-(-?\d+))?$")
DESIGN_SEG_RE = re.compile(r"^(\d+)(?:-(\d+))?$")


def _validate_contig(
    contig: str,
    struct_info: dict[str, Any] | None,
) -> tuple[list[str], list[str]]:
    errors: list[str] = []
    warnings: list[str] = []
    if not contig or not contig.strip():
        errors.append("Contig string is empty.")
        return errors, warnings

    chain_bounds: dict[str, tuple[int, int]] = {}
    if struct_info:
        for ch in struct_info.get("chains", []):
            chain_bounds[ch["chain_id"]] = (ch["min_resseq"], ch["max_resseq"])
        warnings.extend(struct_info.get("warnings", []))

    raw_tokens = [
        t for part in re.split(r"[\s,]+", contig.strip())
        for t in part.split("/") if t != ""
    ]
    if not raw_tokens:
        errors.append("Contig contains no segments.")
        return errors, warnings

    has_design_region = False
    for tok in raw_tokens:
        if tok == "0":
            continue
        m_fixed = FIXED_SEG_RE.match(tok)
        if m_fixed:
            cid = m_fixed.group(1)
            start = int(m_fixed.group(2))
            end = int(m_fixed.group(3)) if m_fixed.group(3) else start
            if end < start:
                errors.append(f"Fixed segment {tok!r} has end < start.")
            if chain_bounds:
                if cid not in chain_bounds:
                    errors.append(
                        f"Chain {cid!r} in segment {tok!r} not found in structure "
                        f"(available: {sorted(chain_bounds)})."
                    )
                else:
                    cmin, cmax = chain_bounds[cid]
                    if start < cmin or end > cmax:
                        warnings.append(
                            f"Segment {tok!r} extends beyond observed chain {cid} range ({cmin}-{cmax})."
                        )
            continue
        m_des = DESIGN_SEG_RE.match(tok)
        if m_des:
            has_design_region = True
            lo = int(m_des.group(1))
            hi = int(m_des.group(2)) if m_des.group(2) else lo
            if lo <= 0 or hi < lo:
                errors.append(f"Invalid de novo length segment {tok!r}.")
            continue
        errors.append(f"Unrecognized contig token: {tok!r}.")

    if not has_design_region:
        warnings.append("Contig contains no de novo design length segment (all segments appear fixed).")
    return errors, warnings


@click.command(context_settings={"help_option_names": ["-h", "--help"]})
@click.option("--inputs_json", "--inputs-json", default="", type=str, help="Optional RFD3 JSON specification file.")
@click.option("--contig", default="", type=str, help="Optional contig string to validate directly.")
@click.option("--input_structure", "--input-structure", default="", type=str, help="Optional target PDB/mmCIF structure.")
@click.option("--ligand", default="", type=str, help="Optional comma-separated ligand residue code(s).")
def main(
    inputs_json: str,
    contig: str,
    input_structure: str,
    ligand: str,
) -> None:
    """Validate RFdiffusion3 JSON or contig specifications against target structures."""
    errors: list[str] = []
    warnings: list[str] = []
    entries_checked: list[str] = []

    global_struct_info: dict[str, Any] | None = None
    if input_structure:
        sp = Path(input_structure)
        if not sp.is_file():
            errors.append(f"input_structure not found: {sp}")
        else:
            global_struct_info = inspect_structure(sp)

    def _check_ligands(lig_str: str, s_info: dict[str, Any] | None, label: str) -> None:
        if not lig_str or not s_info:
            return
        present = {lig["resname"] for lig in s_info.get("ligands", [])}
        for code in [c.strip().upper() for c in lig_str.split(",") if c.strip()]:
            if code not in present:
                errors.append(
                    f"[{label}] Ligand {code!r} not found in structure HETATMs (present: {sorted(present)})."
                )

    if inputs_json:
        jp = Path(inputs_json)
        if not jp.is_file():
            errors.append(f"inputs_json not found: {jp}")
        else:
            try:
                data = json.loads(jp.read_text(encoding="utf-8"))
            except json.JSONDecodeError as exc:
                errors.append(f"Invalid JSON in {jp}: {exc}")
                data = None
            if isinstance(data, dict) and data:
                for key, entry in data.items():
                    entries_checked.append(key)
                    if not isinstance(entry, dict):
                        errors.append(f"[{key}] Entry must be a JSON object.")
                        continue
                    s_info = global_struct_info
                    if entry.get("input"):
                        ep = Path(str(entry["input"]))
                        if not ep.is_absolute():
                            ep = (jp.parent / ep).resolve()
                        if not ep.is_file():
                            errors.append(f"[{key}] Referenced input structure not found: {entry['input']}")
                        else:
                            s_info = inspect_structure(ep)
                    e_err, e_warn = _validate_contig(str(entry.get("contig", "")), s_info)
                    errors.extend(f"[{key}] {m}" for m in e_err)
                    warnings.extend(f"[{key}] {m}" for m in e_warn)
                    _check_ligands(str(entry.get("ligand", "") or ligand), s_info, key)
            elif data is not None:
                errors.append("inputs_json must be a non-empty JSON object.")
    elif contig:
        entries_checked.append("cli_contig")
        e_err, e_warn = _validate_contig(contig, global_struct_info)
        errors.extend(e_err)
        warnings.extend(e_warn)
        _check_ligands(ligand, global_struct_info, "cli_contig")
    else:
        errors.append("Provide either --inputs_json or --contig to validate.")

    emit({
        "valid": len(errors) == 0,
        "entries_checked": entries_checked,
        "errors": errors,
        "warnings": list(dict.fromkeys(warnings)),
    })


if __name__ == "__main__":
    main()
