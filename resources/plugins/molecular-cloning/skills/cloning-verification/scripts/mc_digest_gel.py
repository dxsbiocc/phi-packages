#!/usr/bin/env python3
"""mc_digest_gel: Analytical restriction digest, virtual agarose gel simulation, and diagnostic enzyme selection.

Inspired by pydna (`Dseqrecord.cut` + gel electrophoresis simulation). Supports circular
and linear FASTA/GenBank constructs, Dam/Dcm methylation-overlap warnings, NEB 1kb+/1kb/100bp
ladders, Ferguson log-linear migration modeling, co-migrating doublet detection, and automated
diagnostic digest comparison between two constructs (e.g., vector vs recombinant or forward vs reverse).
"""
from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

_HERE = Path(__file__).resolve()
_LIB = _HERE.parents[3] / "lib"
if str(_LIB) not in sys.path:
    sys.path.insert(0, str(_LIB))

from _common import (  # noqa: E402
    RESTRICTION_ENZYMES,
    emit,
    fail,
    find_restriction_sites,
    parse_list_arg,
    parse_sequences,
    resolve_enzyme,
    setup_matplotlib,
    write_artifact,
)

LADDERS: dict[str, list[int]] = {
    "1kb_plus": [10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1200, 1000, 900, 800, 700, 600, 500, 400, 300, 200, 100],
    "1kb": [10000, 8000, 6000, 5000, 4000, 3000, 2000, 1500, 1000, 500],
    "100bp": [1517, 1200, 1000, 900, 800, 700, 600, 500, 400, 300, 200, 100],
}

DAM_SENSITIVE = {"ClaI", "XbaI", "BclI", "MboI"}
DCM_SENSITIVE = {"ApaI", "StuI", "SmaI", "SexAI", "EcoRII"}


def _check_methylation_overlap(seq: str, start_0: int, site_len: int, enz_name: str, circular: bool) -> list[str]:
    """Check if a restriction site overlaps a Dam (GATC) or Dcm (CCAGG/CCTGG) motif."""
    flags: list[str] = []
    n = len(seq)
    if n == 0:
        return flags
    pad = min(4, n)
    if circular:
        ext = seq[-(pad):] + seq + seq[:pad]
        win = ext[start_0 : start_0 + site_len + 2 * pad].upper()
    else:
        lo = max(0, start_0 - pad)
        hi = min(n, start_0 + site_len + pad)
        win = seq[lo:hi].upper()
    if enz_name in DAM_SENSITIVE and "GATC" in win:
        flags.append("dam_blocked")
    if enz_name in DCM_SENSITIVE and ("CCAGG" in win or "CCTGG" in win):
        flags.append("dcm_blocked")
    return flags


try:
    from Bio.Restriction import Analysis as _BioAnalysis, RestrictionBatch as _BioBatch  # type: ignore
    from Bio.Seq import Seq as _BioSeq  # type: ignore
    HAS_BIOPYTHON = True
except ImportError:
    HAS_BIOPYTHON = False


def _resolve_enzyme_name(raw: str) -> str:
    """Resolve enzyme name via Biopython REBASE (900+ enzymes) when installed, else built-in table."""
    if HAS_BIOPYTHON:
        try:
            rb = _BioBatch([raw.strip()])
            if len(rb) == 1:
                return str(next(iter(rb)))
        except Exception:
            pass
    cname, _ = resolve_enzyme(raw)
    return cname


def _digest_sequence(
    seq: str,
    enzymes: list[str],
    circular: bool = True,
) -> dict[str, Any]:
    """Compute exact restriction digest fragment lengths and cut coordinates (Bio.Restriction REBASE when installed)."""
    seq_u = seq.upper()
    n = len(seq_u)
    if n == 0:
        return {"cuts": [], "fragments": [], "methylation_warnings": []}

    cut_records: list[dict[str, Any]] = []
    seen_cuts: set[tuple[int, str]] = set()
    meth_warnings: list[str] = []

    used_biopython = False
    if HAS_BIOPYTHON:
        try:
            rb = _BioBatch(enzymes)
            ana = _BioAnalysis(rb, _BioSeq(seq_u), linear=not circular)
            for enz_obj, cut_list in ana.full().items():
                enz_name = str(enz_obj)
                site_len = len(str(enz_obj.site))
                ovh = "blunt" if enz_obj.is_blunt() else ("5prime" if enz_obj.is_5overhang() else "3prime")
                for pos1 in cut_list:
                    # Bio.Restriction returns 1-based position right after the cut site
                    cut_pos = (pos1 - 1) % n if circular else (pos1 - 1)
                    if not circular and (cut_pos <= 0 or cut_pos >= n):
                        continue
                    key = (cut_pos, enz_name)
                    if key in seen_cuts:
                        continue
                    seen_cuts.add(key)
                    pos0 = (cut_pos - int(enz_obj.fst5)) % n if circular else max(0, cut_pos - int(enz_obj.fst5))
                    mflags = _check_methylation_overlap(seq_u, pos0, site_len, enz_name, circular)
                    if mflags:
                        meth_warnings.append(f"{enz_name}@{cut_pos}({','.join(mflags)})")
                    cut_records.append({
                        "cut_pos": cut_pos,
                        "enzyme": enz_name,
                        "overhang_type": ovh,
                        "methylation_flags": mflags,
                    })
            used_biopython = True
        except Exception:
            used_biopython = False

    if not used_biopython:
        # Fallback: scan across origin by wrapping first 20 bp for circular constructs
        wrap_len = min(20, n) if circular else 0
        scan_seq = seq_u + seq_u[:wrap_len] if circular else seq_u
        raw_sites = find_restriction_sites(scan_seq, enzymes)
        for hit in raw_sites:
            enz = hit["enzyme"]
            pos0 = int(hit["pos_0"])
            if circular and pos0 >= n:
                continue
            _, spec = resolve_enzyme(enz)
            cut_pos = (pos0 + int(spec["top_cut"])) % n if circular else (pos0 + int(spec["top_cut"]))
            if not circular and (cut_pos <= 0 or cut_pos >= n):
                continue
            key = (cut_pos, enz)
            if key in seen_cuts:
                continue
            seen_cuts.add(key)
            mflags = _check_methylation_overlap(seq_u, pos0, len(spec["site"]), enz, circular)
            if mflags:
                meth_warnings.append(f"{enz}@{cut_pos}({','.join(mflags)})")
            cut_records.append({
                "cut_pos": cut_pos,
                "enzyme": enz,
                "overhang_type": spec["overhang_type"],
                "methylation_flags": mflags,
            })

    cut_records.sort(key=lambda c: c["cut_pos"])
    unique_positions = sorted({c["cut_pos"] for c in cut_records})

    fragments: list[dict[str, Any]] = []
    if not unique_positions:
        fragments.append({
            "fragment_index": 1,
            "start_bp": 1,
            "end_bp": n,
            "length_bp": n,
            "left_enzyme": "uncut",
            "right_enzyme": "uncut",
            "topology": "circular" if circular else "linear",
        })
    else:
        pos_to_enz_list: dict[int, list[str]] = {}
        for c in cut_records:
            ezs = pos_to_enz_list.setdefault(c["cut_pos"], [])
            if c["enzyme"] not in ezs:
                ezs.append(c["enzyme"])
        pos_to_enz = {p: "/".join(ezs) for p, ezs in pos_to_enz_list.items()}
        if circular:
            k = len(unique_positions)
            for i in range(k):
                p1 = unique_positions[i]
                p2 = unique_positions[(i + 1) % k]
                length = (p2 - p1) if p2 > p1 else (n - p1 + p2)
                fragments.append({
                    "fragment_index": i + 1,
                    "start_bp": p1 + 1,
                    "end_bp": p2 if p2 > 0 else n,
                    "length_bp": length,
                    "left_enzyme": pos_to_enz[p1],
                    "right_enzyme": pos_to_enz[p2],
                    "topology": "linear",
                })
        else:
            bounds = [0] + unique_positions + [n]
            for i in range(len(bounds) - 1):
                p1, p2 = bounds[i], bounds[i + 1]
                fragments.append({
                    "fragment_index": i + 1,
                    "start_bp": p1 + 1,
                    "end_bp": p2,
                    "length_bp": p2 - p1,
                    "left_enzyme": pos_to_enz.get(p1, "5prime_end"),
                    "right_enzyme": pos_to_enz.get(p2, "3prime_end"),
                    "topology": "linear",
                })

    fragments.sort(key=lambda f: f["length_bp"], reverse=True)
    for idx, f in enumerate(fragments, 1):
        f["band_rank"] = idx

    return {
        "n_cuts": len(cut_records),
        "cuts": cut_records,
        "fragments": fragments,
        "methylation_warnings": meth_warnings,
    }


def _migration_distance(bp: float, gel_percent: float = 1.0) -> float:
    """Empirical Southern/Ferguson log-linear gel migration normalized to [0.05, 0.95]."""
    bp_clamped = max(50.0, min(25000.0, float(bp)))
    # Higher agarose % compresses high-MW separation and increases low-MW resolution
    slope = 0.25 + 0.06 * (gel_percent - 1.0)
    raw = 1.0 - slope * (math.log10(bp_clamped) - 1.7)
    return float(max(0.06, min(0.94, raw)))


def _detect_gel_issues(lengths: list[int], gel_percent: float) -> dict[str, Any]:
    """Detect co-migrating doublets (<8% size difference) and sub-resolution small fragments."""
    s = sorted(lengths, reverse=True)
    doublets = []
    for a, b in zip(s, s[1:]):
        if a > 0 and (a - b) / a < 0.08:
            doublets.append([a, b])
    min_resolvable = 50 if gel_percent >= 2.0 else (100 if gel_percent >= 1.0 else 250)
    sub_res = [x for x in s if x < min_resolvable]
    return {
        "co_migrating_doublets": doublets,
        "sub_resolution_fragments": sub_res,
        "min_resolvable_bp": min_resolvable,
    }


def _compare_diagnostic_enzymes(
    seq1: str,
    seq2: str,
    circular: bool,
    candidate_enzymes: list[str],
) -> list[dict[str, Any]]:
    """Rank single enzymes that best distinguish construct 1 vs construct 2 on a gel."""
    rows = []
    for enz in candidate_enzymes:
        d1 = _digest_sequence(seq1, [enz], circular=circular)
        d2 = _digest_sequence(seq2, [enz], circular=circular)
        b1 = [f["length_bp"] for f in d1["fragments"]]
        b2 = [f["length_bp"] for f in d2["fragments"]]
        if b1 == b2:
            continue
        # Band pattern dissimilarity: symmetric difference of rounded log-sizes + count diff
        all_diffs = []
        for x in b1:
            all_diffs.append(min(abs(x - y) / max(x, y, 1) for y in b2))
        for y in b2:
            all_diffs.append(min(abs(y - x) / max(x, y, 1) for x in b1))
        disc_score = float(max(all_diffs)) if all_diffs else 0.0
        n_bands_penalty = 0.0 if (1 <= len(b1) <= 6 and 1 <= len(b2) <= 6) else -0.25
        rows.append({
            "enzyme": enz,
            "construct1_bands_bp": ",".join(str(x) for x in b1),
            "construct2_bands_bp": ",".join(str(x) for x in b2),
            "construct1_n_bands": len(b1),
            "construct2_n_bands": len(b2),
            "max_relative_band_shift": round(disc_score, 4),
            "diagnostic_score": round(disc_score + n_bands_penalty, 4),
            "methylation_warnings": ";".join(d1["methylation_warnings"] + d2["methylation_warnings"]),
        })
    rows.sort(key=lambda r: (r["diagnostic_score"], -abs(r["construct1_n_bands"] - 3)), reverse=True)
    return rows


def _render_virtual_gel(
    lanes: list[dict[str, Any]],
    ladder_name: str,
    gel_percent: float,
    out_png: Path,
) -> None:
    plt = setup_matplotlib()
    if plt is None:
        return
    ladder_bands = LADDERS[ladder_name]
    n_lanes = 1 + len(lanes)
    fig, ax = plt.subplots(figsize=(max(6.2, 1.55 * n_lanes + 1.4), 6.4), dpi=300)
    fig.patch.set_facecolor("#0b0f17")
    ax.set_facecolor("#0b0f17")

    # Draw wells
    for i in range(n_lanes):
        ax.add_patch(plt.Rectangle((i - 0.34, 0.015), 0.68, 0.022, facecolor="#1f2937", edgecolor="#4b5563", lw=0.8))

    # Draw ladder lane (x = 0)
    for bp in ladder_bands:
        y = _migration_distance(bp, gel_percent)
        thick = 3.2 if bp in (3000, 1000, 500) else 2.0
        alpha = 0.95 if bp in (3000, 1000, 500) else 0.72
        ax.hlines(y, -0.32, 0.32, colors="#93c5fd", linewidth=thick, alpha=alpha)
        if bp in (10000, 5000, 3000, 2000, 1500, 1000, 500, 300, 100) or ladder_name == "100bp":
            ax.text(-0.38, y, f"{bp}", color="#cbd5e1", fontsize=7.5, ha="right", va="center", family="monospace")

    # Draw sample lanes
    for idx, lane in enumerate(lanes, 1):
        total_bp = max(1, sum(lane["lengths"]))
        for bp in lane["lengths"]:
            y = _migration_distance(bp, gel_percent)
            # Band brightness scales with DNA mass fraction (bp / total_bp)
            mass_frac = bp / total_bp
            alpha = min(0.98, max(0.35, 0.35 + 1.2 * mass_frac))
            lw = min(3.8, max(1.6, 1.6 + 2.8 * mass_frac))
            ax.hlines(y, idx - 0.30, idx + 0.30, colors="#fde047", linewidth=lw, alpha=alpha)
            ax.text(idx + 0.34, y, f"{bp}", color="#fef08a", fontsize=7.0, ha="left", va="center", family="monospace")

    ax.set_xlim(-0.85, n_lanes - 0.25)
    ax.set_ylim(0.98, 0.0)
    ax.set_xticks(range(n_lanes))
    ax.set_xticklabels([f"Ladder\n({ladder_name})"] + [ln["label"] for ln in lanes], color="#f8fafc", fontsize=8.5)
    ax.xaxis.tick_top()
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title(f"Virtual {gel_percent:.1f}% Agarose Gel Electrophoresis", color="#f8fafc", fontsize=11, pad=26)
    fig.tight_layout()
    fig.savefig(out_png, dpi=300, facecolor=fig.get_facecolor())
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser(description="Analytical restriction digest & virtual agarose gel simulation")
    ap.add_argument("--constructs", required=True, nargs="+", help="One or more FASTA/GenBank construct files")
    ap.add_argument("--enzymes", required=True, help="Comma-separated restriction enzymes (e.g. EcoRI,BamHI)")
    ap.add_argument("--output_dir", required=True, help="Output directory")
    ap.add_argument("--topology", default="circular", choices=["circular", "linear"], help="DNA molecule topology")
    ap.add_argument("--ladder", default="1kb_plus", choices=list(LADDERS.keys()), help="Molecular weight ladder")
    ap.add_argument("--gel_percent", type=float, default=1.0, help="Agarose gel percentage (0.7 to 2.5)")
    ap.add_argument("--compare_construct", default=None, help="Optional second construct to rank best diagnostic single-enzyme digests")
    args = ap.parse_args()

    if not (0.3 <= args.gel_percent <= 4.0):
        fail(f"--gel_percent must be in [0.3, 4.0], got {args.gel_percent}")

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    enzymes_raw = parse_list_arg([args.enzymes], default=[])
    if not enzymes_raw:
        fail("--enzymes must specify at least one restriction enzyme")
    canonical_enzymes = []
    for e in enzymes_raw:
        cname = _resolve_enzyme_name(e)
        if cname not in canonical_enzymes:
            canonical_enzymes.append(cname)

    circular = args.topology == "circular"
    frag_rows: list[dict[str, Any]] = []
    lanes: list[dict[str, Any]] = []
    lane_summaries: list[dict[str, Any]] = []
    first_seq: str | None = None
    first_name: str | None = None

    for cpath_str in args.constructs:
        cpath = Path(cpath_str)
        if not cpath.is_file():
            fail(f"Construct file not found: {cpath}")
        recs = parse_sequences(cpath)
        if not recs:
            fail(f"No DNA sequences parsed from {cpath}")
        for rec in recs:
            name = str(rec.get("id") or cpath.stem)
            seq = str(rec.get("seq") or "")
            if first_seq is None:
                first_seq = seq
                first_name = name
            res = _digest_sequence(seq, canonical_enzymes, circular=circular)
            lengths = [f["length_bp"] for f in res["fragments"]]
            issues = _detect_gel_issues(lengths, args.gel_percent)
            lanes.append({"label": f"{name}\n({'+'.join(canonical_enzymes)})", "lengths": lengths})
            lane_summaries.append({
                "construct": name,
                "length_bp": len(seq),
                "enzymes": canonical_enzymes,
                "n_cuts": res["n_cuts"],
                "n_fragments": len(lengths),
                "band_sizes_bp": lengths,
                "methylation_warnings": res["methylation_warnings"],
                **issues,
            })
            for f in res["fragments"]:
                frag_rows.append({
                    "construct": name,
                    "construct_bp": len(seq),
                    "enzymes": "+".join(canonical_enzymes),
                    "band_rank": f["band_rank"],
                    "length_bp": f["length_bp"],
                    "start_bp": f["start_bp"],
                    "end_bp": f["end_bp"],
                    "left_enzyme": f["left_enzyme"],
                    "right_enzyme": f["right_enzyme"],
                    "migration_norm": round(_migration_distance(f["length_bp"], args.gel_percent), 4),
                    "methylation_warnings": ";".join(res["methylation_warnings"]),
                })

    frag_df = pd.DataFrame(frag_rows)
    frag_tsv = out_dir / "digest_fragments.tsv"
    frag_df.to_csv(frag_tsv, sep="\t", index=False)
    write_artifact(
        frag_tsv,
        tool="mc_digest_gel",
        title="Analytical Restriction Digest Fragment Table",
        skill="cloning-verification",
        inputs=list(args.constructs),
        parameters={"enzymes": canonical_enzymes, "topology": args.topology, "gel_percent": args.gel_percent},
        shape=frag_df.shape,
    )

    diag_tsv_str = None
    top_diagnostic = []
    if args.compare_construct and first_seq is not None:
        comp_path = Path(args.compare_construct)
        if not comp_path.is_file():
            fail(f"--compare_construct file not found: {comp_path}")
        comp_recs = parse_sequences(comp_path)
        if not comp_recs:
            fail(f"No sequence parsed from {comp_path}")
        comp_seq = str(comp_recs[0]["seq"])
        comp_name = str(comp_recs[0].get("id") or comp_path.stem)
        # Also add compare construct to the virtual gel with the requested enzymes
        comp_res = _digest_sequence(comp_seq, canonical_enzymes, circular=circular)
        lanes.append({
            "label": f"{comp_name}\n({'+'.join(canonical_enzymes)})",
            "lengths": [f["length_bp"] for f in comp_res["fragments"]],
        })
        cand_list = sorted(RESTRICTION_ENZYMES.keys())
        diag_rows = _compare_diagnostic_enzymes(first_seq, comp_seq, circular=circular, candidate_enzymes=cand_list)
        if diag_rows:
            diag_df = pd.DataFrame(diag_rows)
            diag_tsv = out_dir / "diagnostic_enzymes.tsv"
            diag_df.to_csv(diag_tsv, sep="\t", index=False)
            write_artifact(
                diag_tsv,
                tool="mc_digest_gel",
                title=f"Diagnostic Restriction Enzyme Screen ({first_name} vs {comp_name})",
                skill="cloning-verification",
                inputs=[args.constructs[0], args.compare_construct],
                parameters={"topology": args.topology},
                shape=diag_df.shape,
            )
            diag_tsv_str = str(diag_tsv)
            top_diagnostic = diag_rows[:5]

    gel_png = out_dir / "virtual_gel.png"
    _render_virtual_gel(lanes, args.ladder, args.gel_percent, gel_png)
    if gel_png.is_file():
        write_artifact(
            gel_png,
            tool="mc_digest_gel",
            title=f"Virtual {args.gel_percent:.1f}% Agarose Gel ({args.ladder} ladder)",
            skill="cloning-verification",
            inputs=[str(frag_tsv)],
            parameters={"ladder": args.ladder, "gel_percent": args.gel_percent},
        )

    emit({
        "ok": True,
        "tool": "mc_digest_gel",
        "topology": args.topology,
        "gel_percent": args.gel_percent,
        "ladder": args.ladder,
        "enzymes": canonical_enzymes,
        "lanes": lane_summaries,
        "top_diagnostic_enzymes": top_diagnostic,
        "artifacts": {
            "digest_fragments_tsv": str(frag_tsv),
            "diagnostic_enzymes_tsv": diag_tsv_str,
            "virtual_gel_png": str(gel_png) if gel_png.is_file() else None,
        },
    })


if __name__ == "__main__":
    main()
