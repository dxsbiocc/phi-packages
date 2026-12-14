#!/usr/bin/env python3
"""
CRISPResso2-Style Amplicon Sequencing Editing Outcome Quantification.

Implements the core CRISPResso2 (Clement et al., Nat. Biotechnol. 2019) algorithm:
  1. Deduplicates FASTQ/FASTQ.GZ/FASTA amplicon reads (with optional Phred Q filter)
     and performs exact affine-gap Needleman-Wunsch global alignment against the
     reference amplicon (and optional expected HDR amplicon).
  2. Locates the exact nuclease cleavage cut site (SpCas9: 3 bp upstream of PAM;
     Cas12a: 18 bp downstream of PAM) and evaluates edits within the centered
     quantification window (--quant_window, default +/-3 bp).
  3. Classifies every aligned read as UNMODIFIED, HDR, NHEJ_DEL, NHEJ_INS, or
     NHEJ_SUB, and computes exact frameshift (|indel| % 3 != 0) vs in-frame rates.
  4. Outputs crispr_edit_summary.tsv, crispr_allele_table.tsv, and
     crispr_edit_profile.png.
"""

from __future__ import annotations

import argparse
import gzip
import sys
from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def read_single_fasta(path: Path) -> Tuple[str, str]:
    name = path.stem
    parts: List[str] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        s = line.strip()
        if not s:
            continue
        if s.startswith(">"):
            if parts:
                break
            name = s[1:].split()[0]
        else:
            parts.append(s.upper())
    seq = "".join(ch for ch in "".join(parts) if ch in "ACGTN")
    if not seq:
        raise ValueError(f"Empty FASTA sequence in {path}")
    return name, seq


def read_amplicon_reads(path: Path, min_avg_q: float = 20.0) -> Tuple[Counter, int, int]:
    """Read FASTQ/FASTQ.GZ/FASTA and return (Counter[seq], n_total, n_qc_pass)."""
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    counts: Counter = Counter()
    n_total = 0
    n_pass = 0
    with opener(path, "rt", encoding="utf-8", errors="ignore") as fh:
        first = fh.readline()
        if not first:
            return counts, 0, 0
        if first.startswith("@"):
            # FASTQ
            while first:
                seq = fh.readline().strip().upper()
                _plus = fh.readline()
                qual = fh.readline().strip()
                n_total += 1
                if seq:
                    avg_q = (sum(ord(c) - 33 for c in qual) / len(qual)) if qual else 40.0
                    if avg_q >= min_avg_q:
                        counts[seq] += 1
                        n_pass += 1
                first = fh.readline()
        elif first.startswith(">"):
            # FASTA
            cur: List[str] = []
            for line in fh:
                s = line.strip()
                if s.startswith(">"):
                    if cur:
                        n_total += 1
                        counts["".join(cur).upper()] += 1
                        n_pass += 1
                        cur = []
                elif s:
                    cur.append(s)
            if cur:
                n_total += 1
                counts["".join(cur).upper()] += 1
                n_pass += 1
        else:
            raise ValueError(f"Unrecognized read format in {path} (expected FASTQ '@' or FASTA '>').")
    return counts, n_total, n_pass


def find_cleavage_site(ref: str, guide: str, nuclease: str) -> Tuple[int, str]:
    """Return 0-based cleavage index on `ref` and strand ('+' or '-')."""
    g = guide.strip().upper()
    idx = ref.find(g)
    if idx != -1:
        # SpCas9 cuts 3 bp upstream of PAM (i.e., at pos len(g) - 3 inside spacer)
        # Cas12a cuts ~18 bp downstream of PAM (i.e., at pos 18 inside spacer)
        cut = (idx + len(g) - 3) if nuclease == "SpCas9" else (idx + min(18, len(g)))
        return cut, "+"
    rc = revcomp(g)
    idx_rc = ref.find(rc)
    if idx_rc != -1:
        cut = (idx_rc + 3) if nuclease == "SpCas9" else (idx_rc + max(0, len(rc) - 18))
        return cut, "-"
    raise ValueError(f"Guide sequence '{g}' (or reverse complement) not found in reference amplicon.")


def nw_align(ref: str, read: str, match: int = 2, mismatch: int = -2, gap_open: int = -5, gap_ext: int = -1) -> Tuple[str, str, int]:
    """Exact Needleman-Wunsch alignment with affine gap penalties (Gotoh 1982)."""
    n, m = len(ref), len(read)
    NEG_INF = -10**9
    M = np.full((n + 1, m + 1), NEG_INF, dtype=np.int32)
    Ix = np.full((n + 1, m + 1), NEG_INF, dtype=np.int32)  # gap in read (deletion from ref)
    Iy = np.full((n + 1, m + 1), NEG_INF, dtype=np.int32)  # gap in ref (insertion in read)
    tb_M = np.zeros((n + 1, m + 1), dtype=np.int8)
    tb_Ix = np.zeros((n + 1, m + 1), dtype=np.int8)
    tb_Iy = np.zeros((n + 1, m + 1), dtype=np.int8)

    M[0, 0] = 0
    for i in range(1, n + 1):
        Ix[i, 0] = gap_open + (i - 1) * gap_ext
        tb_Ix[i, 0] = 1
    for j in range(1, m + 1):
        Iy[0, j] = gap_open + (j - 1) * gap_ext
        tb_Iy[0, j] = 2

    for i in range(1, n + 1):
        ri = ref[i - 1]
        for j in range(1, m + 1):
            sc = match if ri == read[j - 1] else mismatch
            # Match/mismatch state
            v0, v1, v2 = M[i - 1, j - 1], Ix[i - 1, j - 1], Iy[i - 1, j - 1]
            if v0 >= v1 and v0 >= v2:
                M[i, j] = v0 + sc
                tb_M[i, j] = 0
            elif v1 >= v2:
                M[i, j] = v1 + sc
                tb_M[i, j] = 1
            else:
                M[i, j] = v2 + sc
                tb_M[i, j] = 2

            # Deletion from ref (Ix)
            d_open = M[i - 1, j] + gap_open
            d_ext = Ix[i - 1, j] + gap_ext
            if d_open >= d_ext:
                Ix[i, j] = d_open
                tb_Ix[i, j] = 0
            else:
                Ix[i, j] = d_ext
                tb_Ix[i, j] = 1

            # Insertion in read (Iy)
            i_open = M[i, j - 1] + gap_open
            i_ext = Iy[i, j - 1] + gap_ext
            if i_open >= i_ext:
                Iy[i, j] = i_open
                tb_Iy[i, j] = 0
            else:
                Iy[i, j] = i_ext
                tb_Iy[i, j] = 2

    # Traceback
    end_scores = (M[n, m], Ix[n, m], Iy[n, m])
    state = int(np.argmax(end_scores))
    best_score = int(end_scores[state])

    aln_r: List[str] = []
    aln_q: List[str] = []
    i, j = n, m
    while i > 0 or j > 0:
        if state == 0:
            prev_s = int(tb_M[i, j])
            aln_r.append(ref[i - 1])
            aln_q.append(read[j - 1])
            i -= 1
            j -= 1
            state = prev_s
        elif state == 1:
            prev_s = int(tb_Ix[i, j])
            aln_r.append(ref[i - 1])
            aln_q.append("-")
            i -= 1
            state = prev_s
        else:
            prev_s = int(tb_Iy[i, j])
            aln_r.append("-")
            aln_q.append(read[j - 1])
            j -= 1
            state = prev_s

    aln_r.reverse()
    aln_q.reverse()
    return "".join(aln_r), "".join(aln_q), best_score


def classify_alignment(
    aln_ref: str,
    aln_read: str,
    cut_site: int,
    window: int,
    hdr_aln_read: Optional[str] = None,
) -> Tuple[str, int, int, int, int, str]:
    """
    Evaluate edits overlapping [cut_site - window, cut_site + window] on reference coordinates.
    Returns (category, net_indel, n_del, n_ins, n_sub, window_allele_str).
    """
    win_start = cut_site - window
    win_end = cut_site + window
    ref_pos = 0
    n_del = 0
    n_ins = 0
    n_sub = 0
    win_chars: List[str] = []

    for r_ch, q_ch in zip(aln_ref, aln_read):
        in_win = (win_start <= ref_pos <= win_end)
        if r_ch == "-":
            # Insertion immediately before ref_pos
            if in_win:
                n_ins += 1
                win_chars.append(q_ch.lower())
        else:
            if in_win:
                win_chars.append(q_ch)
                if q_ch == "-":
                    n_del += 1
                elif q_ch != r_ch and q_ch != "N":
                    n_sub += 1
            ref_pos += 1

    net_indel = n_ins - n_del
    win_allele = "".join(win_chars)
    if hdr_aln_read is not None and aln_read == hdr_aln_read:
        return "HDR", net_indel, n_del, n_ins, n_sub, win_allele
    if n_del == 0 and n_ins == 0 and n_sub == 0:
        return "UNMODIFIED", 0, 0, 0, 0, win_allele
    if n_del > 0 and n_ins == 0:
        return "NHEJ_DEL", net_indel, n_del, n_ins, n_sub, win_allele
    if n_ins > 0 and n_del == 0:
        return "NHEJ_INS", net_indel, n_del, n_ins, n_sub, win_allele
    if n_del > 0 and n_ins > 0:
        return "NHEJ_COMPLEX", net_indel, n_del, n_ins, n_sub, win_allele
    return "NHEJ_SUB", 0, 0, 0, n_sub, win_allele


def make_figure(
    cat_counts: Dict[str, int],
    indel_hist: Dict[int, int],
    n_aligned: int,
    frameshift_pct: float,
    out_png: Path,
) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.8), dpi=180)
    plt.rcParams.update({"font.size": 9.5})

    # Panel A: Editing Outcome Breakdown
    ax0 = axes[0]
    order = ["UNMODIFIED", "HDR", "NHEJ_DEL", "NHEJ_INS", "NHEJ_SUB", "NHEJ_COMPLEX"]
    palette = {
        "UNMODIFIED": "#94A3B8",
        "HDR": "#16A34A",
        "NHEJ_DEL": "#DC2626",
        "NHEJ_INS": "#2563EB",
        "NHEJ_SUB": "#D97706",
        "NHEJ_COMPLEX": "#7C3AED",
    }
    present = [k for k in order if cat_counts.get(k, 0) > 0]
    pcts = [cat_counts[k] / max(n_aligned, 1) * 100.0 for k in present]
    bars = ax0.bar(present, pcts, color=[palette[k] for k in present], alpha=0.85, edgecolor="#1E293B", linewidth=0.7)
    for b, p in zip(bars, pcts):
        ax0.text(b.get_x() + b.get_width() / 2, b.get_height() + 1.2, f"{p:.1f}%", ha="center", va="bottom", fontsize=8.5)
    ax0.set_ylim(0, max(pcts + [10]) * 1.18)
    ax0.set_ylabel("Aligned Reads (%)")
    ax0.set_title(f"A. Editing Outcomes (n={n_aligned}, Frameshift={frameshift_pct:.1f}%)", fontweight="bold")
    ax0.tick_params(axis="x", rotation=20)
    ax0.spines["top"].set_visible(False)
    ax0.spines["right"].set_visible(False)

    # Panel B: Indel Size Distribution (non-zero indels)
    ax1 = axes[1]
    nz = {k: v for k, v in indel_hist.items() if k != 0}
    if nz:
        xs = sorted(nz.keys())
        ys = [nz[k] / max(n_aligned, 1) * 100.0 for k in xs]
        colors = ["#DC2626" if (abs(k) % 3 != 0) else "#0D9488" for k in xs]
        ax1.bar(xs, ys, color=colors, alpha=0.85, edgecolor="#1E293B", linewidth=0.6)
        ax1.axvline(0, color="#334155", linestyle="--", linewidth=0.9)
        from matplotlib.patches import Patch
        ax1.legend(
            handles=[
                Patch(facecolor="#DC2626", label="Frameshift (|indel| % 3 != 0)"),
                Patch(facecolor="#0D9488", label="In-frame (|indel| % 3 == 0)"),
            ],
            frameon=False,
            fontsize=8.3,
        )
        ax1.set_xlabel("Net Indel Size (bp; negative = deletion, positive = insertion)")
        ax1.set_ylabel("Aligned Reads (%)")
        ax1.set_title("B. Indel Size Spectrum & Reading-Frame Impact", fontweight="bold")
    else:
        ax1.text(0.5, 0.5, "No indels detected in quantification window", ha="center", va="center", transform=ax1.transAxes)
        ax1.set_title("B. Indel Size Spectrum", fontweight="bold")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    plt.tight_layout()
    fig.savefig(out_png, dpi=180, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="CRISPResso2-style Amplicon Editing Outcome Quantification (NHEJ/HDR/Frameshift)."
    )
    parser.add_argument("--reads", required=True, help="Amplicon sequencing reads (.fastq, .fastq.gz, or .fasta).")
    parser.add_argument("--amplicon_fasta", required=True, help="Reference WT amplicon FASTA file.")
    parser.add_argument("--guide_seq", required=True, help="20-23 nt sgRNA/crRNA spacer sequence (without PAM).")
    parser.add_argument("--output_dir", required=True, help="Output directory for editing summary, allele table, and figure.")
    parser.add_argument("--hdr_amplicon", default=None, help="Optional expected HDR edited amplicon FASTA file.")
    parser.add_argument("--nuclease", choices=["SpCas9", "Cas12a"], default="SpCas9", help="Nuclease cleavage offset model (default: SpCas9).")
    parser.add_argument("--quant_window", type=int, default=3, help="Quantification window half-width around cut site in bp (default: 3).")
    parser.add_argument("--min_avg_q", type=float, default=20.0, help="Minimum mean Phred Q-score per FASTQ read (default: 20.0).")
    parser.add_argument("--min_identity", type=float, default=0.60, help="Minimum alignment identity to reference amplicon (default: 0.60).")
    args = parser.parse_args()

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    amp_name, ref_seq = read_single_fasta(Path(args.amplicon_fasta))
    cut_site, strand = find_cleavage_site(ref_seq, args.guide_seq, args.nuclease)

    hdr_seq: Optional[str] = None
    if args.hdr_amplicon:
        _, hdr_seq = read_single_fasta(Path(args.hdr_amplicon))

    read_counts, n_total, n_qc_pass = read_amplicon_reads(Path(args.reads), min_avg_q=args.min_avg_q)
    if n_qc_pass == 0:
        print("ERROR: Zero reads passed quality filtering.", file=sys.stderr)
        sys.exit(1)

    cat_counts: Counter = Counter()
    indel_hist: Counter = Counter()
    allele_records: List[Dict[str, object]] = []
    n_aligned = 0
    n_frameshift = 0
    n_inframe_indel = 0

    for seq, cnt in read_counts.most_common():
        # Check forward vs reverse complement orientation
        aln_r, aln_q, sc = nw_align(ref_seq, seq)
        rc_seq = revcomp(seq)
        # Only test revcomp if forward identity is low
        matches = sum(1 for a, b in zip(aln_r, aln_q) if a == b and a != "-")
        ident = matches / max(len(ref_seq), 1)
        if ident < 0.70:
            aln_r2, aln_q2, sc2 = nw_align(ref_seq, rc_seq)
            if sc2 > sc:
                aln_r, aln_q, sc = aln_r2, aln_q2, sc2
                seq = rc_seq
                matches = sum(1 for a, b in zip(aln_r, aln_q) if a == b and a != "-")
                ident = matches / max(len(ref_seq), 1)

        if ident < args.min_identity:
            continue

        n_aligned += cnt
        # Check exact HDR match first when hdr_seq provided
        is_hdr = False
        if hdr_seq is not None:
            if seq == hdr_seq:
                is_hdr = True
            else:
                h_r, h_q, _ = nw_align(hdr_seq, seq)
                h_mm = sum(1 for a, b in zip(h_r, h_q) if a != b)
                if h_mm == 0:
                    is_hdr = True

        cat, net_indel, n_del, n_ins, n_sub, win_allele = classify_alignment(aln_r, aln_q, cut_site, args.quant_window)
        if is_hdr:
            cat = "HDR"

        cat_counts[cat] += cnt
        indel_hist[net_indel] += cnt
        if net_indel != 0:
            if abs(net_indel) % 3 != 0:
                n_frameshift += cnt
            else:
                n_inframe_indel += cnt

        allele_records.append({
            "category": cat,
            "read_count": cnt,
            "pct_aligned": 0.0,
            "net_indel_bp": net_indel,
            "n_del_bp": n_del,
            "n_ins_bp": n_ins,
            "n_sub_bp": n_sub,
            "is_frameshift": (net_indel != 0 and abs(net_indel) % 3 != 0),
            "window_allele": win_allele,
            "aligned_read_seq": aln_q,
        })

    if n_aligned == 0:
        print("ERROR: No reads aligned to reference amplicon above --min_identity.", file=sys.stderr)
        sys.exit(1)

    allele_df = pd.DataFrame(allele_records)
    allele_df["pct_aligned"] = allele_df["read_count"] / n_aligned * 100.0
    allele_df = allele_df.sort_values("read_count", ascending=False).reset_index(drop=True)
    allele_df.to_csv(out_dir / "crispr_allele_table.tsv", sep="\t", index=False)

    n_unmod = cat_counts.get("UNMODIFIED", 0)
    n_hdr = cat_counts.get("HDR", 0)
    n_nhej = n_aligned - n_unmod - n_hdr
    editing_eff = (n_aligned - n_unmod) / n_aligned * 100.0
    hdr_pct = n_hdr / n_aligned * 100.0
    nhej_pct = n_nhej / n_aligned * 100.0
    frameshift_pct = n_frameshift / n_aligned * 100.0

    summary_df = pd.DataFrame([{
        "amplicon": amp_name,
        "nuclease": args.nuclease,
        "guide_strand": strand,
        "cleavage_pos_0based": cut_site,
        "quant_window_bp": args.quant_window,
        "reads_total": n_total,
        "reads_qc_pass": n_qc_pass,
        "reads_aligned": n_aligned,
        "unmodified_pct": round(n_unmod / n_aligned * 100.0, 3),
        "total_edited_pct": round(editing_eff, 3),
        "hdr_pct": round(hdr_pct, 3),
        "nhej_pct": round(nhej_pct, 3),
        "frameshift_pct": round(frameshift_pct, 3),
        "inframe_indel_pct": round(n_inframe_indel / n_aligned * 100.0, 3),
    }])
    summary_df.to_csv(out_dir / "crispr_edit_summary.tsv", sep="\t", index=False)
    make_figure(dict(cat_counts), dict(indel_hist), n_aligned, frameshift_pct, out_dir / "crispr_edit_profile.png")

    print(f"Amplicon '{amp_name}' ({args.nuclease}, cut@{cut_site}, {strand}): {n_aligned}/{n_total} reads aligned.")
    print(f"Total edited: {editing_eff:.2f}% | HDR: {hdr_pct:.2f}% | NHEJ: {nhej_pct:.2f}% | Frameshift: {frameshift_pct:.2f}%")


if __name__ == "__main__":
    main()
