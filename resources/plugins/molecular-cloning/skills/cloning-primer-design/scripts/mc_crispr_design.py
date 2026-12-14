#!/usr/bin/env python3
"""mc_crispr_design: CRISPR sgRNA design, Doench (2014) Rule Set 1 on-target scoring, Hsu (2013) MIT off-target audit & cloning oligos.

Implements published CRISPR design methods natively in Python:
- Dual-strand PAM scanning for SpCas9 (NGG, 20-nt spacer), SpCas9-NG (NG), and Cas12a/Cpf1 (TTTV, 23-nt spacer).
- Published Doench et al. (Nature Biotechnology 2014, 32:1262) Rule Set 1 logistic regression on-target efficiency
  scoring over the 30-mer context `[4bp upstream][20bp spacer][NGG][3bp downstream]`.
- Exact Hsu et al. (Nature Biotechnology 2013, 31:827) MIT off-target mismatch scoring matrix & pairwise damping
  against an optional reference/off-target FASTA (`--offtarget_fasta`).
- QC flags: Pol III terminator (`TTTT`), GC% outside 40-70%, internal Golden Gate restriction sites
  (`BbsI`, `BsmBI`, `BsaI`), and spacer self-complementarity.
- Ready-to-order annealed cloning oligos for `pX330/pX459` (BbsI) or `lentiCRISPRv2` (BsmBI).

Outputs `crispr_sgrnas.tsv`, optional `crispr_offtargets.tsv`, and `crispr_design_overview.png`.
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
    emit,
    fail,
    parse_sequences,
    revcomp,
    setup_matplotlib,
    write_artifact,
)

# Published Doench et al. (Nature Biotechnology 2014) Rule Set 1 logistic regression weights (1-based 30-mer positions)
# 30-mer = [pos 1..4 upstream][pos 5..24 20-nt spacer][pos 25..27 NGG PAM][pos 28..30 downstream]
DOENCH_2014_INTERCEPT = 0.59763615
DOENCH_2014_GC_LOW = -0.2026259    # per GC below 10 in 20-nt spacer
DOENCH_2014_GC_HIGH = -0.1665878   # per GC above 10 in 20-nt spacer
DOENCH_2014_SINGLE: dict[tuple[int, str], float] = {
    (2, "G"): -0.2753771, (3, "A"): -0.3238875, (3, "C"): 0.17212887,
    (4, "C"): -0.1006662, (5, "C"): -0.2018029, (5, "G"): 0.24595663,
    (6, "A"): 0.03644004, (6, "C"): 0.09837684, (7, "C"): -0.7411813,
    (7, "G"): -0.3932644, (12, "A"): -0.466099, (15, "A"): 0.08537695,
    (15, "C"): -0.013814, (16, "A"): 0.27262051, (16, "C"): -0.1190226,
    (16, "T"): -0.2859442, (17, "A"): 0.09745459, (17, "G"): -0.1755462,
    (18, "C"): -0.3457955, (18, "G"): -0.6780964, (19, "A"): 0.22508903,
    (19, "C"): -0.5077941, (20, "G"): -0.4173736, (20, "T"): -0.054307,
    (21, "G"): 0.37989937, (21, "T"): -0.0907126, (22, "C"): 0.05782332,
    (22, "T"): -0.5305673, (23, "T"): -0.8770074, (24, "C"): -0.8762358,
    (24, "G"): 0.27891626, (24, "T"): -0.4031022, (25, "A"): -0.0773007,
    (25, "C"): 0.28793562, (25, "T"): -0.2216372, (28, "G"): -0.6890167,
    (28, "T"): 0.11787758, (29, "C"): -0.1604453, (30, "G"): 0.38634258,
}
DOENCH_2014_DINUC: dict[tuple[int, str], float] = {
    (2, "GT"): -0.6257787, (5, "GC"): 0.30004332, (6, "AA"): -0.8348362,
    (6, "TA"): 0.76062777, (7, "GG"): -0.4908167, (12, "GG"): -1.5169074,
    (12, "TA"): 0.7092612, (12, "TC"): 0.49629861, (13, "TT"): -0.5868739,
    (14, "GG"): -0.3345637, (16, "GA"): 0.76384993, (16, "GC"): -0.5370252,
    (17, "TG"): -0.7981461, (18, "GG"): -0.6668087, (19, "TC"): 0.35318325,
    (20, "CC"): 0.74807209, (20, "TG"): -0.3672668, (21, "AC"): 0.56820913,
    (21, "CG"): 0.32907207, (21, "GA"): -0.8364568, (21, "GG"): -0.7822076,
    (22, "TC"): -1.029693, (23, "CG"): 0.85619782, (23, "CT"): -0.4632077,
    (24, "AA"): -0.5794924, (24, "AG"): 0.64907554, (25, "AG"): -0.0773007,
    (25, "CG"): 0.28793562, (25, "TG"): -0.2216372, (28, "GT"): 0.11787758,
    (29, "GG"): -0.69774,
}

# Published Hsu et al. (Nature Biotechnology 2013) MIT position-specific mismatch weights (5'->3', positions 1..20)
HSU_2013_M = [
    0.0, 0.0, 0.014, 0.0, 0.0, 0.395, 0.317, 0.0, 0.389, 0.079,
    0.445, 0.508, 0.613, 0.851, 0.732, 0.828, 0.615, 0.804, 0.685, 0.583,
]

GOLDEN_GATE_SITES = {
    "BbsI": ("GAAGAC", "GTCTTC"),
    "BsmBI": ("CGTCTC", "GAGACG"),
    "BsaI": ("GGTCTC", "GAGACC"),
}


def _doench_2014_score(ctx30: str) -> float:
    """Compute exact Doench et al. (2014) Rule Set 1 on-target efficiency score in [0, 1]."""
    if len(ctx30) != 30:
        return 0.5
    s = ctx30.upper()
    spacer = s[4:24]
    gc = spacer.count("G") + spacer.count("C")
    score = DOENCH_2014_INTERCEPT
    if gc < 10:
        score += (10 - gc) * DOENCH_2014_GC_LOW
    elif gc > 10:
        score += (gc - 10) * DOENCH_2014_GC_HIGH
    for (pos1, nt), w in DOENCH_2014_SINGLE.items():
        if s[pos1 - 1] == nt:
            score += w
    for (pos1, di), w in DOENCH_2014_DINUC.items():
        if s[pos1 - 1 : pos1 + 1] == di:
            score += w
    return float(1.0 / (1.0 + math.exp(-score)))


def _hsu_mit_hit_score(spacer: str, target: str) -> float:
    """Exact Hsu et al. (2013) MIT pairwise off-target cutting score (0..100) for a 20-nt spacer vs target."""
    if len(spacer) != 20 or len(target) != 20:
        return 0.0
    mismatches = [i for i in range(20) if spacer[i] != target[i]]
    n_mm = len(mismatches)
    if n_mm == 0:
        return 100.0
    if n_mm > 4:
        return 0.0
    t1 = 1.0
    for i in mismatches:
        t1 *= (1.0 - HSU_2013_M[i])
    if n_mm == 1:
        t2 = 1.0
    else:
        mean_dist = (mismatches[-1] - mismatches[0]) / float(n_mm - 1)
        t2 = 1.0 / (((19.0 - mean_dist) / 19.0) * 4.0 + 1.0)
    t3 = 1.0 / (n_mm * n_mm)
    return float(100.0 * t1 * t2 * t3)


def _has_self_complementarity(spacer: str, min_stem: int = 6) -> bool:
    rc = revcomp(spacer)
    n = len(spacer)
    for i in range(n - min_stem + 1):
        sub = spacer[i : i + min_stem]
        if sub in rc:
            return True
    return False


def _scan_guides(seq: str, seq_id: str, nuclease: str, vector: str) -> list[dict[str, Any]]:
    """Scan both strands for PAM-matched CRISPR sgRNAs and score efficiency + cloning oligos."""
    seq_u = seq.upper()
    rc_seq = revcomp(seq_u)
    n = len(seq_u)
    guides: list[dict[str, Any]] = []

    for strand, s in (("+", seq_u), ("-", rc_seq)):
        if nuclease in ("SpCas9", "SpCas9-NG"):
            spacer_len = 20
            pam_len = 3 if nuclease == "SpCas9" else 2
            for i in range(4, n - spacer_len - pam_len - 3):
                spacer = s[i : i + spacer_len]
                pam = s[i + spacer_len : i + spacer_len + pam_len]
                if any(c not in "ACGT" for c in spacer + pam):
                    continue
                if nuclease == "SpCas9" and not pam.endswith("GG"):
                    continue
                if nuclease == "SpCas9-NG" and not pam.endswith("G"):
                    continue
                ctx30 = s[i - 4 : i + 26] if nuclease == "SpCas9" else (s[i - 4 : i + 24] + pam + "G" + s[i + 26 : i + 29])
                doench = _doench_2014_score(ctx30) if len(ctx30) == 30 else 0.5
                cut_0 = i + 17  # 3 bp upstream of PAM
                genomic_start = (i + 1) if strand == "+" else (n - (i + spacer_len) + 1)
                genomic_cut = (cut_0 + 1) if strand == "+" else (n - cut_0)
                gc_pct = 100.0 * (spacer.count("G") + spacer.count("C")) / spacer_len
                flags = []
                if "TTTT" in spacer:
                    flags.append("pol3_terminator_TTTT")
                if not (40.0 <= gc_pct <= 70.0):
                    flags.append(f"gc_out_of_40_70({gc_pct:.0f}%)")
                if _has_self_complementarity(spacer, 6):
                    flags.append("self_comp_6bp")
                for enz, motifs in GOLDEN_GATE_SITES.items():
                    if any(m in spacer for m in motifs):
                        flags.append(f"internal_{enz}")
                # Standard U6 promoter cloning oligos (prepend G if 5' base != G)
                ins_top = spacer if spacer.startswith("G") else ("G" + spacer)
                top_oligo = f"CACC{ins_top}"
                bot_oligo = f"AAAC{revcomp(ins_top)}"
                guides.append({
                    "target_id": seq_id,
                    "strand": strand,
                    "start_bp": genomic_start,
                    "cut_site_bp": genomic_cut,
                    "spacer": spacer,
                    "pam": pam,
                    "gc_pct": round(gc_pct, 1),
                    "doench2014_score": round(doench, 4),
                    "qc_flags": ";".join(flags) if flags else "none",
                    "cloning_vector": vector,
                    "oligo_top_5to3": top_oligo,
                    "oligo_bottom_5to3": bot_oligo,
                })
        elif nuclease == "Cas12a":
            spacer_len = 23
            for i in range(0, n - 4 - spacer_len):
                pam = s[i : i + 4]
                spacer = s[i + 4 : i + 4 + spacer_len]
                if any(c not in "ACGT" for c in spacer + pam):
                    continue
                if not (pam.startswith("TTT") and pam[3] in "ACG"):
                    continue
                gc_pct = 100.0 * (spacer.count("G") + spacer.count("C")) / spacer_len
                cut_0 = i + 4 + 18
                genomic_start = (i + 5) if strand == "+" else (n - (i + 4 + spacer_len) + 1)
                genomic_cut = (cut_0 + 1) if strand == "+" else (n - cut_0)
                flags = []
                if "TTTT" in spacer:
                    flags.append("pol3_terminator_TTTT")
                if not (35.0 <= gc_pct <= 70.0):
                    flags.append(f"gc_out_of_35_70({gc_pct:.0f}%)")
                if _has_self_complementarity(spacer, 6):
                    flags.append("self_comp_6bp")
                # Cas12a heuristic balance score around optimal 45-60% GC
                doench = max(0.05, min(0.95, 1.0 - abs(gc_pct - 52.0) / 50.0))
                guides.append({
                    "target_id": seq_id,
                    "strand": strand,
                    "start_bp": genomic_start,
                    "cut_site_bp": genomic_cut,
                    "spacer": spacer,
                    "pam": pam,
                    "gc_pct": round(gc_pct, 1),
                    "doench2014_score": round(doench, 4),
                    "qc_flags": ";".join(flags) if flags else "none",
                    "cloning_vector": vector,
                    "oligo_top_5to3": f"AGAT{spacer}",
                    "oligo_bottom_5to3": f"AAAA{revcomp(spacer)}",
                })
    return guides


def _scan_offtargets_mit(
    guides: list[dict[str, Any]], offtarget_seqs: list[tuple[str, str]], max_mismatches: int = 4
) -> list[dict[str, Any]]:
    """Scan SpCas9 20-nt spacers against reference FASTA NGG/NAG sites using Hsu (2013) MIT specificity."""
    ref_sites: list[tuple[str, str, int, str, str]] = []
    for rid, rseq in offtarget_seqs:
        ru = rseq.upper()
        rc = revcomp(ru)
        L = len(ru)
        for strand, s in (("+", ru), ("-", rc)):
            for i in range(0, L - 23):
                pam = s[i + 20 : i + 23]
                if pam.endswith("GG") or pam.endswith("AG"):
                    site = s[i : i + 20]
                    if all(c in "ACGT" for c in site):
                        pos = (i + 1) if strand == "+" else (L - (i + 20) + 1)
                        ref_sites.append((rid, strand, pos, site, pam))

    ot_rows: list[dict[str, Any]] = []
    for g in guides:
        sp = g["spacer"]
        if len(sp) != 20:
            g["mit_specificity_score"] = np.nan
            g["n_offtargets_le4mm"] = 0
            continue
        sum_scores = 0.0
        n_ot = 0
        exact_seen = 0
        for rid, strand, pos, site, pam in ref_sites:
            mm = sum(1 for a, b in zip(sp, site) if a != b)
            if mm > max_mismatches:
                continue
            if mm == 0 and exact_seen == 0:
                exact_seen += 1
                continue  # skip the primary on-target hit once
            sc = _hsu_mit_hit_score(sp, site)
            if pam.endswith("AG"):
                sc *= 0.2  # NAG non-canonical PAM attenuation
            sum_scores += sc
            n_ot += 1
            ot_rows.append({
                "spacer": sp,
                "offtarget_seq_id": rid,
                "strand": strand,
                "pos_bp": pos,
                "offtarget_site": site,
                "pam": pam,
                "mismatches": mm,
                "mit_hit_score": round(sc, 3),
            })
        # Hsu et al. (2013) aggregate guide specificity: 100 / (100 + sum_offtarget_scores) * 100
        mit_spec = 100.0 / (1.0 + sum_scores / 100.0)
        g["mit_specificity_score"] = round(mit_spec, 2)
        g["n_offtargets_le4mm"] = n_ot
    return ot_rows


def _plot_crispr_overview(df: pd.DataFrame, out_png: Path) -> None:
    plt = setup_matplotlib()
    if plt is None or df.empty:
        return
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.4), dpi=220)
    clean_mask = df["qc_flags"] == "none"
    axes[0].scatter(df.loc[~clean_mask, "cut_site_bp"], df.loc[~clean_mask, "doench2014_score"], c="#94a3b8", s=28, alpha=0.6, label="QC flagged")
    axes[0].scatter(df.loc[clean_mask, "cut_site_bp"], df.loc[clean_mask, "doench2014_score"], c="#0f766e", s=45, edgecolor="white", lw=0.4, label="QC clean")
    axes[0].axhline(0.6, color="#b91c1c", linestyle="--", lw=1.0, label="High efficiency (>=0.6)")
    axes[0].set_xlabel("Cut Site Position (bp)")
    axes[0].set_ylabel("Doench 2014 On-Target Score")
    axes[0].set_title("sgRNA On-Target Efficiency Along Target")
    axes[0].legend(frameon=False, fontsize=8)

    axes[1].hist(df["doench2014_score"].dropna(), bins=18, color="#2563eb", edgecolor="white", alpha=0.85)
    axes[1].set_xlabel("Doench 2014 Score")
    axes[1].set_ylabel("Candidate sgRNAs")
    axes[1].set_title("On-Target Efficiency Distribution")
    fig.tight_layout()
    fig.savefig(out_png, dpi=220)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser(description="CRISPR sgRNA design with Doench 2014 on-target & Hsu 2013 MIT off-target scoring")
    ap.add_argument("--target", required=True, help="Target gene/amplicon FASTA or GenBank file")
    ap.add_argument("--output_dir", required=True, help="Output directory")
    ap.add_argument("--nuclease", default="SpCas9", choices=["SpCas9", "SpCas9-NG", "Cas12a"], help="CRISPR nuclease & PAM")
    ap.add_argument("--vector", default="pX330_BbsI", choices=["pX330_BbsI", "lentiCRISPRv2_BsmBI", "Cas12a_BsmBI"], help="Cloning vector overhang format")
    ap.add_argument("--offtarget_fasta", default="", help="Optional reference/background FASTA for Hsu 2013 MIT off-target scoring")
    ap.add_argument("--top_n", type=int, default=20, help="Number of top-ranked sgRNAs to highlight in summary (default 20)")
    args = ap.parse_args()

    tpath = Path(args.target)
    if not tpath.is_file():
        fail(f"Target sequence file not found: {tpath}")
    recs = parse_sequences(tpath)
    if not recs:
        fail(f"No DNA sequences parsed from {tpath}")

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    guides: list[dict[str, Any]] = []
    for rec in recs:
        guides.extend(_scan_guides(str(rec["seq"]), str(rec.get("id") or tpath.stem), args.nuclease, args.vector))
    if not guides:
        fail(f"No {args.nuclease} PAM sites found in {tpath}")

    ot_rows: list[dict[str, Any]] = []
    if args.offtarget_fasta.strip():
        ot_path = Path(args.offtarget_fasta)
        if not ot_path.is_file():
            fail(f"--offtarget_fasta not found: {ot_path}")
        ot_recs = [(str(r.get("id") or ot_path.stem), str(r["seq"])) for r in parse_sequences(ot_path)]
        ot_rows = _scan_offtargets_mit(guides, ot_recs)

    # Rank: QC-clean first, then MIT specificity (if computed), then Doench 2014 score
    for g in guides:
        mit = g.get("mit_specificity_score")
        spec_norm = (float(mit) / 100.0) if (mit is not None and np.isfinite(mit)) else 1.0
        qc_pen = 0.0 if g["qc_flags"] == "none" else -0.25
        g["composite_rank_score"] = round(0.65 * g["doench2014_score"] + 0.35 * spec_norm + qc_pen, 4)

    guides.sort(key=lambda g: g["composite_rank_score"], reverse=True)
    for rk, g in enumerate(guides, 1):
        g["rank"] = rk

    df = pd.DataFrame(guides)
    sgrna_tsv = out_dir / "crispr_sgrnas.tsv"
    df.to_csv(sgrna_tsv, sep="\t", index=False)
    params = {"nuclease": args.nuclease, "vector": args.vector, "offtarget_fasta": args.offtarget_fasta or None}
    write_artifact(sgrna_tsv, tool="mc_crispr_design", title="CRISPR sgRNA Candidates, Doench 2014 Scores & Cloning Oligos", skill="cloning-primer-design", inputs=[str(tpath)], parameters=params, shape=df.shape)

    ot_tsv = None
    if ot_rows:
        ot_df = pd.DataFrame(ot_rows).sort_values("mit_hit_score", ascending=False)
        ot_tsv = out_dir / "crispr_offtargets.tsv"
        ot_df.to_csv(ot_tsv, sep="\t", index=False)
        write_artifact(ot_tsv, tool="mc_crispr_design", title="Hsu 2013 MIT Off-Target Hit Table", skill="cloning-primer-design", inputs=[str(tpath), args.offtarget_fasta], parameters=params, shape=ot_df.shape)

    plot_png = out_dir / "crispr_design_overview.png"
    _plot_crispr_overview(df, plot_png)
    if plot_png.is_file():
        write_artifact(plot_png, tool="mc_crispr_design", title="CRISPR sgRNA On-Target Efficiency Overview", skill="cloning-primer-design", inputs=[str(sgrna_tsv)], parameters=params)

    emit({
        "ok": True,
        "tool": "mc_crispr_design",
        "nuclease": args.nuclease,
        "n_candidates": len(df),
        "n_qc_clean": int((df["qc_flags"] == "none").sum()),
        "top_guides": df.head(min(args.top_n, 5))[["rank", "target_id", "strand", "cut_site_bp", "spacer", "pam", "doench2014_score", "qc_flags", "oligo_top_5to3"]].to_dict(orient="records"),
        "artifacts": {
            "crispr_sgrnas_tsv": str(sgrna_tsv),
            "crispr_offtargets_tsv": str(ot_tsv) if ot_tsv else None,
            "overview_png": str(plot_png) if plot_png.is_file() else None,
        },
    })


if __name__ == "__main__":
    main()
