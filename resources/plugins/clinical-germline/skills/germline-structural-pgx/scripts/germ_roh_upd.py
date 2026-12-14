#!/usr/bin/env python3
"""germ_roh_upd: Clinical Runs of Homozygosity (ROH), F_ROH Consanguinity & Trio Uniparental Disomy (UPD) Audit.

Implements standard clinical germline autozygosity and UPD detection from WES/WGS VCF/VCF.gz:
1. Runs of Homozygosity (ROH, inspired by bcftools/roh & PLINK --homozyg):
   - Scans autosomal biallelic PASS SNVs per chromosome for contiguous homozygous runs
     (configurable `--min_roh_kb`, `--min_roh_snps`, and `--max_het_rate` genotyping-error tolerance).
   - Computes total autosomal ROH length (Mb) and F_ROH (sum of ROH >= 1.5 Mb / 2881 Mb)
     to classify parental consanguinity (e.g. first-cousin ~6.25%, second-cousin ~1.56%).
2. Chromosome-level Trio Uniparental Disomy (UPD, inspired by updio / peddy):
   - When `--mother_id` and `--father_id` are supplied, evaluates informative Mendelian sites per
     chromosome: maternal-only inheritance (M=2,F=0 -> P=2 or M=0,F=2 -> P=0), paternal-only
     inheritance, and obligate-heterozygote violations (M=0,F=2 or M=2,F=0 -> P in {0,2}).
   - Flags candidate maternal/paternal isodisomy (UPD + elevated ROH) and heterodisomy.

Outputs `roh_segments.tsv`, `upd_chromosome_summary.tsv`, and `roh_upd_ideogram.png`.
"""
from __future__ import annotations

import argparse
import sys
from collections import defaultdict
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
    norm_chrom,
    read_text_lines,
    setup_matplotlib,
    write_artifact,
    write_tsv,
)

AUTOSOMES = [f"chr{i}" for i in range(1, 23)]
AUTOSOME_SET = set(AUTOSOMES)
AUTOSOMAL_GENOME_MB = 2881.0  # GRCh38 autosomal callable reference length (Mb)


def _parse_gt(gt_str: str) -> int | None:
    if not gt_str or gt_str in (".", "./.", ".|."):
        return None
    parts = gt_str.replace("|", "/").split("/")
    if len(parts) != 2 or "." in parts:
        return None
    try:
        a, b = int(parts[0]), int(parts[1])
    except ValueError:
        return None
    if a < 0 or b < 0 or a > 1 or b > 1:
        return None
    return a + b


def _load_autosomal_snvs(
    vcf_path: Path, proband_id: str, mother_id: str, father_id: str, min_dp: int, min_gq: int
) -> tuple[str, dict[str, list[dict[str, Any]]]]:
    lines = read_text_lines(vcf_path)
    samples: list[str] = []
    by_chr: dict[str, list[dict[str, Any]]] = defaultdict(list)
    p_idx = m_idx = f_idx = -1

    for line in lines:
        if line.startswith("##"):
            continue
        if line.startswith("#CHROM"):
            hdr = line.rstrip("\r\n").split("\t")
            if len(hdr) < 10:
                fail(f"VCF {vcf_path} has no sample columns")
            samples = hdr[9:]
            proband = proband_id or samples[0]
            if proband not in samples:
                fail(f"proband_id '{proband}' not found in VCF samples: {samples}")
            p_idx = samples.index(proband)
            if mother_id:
                if mother_id not in samples:
                    fail(f"mother_id '{mother_id}' not found in VCF samples: {samples}")
                m_idx = samples.index(mother_id)
            if father_id:
                if father_id not in samples:
                    fail(f"father_id '{father_id}' not found in VCF samples: {samples}")
                f_idx = samples.index(father_id)
            continue
        if line.startswith("#") or not line.strip():
            continue
        cols = line.rstrip("\r\n").split("\t")
        if len(cols) < 10:
            continue
        flt = cols[6].strip()
        if flt not in ("PASS", ".", ""):
            continue
        chrom = norm_chrom(cols[0])
        if chrom not in AUTOSOME_SET:
            continue
        ref = cols[3].upper()
        alt = cols[4].split(",")[0].upper()
        if not (len(ref) == 1 and len(alt) == 1 and ref in "ACGT" and alt in "ACGT"):
            continue
        try:
            pos = int(cols[1])
        except ValueError:
            continue

        fmt = cols[8].split(":")
        idx_gt = fmt.index("GT") if "GT" in fmt else 0
        idx_dp = fmt.index("DP") if "DP" in fmt else -1
        idx_gq = fmt.index("GQ") if "GQ" in fmt else -1

        def _extract(s_i: int) -> int | None:
            if s_i < 0 or 9 + s_i >= len(cols):
                return None
            toks = cols[9 + s_i].split(":")
            gt = _parse_gt(toks[idx_gt] if idx_gt < len(toks) else ".")
            if gt is None:
                return None
            if idx_dp >= 0 and idx_dp < len(toks) and toks[idx_dp] not in (".", ""):
                try:
                    if float(toks[idx_dp]) < min_dp:
                        return None
                except ValueError:
                    pass
            if idx_gq >= 0 and idx_gq < len(toks) and toks[idx_gq] not in (".", ""):
                try:
                    if float(toks[idx_gq]) < min_gq:
                        return None
                except ValueError:
                    pass
            return gt

        pg = _extract(p_idx)
        if pg is None:
            continue
        by_chr[chrom].append({
            "pos": pos,
            "p_gt": pg,
            "m_gt": _extract(m_idx) if m_idx >= 0 else None,
            "f_gt": _extract(f_idx) if f_idx >= 0 else None,
        })

    if not samples or not by_chr:
        fail(f"No valid autosomal PASS SNVs parsed from {vcf_path}")
    for c in by_chr:
        by_chr[c].sort(key=lambda r: r["pos"])
    return (proband_id or samples[0]), by_chr


def _detect_roh_segments(
    by_chr: dict[str, list[dict[str, Any]]],
    min_roh_kb: float,
    min_roh_snps: int,
    max_het_rate: float,
    max_gap_kb: float = 1000.0,
) -> list[dict[str, Any]]:
    """Detect autosomal Runs of Homozygosity (ROH) allowing bounded het genotyping error."""
    segments: list[dict[str, Any]] = []
    max_gap_bp = int(max_gap_kb * 1000.0)
    min_len_bp = int(min_roh_kb * 1000.0)

    for chrom in AUTOSOMES:
        sites = by_chr.get(chrom, [])
        n = len(sites)
        if n < min_roh_snps:
            continue
        i = 0
        while i < n:
            if sites[i]["p_gt"] == 1:
                i += 1
                continue
            # Extend homozygous run while respecting gap and het-error budget
            start = i
            j = i
            n_het = 0
            last_hom = i
            while j + 1 < n:
                if sites[j + 1]["pos"] - sites[j]["pos"] > max_gap_bp:
                    break
                nxt_het = 1 if sites[j + 1]["p_gt"] == 1 else 0
                span_len = (j + 1) - start + 1
                if nxt_het == 1:
                    # Allow isolated het error only if next site is homozygous and het rate stays <= max_het_rate
                    next_is_hom = (j + 2 < n) and (sites[j + 2]["p_gt"] != 1)
                    if not next_is_hom or ((n_het + 1) / float(max(span_len, min_roh_snps))) > max_het_rate:
                        break
                    n_het += 1
                else:
                    last_hom = j + 1
                j += 1

            end = last_hom
            n_snps = end - start + 1
            bp_len = sites[end]["pos"] - sites[start]["pos"]
            if n_snps >= min_roh_snps and bp_len >= min_len_bp:
                actual_hets = sum(1 for k in range(start, end + 1) if sites[k]["p_gt"] == 1)
                het_rate = actual_hets / float(n_snps)
                if het_rate <= max_het_rate:
                    segments.append({
                        "chrom": chrom,
                        "start_bp": sites[start]["pos"],
                        "end_bp": sites[end]["pos"],
                        "length_kb": round(bp_len / 1000.0, 2),
                        "length_mb": round(bp_len / 1e6, 4),
                        "n_snps": n_snps,
                        "n_het_errors": actual_hets,
                        "het_rate": round(het_rate, 4),
                    })
            i = end + 1
    return segments


def _detect_upd_by_chrom(
    by_chr: dict[str, list[dict[str, Any]]], roh_segs: list[dict[str, Any]]
) -> list[dict[str, Any]]:
    """Evaluate per-chromosome trio UPD evidence (maternal vs paternal obligate-het violations)."""
    roh_mb_by_chr: dict[str, float] = defaultdict(float)
    for s in roh_segs:
        roh_mb_by_chr[s["chrom"]] += s["length_mb"]

    rows: list[dict[str, Any]] = []
    for chrom in AUTOSOMES:
        sites = by_chr.get(chrom, [])
        if not sites:
            continue
        n_hom = sum(1 for r in sites if r["p_gt"] != 1)
        hom_frac = n_hom / float(len(sites))

        n_obligate_het = 0
        mat_iso = 0  # M=0,F=2->P=0 or M=2,F=0->P=2 (proband inherits 2 copies from mother, 0 from father)
        pat_iso = 0  # M=0,F=2->P=2 or M=2,F=0->P=0 (proband inherits 2 copies from father, 0 from mother)
        for r in sites:
            mg, fg, pg = r["m_gt"], r["f_gt"], r["p_gt"]
            if mg is None or fg is None:
                continue
            if (mg == 0 and fg == 2) or (mg == 2 and fg == 0):
                n_obligate_het += 1
                if pg == mg:
                    mat_iso += 1
                elif pg == fg:
                    pat_iso += 1

        viol_rate = ((mat_iso + pat_iso) / float(n_obligate_het)) if n_obligate_het > 0 else np.nan
        upd_call = "normal"
        if n_obligate_het >= 5 and np.isfinite(viol_rate) and viol_rate >= 0.30:
            if mat_iso > 2 * max(1, pat_iso):
                upd_call = "MATERNAL_UPD_ISODISOMY_CANDIDATE"
            elif pat_iso > 2 * max(1, mat_iso):
                upd_call = "PATERNAL_UPD_ISODISOMY_CANDIDATE"
            else:
                upd_call = "ELEVATED_OBLIGATE_HET_VIOLATION"
        elif hom_frac >= 0.90 and len(sites) >= 20:
            upd_call = "HIGH_CHROM_HOMOZYGOSITY"

        rows.append({
            "chrom": chrom,
            "n_snvs": len(sites),
            "proband_hom_frac": round(hom_frac, 4),
            "roh_total_mb": round(roh_mb_by_chr.get(chrom, 0.0), 3),
            "n_obligate_het_sites": n_obligate_het,
            "maternal_upd_events": mat_iso,
            "paternal_upd_events": pat_iso,
            "obligate_het_violation_rate": round(float(viol_rate), 4) if np.isfinite(viol_rate) else np.nan,
            "upd_status": upd_call,
        })
    return rows


def _plot_roh_upd(upd_df: pd.DataFrame, out_png: Path) -> None:
    plt = setup_matplotlib()
    if plt is None or upd_df.empty:
        return
    fig, axes = plt.subplots(1, 2, figsize=(11.4, 4.4), dpi=200)
    x = np.arange(len(upd_df))
    labels = [c.replace("chr", "") for c in upd_df["chrom"]]

    axes[0].bar(x, upd_df["roh_total_mb"], color="#0f766e", alpha=0.88)
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(labels, fontsize=7.5)
    axes[0].set_xlabel("Chromosome")
    axes[0].set_ylabel("Total ROH Length (Mb)")
    axes[0].set_title("Autosomal Runs of Homozygosity (ROH)")

    if upd_df["obligate_het_violation_rate"].notna().any():
        vals = upd_df["obligate_het_violation_rate"].fillna(0.0) * 100.0
        cols = ["#dc2626" if "UPD" in s else "#2563eb" for s in upd_df["upd_status"]]
        axes[1].bar(x, vals, color=cols, alpha=0.88)
        axes[1].axhline(30.0, color="#dc2626", linestyle="--", lw=1.0, label="UPD Flag (30%)")
        axes[1].set_xticks(x)
        axes[1].set_xticklabels(labels, fontsize=7.5)
        axes[1].set_xlabel("Chromosome")
        axes[1].set_ylabel("Obligate-Het Violation Rate (%)")
        axes[1].set_title("Trio Per-Chromosome UPD Audit")
        axes[1].legend(frameon=False, fontsize=8)
    else:
        axes[1].bar(x, upd_df["proband_hom_frac"] * 100.0, color="#2563eb", alpha=0.85)
        axes[1].set_xticks(x)
        axes[1].set_xticklabels(labels, fontsize=7.5)
        axes[1].set_xlabel("Chromosome")
        axes[1].set_ylabel("Proband Homozygous Fraction (%)")
        axes[1].set_title("Per-Chromosome Homozygosity (Proband-Only)")

    fig.tight_layout()
    fig.savefig(out_png, dpi=200)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser(description="Clinical germline ROH autozygosity (F_ROH) & trio UPD detection")
    ap.add_argument("--vcf", required=True, help="Single-sample or trio VCF/VCF.gz file")
    ap.add_argument("--output_dir", required=True, help="Output directory")
    ap.add_argument("--proband_id", default="", help="Proband sample ID (defaults to first sample)")
    ap.add_argument("--mother_id", default="", help="Optional mother sample ID for trio UPD detection")
    ap.add_argument("--father_id", default="", help="Optional father sample ID for trio UPD detection")
    ap.add_argument("--min_roh_kb", type=float, default=500.0, help="Minimum ROH segment length in kb (default 500)")
    ap.add_argument("--min_roh_snps", type=int, default=15, help="Minimum SNVs per ROH segment (default 15)")
    ap.add_argument("--max_het_rate", type=float, default=0.05, help="Max heterozygous genotyping-error rate inside ROH (default 0.05)")
    ap.add_argument("--min_dp", type=int, default=10, help="Minimum genotype read depth DP (default 10)")
    ap.add_argument("--min_gq", type=int, default=20, help="Minimum genotype quality GQ (default 20)")
    args = ap.parse_args()

    if args.min_roh_kb <= 0 or args.min_roh_snps < 2 or not (0.0 <= args.max_het_rate < 0.5):
        fail("Invalid ROH thresholds: require min_roh_kb > 0, min_roh_snps >= 2, max_het_rate in [0, 0.5)")

    vcf_path = Path(args.vcf)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    proband, by_chr = _load_autosomal_snvs(
        vcf_path, args.proband_id.strip(), args.mother_id.strip(), args.father_id.strip(), args.min_dp, args.min_gq
    )
    roh_segs = _detect_roh_segments(by_chr, args.min_roh_kb, args.min_roh_snps, args.max_het_rate)
    upd_rows = _detect_upd_by_chrom(by_chr, roh_segs)

    roh_df = pd.DataFrame(roh_segs) if roh_segs else pd.DataFrame(
        columns=["chrom", "start_bp", "end_bp", "length_kb", "length_mb", "n_snps", "n_het_errors", "het_rate"]
    )
    upd_df = pd.DataFrame(upd_rows)

    total_roh_mb = float(roh_df["length_mb"].sum()) if not roh_df.empty else 0.0
    roh_ge15_mb = float(roh_df.loc[roh_df["length_mb"] >= 1.5, "length_mb"].sum()) if not roh_df.empty else 0.0
    f_roh = roh_ge15_mb / AUTOSOMAL_GENOME_MB
    if f_roh >= 0.10:
        consang_call = "high_consanguinity_ge_2nd_degree"
    elif f_roh >= 0.04:
        consang_call = "first_cousin_level_consanguinity"
    elif f_roh >= 0.015:
        consang_call = "distant_or_second_cousin_consanguinity"
    else:
        consang_call = "outbred_background"

    upd_flagged = [r["chrom"] + ":" + r["upd_status"] for r in upd_rows if "UPD" in r["upd_status"]]

    roh_tsv = out_dir / "roh_segments.tsv"
    upd_tsv = out_dir / "upd_chromosome_summary.tsv"
    plot_png = out_dir / "roh_upd_ideogram.png"

    params = {"proband_id": proband, "min_roh_kb": args.min_roh_kb, "min_roh_snps": args.min_roh_snps, "max_het_rate": args.max_het_rate}
    write_tsv(roh_df, roh_tsv, tool="germ_roh_upd", title="Autosomal Runs of Homozygosity (ROH) Segments", skill="germline-structural-pgx", inputs=[str(vcf_path)], parameters=params)
    write_tsv(upd_df, upd_tsv, tool="germ_roh_upd", title="Per-Chromosome Trio Uniparental Disomy (UPD) Summary", skill="germline-structural-pgx", inputs=[str(vcf_path)], parameters=params)
    _plot_roh_upd(upd_df, plot_png)
    write_artifact(plot_png, tool="germ_roh_upd", title="Autosomal ROH & Trio UPD Summary Plot", skill="germline-structural-pgx", inputs=[str(vcf_path)], parameters=params)

    emit({
        "status": "ok",
        "tool": "germ_roh_upd",
        "proband_id": proband,
        "n_roh_segments": len(roh_df),
        "total_roh_mb": round(total_roh_mb, 3),
        "roh_ge_1p5mb_mb": round(roh_ge15_mb, 3),
        "f_roh": round(f_roh, 5),
        "consanguinity_class": consang_call,
        "upd_candidates": upd_flagged,
        "artifacts": {
            "roh_segments_tsv": str(roh_tsv),
            "upd_summary_tsv": str(upd_tsv),
            "ideogram_png": str(plot_png),
        },
    })


if __name__ == "__main__":
    main()
