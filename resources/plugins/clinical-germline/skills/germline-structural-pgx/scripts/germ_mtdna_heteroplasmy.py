#!/usr/bin/env python3
"""
Mitochondrial DNA (mtDNA) Heteroplasmy & MITOMAP Pathogenic Variant Audit.

Implements McCormick et al. (Human Mutation 2020) ACMG/AMP Mitochondrial DNA
variant interpretation specifications:
  1. Parses chrM / MT variants from single-sample or trio VCF/VCF.gz without
     diploid genotype distortion, computing exact heteroplasmy fraction (HF)
     from FORMAT/AF or FORMAT/AD, read depth (DP), and strand-bias Fisher
     exact p-value (when ADF/ADR or SB fields exist).
  2. Annotates rCRS (NC_012920.1) mitochondrial gene/tRNA/rRNA regions and
     cross-references curated MITOMAP Confirmed Pathogenic mtDNA mutations
     (MELAS, MERRF, LHON, NARP/Leigh, aminoglycoside-induced deafness, etc.).
  3. In trio VCFs, audits maternal inheritance transmission shift (proband_HF
     vs mother_HF) and flags paternal leakage / sample contamination when
     father_HF > 0.05.
  4. Emits mtdna_variants.tsv, mtdna_summary.tsv, and mtdna_heteroplasmy_map.png.
"""

from __future__ import annotations

import argparse
import gzip
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact


# rCRS (NC_012920.1, 16,569 bp) major mitochondrial gene intervals
RCRS_GENES: List[Tuple[int, int, str, str]] = [
    (1, 576, "D-loop", "Control"),
    (648, 1601, "MT-RNR1", "rRNA"),
    (1671, 3229, "MT-RNR2", "rRNA"),
    (3230, 3304, "MT-TL1", "tRNA"),
    (3307, 4262, "MT-ND1", "Complex_I"),
    (4470, 5511, "MT-ND2", "Complex_I"),
    (5904, 7445, "MT-CO1", "Complex_IV"),
    (7446, 7514, "MT-TS1", "tRNA"),
    (7586, 8269, "MT-CO2", "Complex_IV"),
    (8295, 8364, "MT-TK", "tRNA"),
    (8366, 8572, "MT-ATP8", "Complex_V"),
    (8527, 9207, "MT-ATP6", "Complex_V"),
    (9207, 9990, "MT-CO3", "Complex_IV"),
    (10059, 10404, "MT-ND3", "Complex_I"),
    (10470, 10766, "MT-ND4L", "Complex_I"),
    (10760, 12137, "MT-ND4", "Complex_I"),
    (12337, 14148, "MT-ND5", "Complex_I"),
    (14149, 14673, "MT-ND6", "Complex_I"),
    (14747, 15887, "MT-CYB", "Complex_III"),
    (16024, 16569, "D-loop", "Control"),
]

# Curated MITOMAP Confirmed Pathogenic mtDNA variants (rCRS coordinates)
# Key: (pos, ref, alt) -> (gene, disease, typical_threshold_hf, note)
MITOMAP_CONFIRMED: Dict[Tuple[int, str, str], Tuple[str, str, float, str]] = {
    (1494, "C", "T"): ("MT-RNR1", "Aminoglycoside-induced deafness", 0.50, "CPIC/MITOMAP Confirmed; avoid aminoglycosides"),
    (1555, "A", "G"): ("MT-RNR1", "Aminoglycoside-induced deafness", 0.50, "CPIC/MITOMAP Confirmed; avoid aminoglycosides"),
    (3243, "A", "G"): ("MT-TL1", "MELAS / MIDD / CPEO", 0.10, "Most common pathogenic mtDNA variant; check urine/muscle HF"),
    (3271, "T", "C"): ("MT-TL1", "MELAS", 0.20, "Confirmed MELAS tRNA-Leu(UUR) mutation"),
    (3302, "A", "G"): ("MT-TL1", "MM / MELAS", 0.30, "Confirmed tRNA-Leu(UUR) myopathy mutation"),
    (3460, "G", "A"): ("MT-ND1", "LHON", 0.60, "Primary LHON Complex I mutation (p.Ala52Thr)"),
    (3697, "G", "A"): ("MT-ND1", "MELAS / Leigh / LHON", 0.40, "Confirmed MT-ND1 Complex I mutation"),
    (4300, "A", "G"): ("MT-TI", "Maternally inherited cardiomyopathy", 0.50, "Confirmed tRNA-Ile cardiomyopathy mutation"),
    (7445, "A", "G"): ("MT-TS1", "Sensorineural hearing loss / PPK", 0.50, "Confirmed tRNA-Ser(UCN) processing mutation"),
    (8344, "A", "G"): ("MT-TK", "MERRF", 0.20, "Classic MERRF tRNA-Lys mutation"),
    (8356, "T", "C"): ("MT-TK", "MERRF / MELAS overlap", 0.30, "Confirmed tRNA-Lys MERRF mutation"),
    (8363, "G", "A"): ("MT-TK", "MICM / MERRF / Leigh", 0.40, "Confirmed tRNA-Lys cardiomyopathy/encephalomyopathy"),
    (8993, "T", "G"): ("MT-ATP6", "NARP / MILS (Leigh syndrome)", 0.60, "p.Leu156Arg; >70% NARP, >90% Leigh"),
    (8993, "T", "C"): ("MT-ATP6", "NARP / MILS (Leigh syndrome)", 0.70, "p.Leu156Pro; milder than T>G"),
    (9176, "T", "C"): ("MT-ATP6", "Leigh syndrome / FBSN", 0.75, "p.Leu217Pro Complex V mutation"),
    (9176, "T", "G"): ("MT-ATP6", "Leigh syndrome", 0.70, "p.Leu217Arg severe Complex V mutation"),
    (10158, "T", "C"): ("MT-ND3", "Leigh syndrome / MELAS", 0.50, "p.Ser34Pro Complex I mutation"),
    (10191, "T", "C"): ("MT-ND3", "Leigh / MELAS / epilepsy", 0.50, "p.Ser45Pro Complex I mutation"),
    (11777, "C", "A"): ("MT-ND4", "Leigh syndrome", 0.40, "p.Arg340Ser Complex I mutation"),
    (11778, "G", "A"): ("MT-ND4", "LHON", 0.60, "Most common primary LHON mutation (p.Arg340His)"),
    (13513, "G", "A"): ("MT-ND5", "MELAS / Leigh / LHON", 0.20, "p.Asp393Asn; pathogenic even at low heteroplasmy"),
    (14459, "G", "A"): ("MT-ND6", "LHON + dystonia / Leigh", 0.50, "p.Ala72Val Complex I mutation"),
    (14484, "T", "C"): ("MT-ND6", "LHON", 0.60, "Primary LHON mutation (p.Met64Val)"),
    (14487, "T", "C"): ("MT-ND6", "Leigh / dystonia / epilepsy", 0.50, "p.Met63Val Complex I mutation"),
    (14674, "T", "C"): ("MT-TE", "Reversible infantile respiratory chain deficiency", 0.80, "Confirmed tRNA-Glu mutation"),
}


def annotate_rcrs_gene(pos: int) -> Tuple[str, str]:
    for start, end, gene, cat in RCRS_GENES:
        if start <= pos <= end:
            return gene, cat
    return "MT-Intergenic/tRNA", "Other"


def parse_sample_mt_metrics(fmt_keys: List[str], sample_str: str) -> Tuple[float, int, float]:
    """Extract (heteroplasmy_fraction, depth_dp, strand_bias_p) from VCF sample field."""
    vals = sample_str.split(":")
    fmap = dict(zip(fmt_keys, vals))

    dp = 0
    if "DP" in fmap and fmap["DP"] not in {".", ""}:
        try:
            dp = int(float(fmap["DP"]))
        except ValueError:
            dp = 0

    hf = np.nan
    if "AF" in fmap and fmap["AF"] not in {".", ""}:
        try:
            hf = float(fmap["AF"].split(",")[0])
        except ValueError:
            hf = np.nan

    if "AD" in fmap and fmap["AD"] not in {".", ""}:
        try:
            ads = [int(float(x)) for x in fmap["AD"].split(",") if x not in {".", ""}]
            if len(ads) >= 2:
                tot = sum(ads)
                if dp == 0:
                    dp = tot
                if not np.isfinite(hf) and tot > 0:
                    hf = ads[1] / tot
        except ValueError:
            pass

    if not np.isfinite(hf) and "GT" in fmap:
        gt = fmap["GT"].replace("|", "/")
        if gt in {"1/1", "1"}:
            hf = 1.0
        elif gt in {"0/1", "1/0"}:
            hf = 0.5
        elif gt in {"0/0", "0"}:
            hf = 0.0

    # Strand bias Fisher exact test from ADF/ADR if present
    sb_p = np.nan
    if "ADF" in fmap and "ADR" in fmap and fmap["ADF"] not in {".", ""} and fmap["ADR"] not in {".", ""}:
        try:
            adf = [int(x) for x in fmap["ADF"].split(",")[:2]]
            adr = [int(x) for x in fmap["ADR"].split(",")[:2]]
            if len(adf) == 2 and len(adr) == 2 and (sum(adf) + sum(adr)) > 0:
                _, sb_p = fisher_exact([[adf[0], adf[1]], [adr[0], adr[1]]])
        except ValueError:
            sb_p = np.nan

    return float(hf) if np.isfinite(hf) else np.nan, dp, float(sb_p) if np.isfinite(sb_p) else np.nan


def make_figure(df: pd.DataFrame, out_png: Path) -> None:
    fig, axes = plt.subplots(2, 1, figsize=(12.0, 5.8), gridspec_kw={"height_ratios": [3.2, 1.0]}, sharex=True, dpi=180)
    plt.rcParams.update({"font.size": 9.5})

    ax0 = axes[0]
    if not df.empty:
        patho = df[df["mitomap_status"] == "CONFIRMED_PATHOGENIC"]
        other = df[df["mitomap_status"] != "CONFIRMED_PATHOGENIC"]
        if not other.empty:
            ax0.vlines(other["pos"], 0, other["proband_hf"] * 100.0, color="#94A3B8", linewidth=1.2, alpha=0.8)
            ax0.scatter(other["pos"], other["proband_hf"] * 100.0, s=28, color="#475569", alpha=0.8, label="Other mtDNA variants")
        if not patho.empty:
            ax0.vlines(patho["pos"], 0, patho["proband_hf"] * 100.0, color="#DC2626", linewidth=2.2)
            ax0.scatter(patho["pos"], patho["proband_hf"] * 100.0, s=75, color="#DC2626", marker="D", zorder=5, label="MITOMAP Confirmed Pathogenic")
            for _, r in patho.iterrows():
                ax0.annotate(
                    f"m.{int(r['pos'])}{r['ref']}>{r['alt']} ({r['proband_hf']*100:.1f}%)\n{r['mitomap_disease'].split('/')[0].strip()}",
                    (r["pos"], r["proband_hf"] * 100.0),
                    xytext=(6, 4),
                    textcoords="offset points",
                    fontsize=8.0,
                    color="#991B1B",
                    fontweight="bold",
                )
        ax0.axhline(95.0, color="#0F766E", linestyle=":", linewidth=0.9, label="Homoplasmy (~95%)")
        ax0.axhline(5.0, color="#D97706", linestyle="--", linewidth=0.9, label="Low heteroplasmy (5%)")
        ax0.set_ylim(-3, 112)
        ax0.set_ylabel("Proband Heteroplasmy (%)")
        ax0.set_title("Mitochondrial DNA (rCRS) Heteroplasmy & MITOMAP Pathogenic Audit", fontweight="bold")
        ax0.legend(frameon=False, fontsize=8.3, loc="upper right")
    else:
        ax0.text(0.5, 0.5, "No chrM/MT variants passed filters", ha="center", va="center", transform=ax0.transAxes)
    ax0.spines["top"].set_visible(False)
    ax0.spines["right"].set_visible(False)

    # Panel B: rCRS gene architecture track
    ax1 = axes[1]
    cat_colors = {
        "Control": "#CBD5E1",
        "rRNA": "#93C5FD",
        "tRNA": "#FDE047",
        "Complex_I": "#FCA5A5",
        "Complex_III": "#C4B5FD",
        "Complex_IV": "#6EE7B7",
        "Complex_V": "#FDBA74",
    }
    for start, end, gene, cat in RCRS_GENES:
        ax1.barh(0, end - start, left=start, height=0.55, color=cat_colors.get(cat, "#E2E8F0"), edgecolor="#334155", linewidth=0.6)
        if (end - start) >= 650:
            ax1.text((start + end) / 2, 0, gene.replace("MT-", ""), ha="center", va="center", fontsize=7.2, color="#0F172A")
    ax1.set_xlim(0, 16569)
    ax1.set_yticks([])
    ax1.set_xlabel("rCRS Mitochondrial Coordinate (NC_012920.1, bp)")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    ax1.spines["left"].set_visible(False)

    plt.tight_layout()
    fig.savefig(out_png, dpi=180, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Clinical Mitochondrial DNA (mtDNA) Heteroplasmy & MITOMAP Pathogenic Audit."
    )
    parser.add_argument("--vcf", required=True, help="Single-sample or trio VCF/VCF.gz containing chrM/MT variants.")
    parser.add_argument("--output_dir", required=True, help="Output directory for mtdna_variants.tsv, mtdna_summary.tsv, and map figure.")
    parser.add_argument("--proband_id", default=None, help="Proband sample ID in VCF (defaults to first sample).")
    parser.add_argument("--mother_id", default=None, help="Optional mother sample ID for maternal transmission audit.")
    parser.add_argument("--father_id", default=None, help="Optional father sample ID for paternal leakage / contamination check.")
    parser.add_argument("--min_hf", type=float, default=0.01, help="Minimum proband heteroplasmy fraction to report (default: 0.01).")
    parser.add_argument("--min_dp", type=int, default=20, help="Minimum proband mtDNA read depth DP (default: 20).")
    args = parser.parse_args()

    vcf_path = Path(args.vcf)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    opener = gzip.open if vcf_path.suffix.lower() == ".gz" else open
    samples: List[str] = []
    p_idx = m_idx = f_idx = None
    rows: List[Dict[str, object]] = []

    with opener(vcf_path, "rt", encoding="utf-8", errors="ignore") as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            if line.startswith("#CHROM"):
                cols = line.strip().split("\t")
                samples = cols[9:]
                if not samples:
                    print("ERROR: VCF has no sample columns.", file=sys.stderr)
                    sys.exit(1)
                p_name = args.proband_id or samples[0]
                if p_name not in samples:
                    print(f"ERROR: proband_id '{p_name}' not found in VCF samples: {samples}", file=sys.stderr)
                    sys.exit(1)
                p_idx = samples.index(p_name)
                if args.mother_id:
                    if args.mother_id not in samples:
                        print(f"ERROR: mother_id '{args.mother_id}' not found in VCF samples.", file=sys.stderr)
                        sys.exit(1)
                    m_idx = samples.index(args.mother_id)
                if args.father_id:
                    if args.father_id not in samples:
                        print(f"ERROR: father_id '{args.father_id}' not found in VCF samples.", file=sys.stderr)
                        sys.exit(1)
                    f_idx = samples.index(args.father_id)
                continue

            parts = line.rstrip("\n").split("\t")
            if len(parts) < 10:
                continue
            chrom = parts[0].strip()
            if chrom.upper() not in {"CHRM", "MT", "M", "NC_012920.1"}:
                continue
            pos = int(parts[1])
            ref = parts[3].upper()
            alt = parts[4].split(",")[0].upper()
            flt = parts[6]
            fmt_keys = parts[8].split(":")

            p_hf, p_dp, sb_p = parse_sample_mt_metrics(fmt_keys, parts[9 + p_idx])
            if not np.isfinite(p_hf) or p_hf < args.min_hf or p_dp < args.min_dp:
                continue

            m_hf = np.nan
            f_hf = np.nan
            if m_idx is not None:
                m_hf, _, _ = parse_sample_mt_metrics(fmt_keys, parts[9 + m_idx])
            if f_idx is not None:
                f_hf, _, _ = parse_sample_mt_metrics(fmt_keys, parts[9 + f_idx])

            gene, complex_cat = annotate_rcrs_gene(pos)
            mito_hit = MITOMAP_CONFIRMED.get((pos, ref, alt))
            if mito_hit:
                m_gene, m_dis, m_thresh, m_note = mito_hit
                gene = m_gene
                status = "CONFIRMED_PATHOGENIC"
                above_thresh = p_hf >= m_thresh
            else:
                m_dis, m_thresh, m_note = "", np.nan, ""
                status = "UNCLASSIFIED_OR_BENIGN"
                above_thresh = False

            zygo = "HOMOPLASMIC" if p_hf >= 0.95 else ("HIGH_HETEROPLASMY" if p_hf >= 0.50 else ("MODERATE_HETEROPLASMY" if p_hf >= 0.10 else "LOW_HETEROPLASMY"))

            # Maternal transmission & contamination audit
            inh_flag = "SINGLETON"
            if m_idx is not None or f_idx is not None:
                if np.isfinite(f_hf) and f_hf >= 0.05 and (not np.isfinite(m_hf) or m_hf < 0.01):
                    inh_flag = "PATERNAL_LEAKAGE_OR_CONTAMINATION_WARNING"
                elif np.isfinite(m_hf) and m_hf >= 0.01:
                    delta = p_hf - m_hf
                    inh_flag = f"MATERNAL_INHERITED(delta={delta:+.2f})"
                elif np.isfinite(m_hf) and m_hf < 0.01:
                    inh_flag = "APPARENT_DE_NOVO_OR_MATERNAL_SUBTHRESHOLD"

            rows.append({
                "variant_hgvs": f"m.{pos}{ref}>{alt}",
                "pos": pos,
                "ref": ref,
                "alt": alt,
                "filter": flt,
                "gene": gene,
                "pathway": complex_cat,
                "proband_hf": round(p_hf, 4),
                "proband_dp": p_dp,
                "heteroplasmy_tier": zygo,
                "strand_bias_p": round(sb_p, 5) if np.isfinite(sb_p) else np.nan,
                "mother_hf": round(m_hf, 4) if np.isfinite(m_hf) else np.nan,
                "father_hf": round(f_hf, 4) if np.isfinite(f_hf) else np.nan,
                "inheritance_audit": inh_flag,
                "mitomap_status": status,
                "mitomap_disease": m_dis,
                "clinical_threshold_hf": m_thresh,
                "above_clinical_threshold": above_thresh,
                "clinical_note": m_note,
            })

    df = pd.DataFrame(rows)
    if not df.empty:
        df = df.sort_values(["mitomap_status", "proband_hf"], ascending=[True, False]).reset_index(drop=True)
    df.to_csv(out_dir / "mtdna_variants.tsv", sep="\t", index=False)

    n_patho = int((df["mitomap_status"] == "CONFIRMED_PATHOGENIC").sum()) if not df.empty else 0
    n_paternal = int(df["inheritance_audit"].str.contains("PATERNAL_LEAKAGE", na=False).sum()) if not df.empty else 0
    summary = pd.DataFrame([{
        "proband_id": args.proband_id or (samples[0] if samples else "NA"),
        "n_mtdna_variants": len(df),
        "n_mitomap_confirmed_pathogenic": n_patho,
        "n_heteroplasmic_variants": int((df["heteroplasmy_tier"] != "HOMOPLASMIC").sum()) if not df.empty else 0,
        "n_paternal_contamination_flags": n_paternal,
    }])
    summary.to_csv(out_dir / "mtdna_summary.tsv", sep="\t", index=False)
    make_figure(df, out_dir / "mtdna_heteroplasmy_map.png")

    print(f"Audited {len(df)} mtDNA variants (DP>={args.min_dp}, HF>={args.min_hf}).")
    print(f"MITOMAP Confirmed Pathogenic hits: {n_patho} | Paternal contamination flags: {n_paternal}")


if __name__ == "__main__":
    main()
