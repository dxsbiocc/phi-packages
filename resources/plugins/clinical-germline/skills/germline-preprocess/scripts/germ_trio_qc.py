#!/usr/bin/env python3
"""germ_trio_qc: Clinical WES/WGS pedigree, sex-check, KING-robust kinship, and Mendelian error QC.

Inspired by peddy / bcftools +mendelian / slivar:
- Per-sample QC: call rate, Ti/Tv ratio, Het/Hom ratio, mean DP & GQ, chrX heterozygosity sex inference
- Pairwise KING-robust kinship coefficient (Manichaikul et al. 2010) & IBS0 rate to verify trio pedigree
  and detect sample swaps, non-paternity, duplicate samples, or parental consanguinity
- Trio Mendelian Inheritance Error (MIE) audit & de novo allele-balance (AB) quality assessment

Outputs `trio_sample_qc.tsv`, `trio_relatedness.tsv`, `mendelian_errors.tsv`, `trio_qc_summary.png`,
and Contract-1.0.0 `.phi-artifact.json` sidecars.
"""
from __future__ import annotations

import argparse
import sys
from itertools import combinations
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

TRANSITIONS = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}
AUTOSOMES = {f"chr{i}" for i in range(1, 23)}


def _parse_gt(gt_str: str) -> int | None:
    """Return dosage 0 (0/0), 1 (0/1), 2 (1/1), or None (missing/multiallelic)."""
    if not gt_str or gt_str in (".", "./.", ".|."):
        return None
    parts = gt_str.replace("|", "/").split("/")
    if len(parts) == 1:
        # Hemizygous haploid call on chrX/chrY
        if parts[0] == "0":
            return 0
        if parts[0] == "1":
            return 2
        return None
    if len(parts) != 2 or "." in parts:
        return None
    try:
        a, b = int(parts[0]), int(parts[1])
    except ValueError:
        return None
    if a > 1 or b > 1 or a < 0 or b < 0:
        return None
    return a + b


def _parse_vcf_genotypes(
    vcf_path: Path, min_dp: int, min_gq: int, include_filtered: bool = False
) -> tuple[list[str], list[dict[str, Any]], int, str]:
    import shutil
    import subprocess

    bcftools = shutil.which("bcftools")
    backend = "python_vcf"
    if bcftools and (vcf_path.name.lower().endswith(".bcf") or vcf_path.name.lower().endswith(".vcf.gz")):
        cmd = [bcftools, "view", "-m2", "-M2"]
        if not include_filtered:
            cmd += ["-f", "PASS,."]
        cmd.append(str(vcf_path))
        proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
        if proc.returncode == 0 and proc.stdout:
            lines = proc.stdout.splitlines()
            backend = "bcftools_stream"
        else:
            lines = read_text_lines(vcf_path)
    else:
        lines = read_text_lines(vcf_path)
    samples: list[str] = []
    records: list[dict[str, Any]] = []
    n_filtered_skipped = 0

    for line in lines:
        if line.startswith("##"):
            continue
        if line.startswith("#CHROM"):
            hdr = line.rstrip("\r\n").split("\t")
            if len(hdr) < 10:
                fail(f"VCF {vcf_path} has no sample genotype columns")
            samples = hdr[9:]
            continue
        if line.startswith("#") or not line.strip():
            continue
        cols = line.rstrip("\r\n").split("\t")
        if len(cols) < 10:
            continue
        flt = cols[6].strip()
        if not include_filtered and flt not in ("PASS", ".", ""):
            n_filtered_skipped += 1
            continue
        chrom = norm_chrom(cols[0])
        try:
            pos = int(cols[1])
        except ValueError:
            continue
        ref = cols[3].upper()
        alt = cols[4].split(",")[0].upper()
        is_snv = len(ref) == 1 and len(alt) == 1 and ref in "ACGT" and alt in "ACGT"
        is_ti = is_snv and ((ref, alt) in TRANSITIONS)
        fmt_keys = cols[8].split(":")
        idx_gt = fmt_keys.index("GT") if "GT" in fmt_keys else 0
        idx_dp = fmt_keys.index("DP") if "DP" in fmt_keys else -1
        idx_gq = fmt_keys.index("GQ") if "GQ" in fmt_keys else -1
        idx_ad = fmt_keys.index("AD") if "AD" in fmt_keys else -1

        gts: list[int | None] = []
        dps: list[float] = []
        gqs: list[float] = []
        abs_list: list[float] = []
        for raw_s in cols[9 : 9 + len(samples)]:
            toks = raw_s.split(":")
            gt_raw = toks[idx_gt] if idx_gt < len(toks) else "."
            gt = _parse_gt(gt_raw)
            dp_v = np.nan
            gq_v = np.nan
            ab_v = np.nan
            if idx_dp >= 0 and idx_dp < len(toks) and toks[idx_dp] not in (".", ""):
                try:
                    dp_v = float(toks[idx_dp])
                except ValueError:
                    pass
            if idx_gq >= 0 and idx_gq < len(toks) and toks[idx_gq] not in (".", ""):
                try:
                    gq_v = float(toks[idx_gq])
                except ValueError:
                    pass
            if idx_ad >= 0 and idx_ad < len(toks) and toks[idx_ad] not in (".", ""):
                ad_parts = toks[idx_ad].split(",")
                if len(ad_parts) >= 2:
                    try:
                        r_ad, a_ad = float(ad_parts[0]), float(ad_parts[1])
                        if r_ad + a_ad > 0:
                            ab_v = a_ad / (r_ad + a_ad)
                    except ValueError:
                        pass
            if (np.isfinite(dp_v) and dp_v < min_dp) or (np.isfinite(gq_v) and gq_v < min_gq):
                gt = None
            gts.append(gt)
            dps.append(dp_v)
            gqs.append(gq_v)
            abs_list.append(ab_v)

        records.append({
            "chrom": chrom,
            "pos": pos,
            "ref": ref,
            "alt": alt,
            "is_snv": is_snv,
            "is_ti": is_ti,
            "gts": gts,
            "dps": dps,
            "gqs": gqs,
            "abs": abs_list,
        })

    if not samples or not records:
        fail(f"No valid VCF variant records parsed from {vcf_path}")
    return samples, records, n_filtered_skipped, backend


def _king_kinship(g1: np.ndarray, g2: np.ndarray) -> dict[str, Any]:
    """Compute KING-robust kinship (Manichaikul et al. 2010) and IBS0 rate on shared non-missing sites."""
    mask = (g1 >= 0) & (g2 >= 0)
    n_shared = int(mask.sum())
    if n_shared < 20:
        return {"n_shared_sites": n_shared, "kinship_king": np.nan, "ibs0_rate": np.nan, "inferred_relation": "insufficient_sites"}
    a = g1[mask]
    b = g2[mask]
    n_11 = int(((a == 1) & (b == 1)).sum())
    n_02 = int((((a == 0) & (b == 2)) | ((a == 2) & (b == 0))).sum())
    n_het1 = int((a == 1).sum())
    n_het2 = int((b == 1).sum())
    denom = float(n_het1 + n_het2)
    kinship = (n_11 - 2.0 * n_02) / denom if denom > 0 else np.nan
    ibs0 = n_02 / float(n_shared)

    if not np.isfinite(kinship):
        rel = "insufficient_het"
    elif kinship > 0.354:
        rel = "duplicate_or_mz_twin"
    elif kinship > 0.177:
        rel = "parent_offspring" if ibs0 < 0.015 else "full_sibling"
    elif kinship > 0.0884:
        rel = "second_degree"
    elif kinship > 0.0442:
        rel = "third_degree"
    else:
        rel = "unrelated"

    return {
        "n_shared_sites": n_shared,
        "kinship_king": round(float(kinship), 4) if np.isfinite(kinship) else np.nan,
        "ibs0_rate": round(float(ibs0), 5),
        "inferred_relation": rel,
    }


def _check_mendelian(p_gt: int, m_gt: int, f_gt: int) -> tuple[bool, str]:
    """Return (is_error, error_class) for autosomal trio genotype (0=0/0, 1=0/1, 2=1/1)."""
    if m_gt == 0 and f_gt == 0:
        if p_gt == 1:
            return True, "de_novo_het_candidate"
        if p_gt == 2:
            return True, "double_de_novo_or_upd"
    elif m_gt == 2 and f_gt == 2:
        if p_gt != 2:
            return True, "hom_alt_parents_non_hom_proband"
    elif (m_gt == 0 and f_gt == 2) or (m_gt == 2 and f_gt == 0):
        if p_gt != 1:
            return True, "obligate_het_violation_or_upd"
    return False, "consistent"


def _plot_trio_qc(sample_df: pd.DataFrame, rel_df: pd.DataFrame, out_png: Path) -> None:
    plt = setup_matplotlib()
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.4), dpi=180)

    # Panel A: Sample Call Rate & Ti/Tv
    x = np.arange(len(sample_df))
    bars = axes[0].bar(x, sample_df["call_rate"] * 100.0, color="#2563eb", width=0.55)
    axes[0].axhline(95.0, color="#dc2626", linestyle="--", lw=1.0, label="95% Call Rate Floor")
    for b, titv in zip(bars, sample_df["ti_tv_ratio"]):
        lbl = f"Ti/Tv={titv:.2f}" if pd.notna(titv) else "Ti/Tv=NA"
        axes[0].text(b.get_x() + b.get_width() / 2.0, b.get_height() + 1.0, lbl, ha="center", va="bottom", fontsize=8)
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(sample_df["sample_id"], rotation=20, ha="right")
    axes[0].set_ylim(0, 112)
    axes[0].set_ylabel("Call Rate (%)")
    axes[0].set_title("Per-Sample Call Rate & Ti/Tv Ratio")
    axes[0].legend(frameon=False, loc="lower right")

    # Panel B: KING Kinship vs IBS0
    if not rel_df.empty and rel_df["kinship_king"].notna().any():
        colors = []
        for _, r in rel_df.iterrows():
            st = str(r.get("pedigree_status", "info"))
            colors.append("#dc2626" if "MISMATCH" in st or "CONSANGUIN" in st else "#0f766e")
        axes[1].scatter(rel_df["ibs0_rate"], rel_df["kinship_king"], c=colors, s=70, edgecolor="white", zorder=3)
        for _, r in rel_df.iterrows():
            if pd.notna(r["kinship_king"]):
                axes[1].annotate(
                    f"{r['sample_1']}-{r['sample_2']}",
                    (r["ibs0_rate"], r["kinship_king"]),
                    textcoords="offset points",
                    xytext=(5, 4),
                    fontsize=8,
                )
        axes[1].axhline(0.177, color="#0f766e", linestyle=":", lw=1.0, label="1st-degree (>0.177)")
        axes[1].axhline(0.0442, color="#d97706", linestyle="--", lw=1.0, label="3rd-degree (>0.044)")
        axes[1].set_xlabel("IBS0 Rate")
        axes[1].set_ylabel("KING-Robust Kinship")
        axes[1].set_title("Pairwise Pedigree Verification (KING)")
        axes[1].legend(frameon=False, fontsize=8)
    else:
        axes[1].text(0.5, 0.5, "Single sample (no pairwise kinship)", ha="center", va="center")
        axes[1].set_axis_off()

    fig.tight_layout()
    fig.savefig(out_png, dpi=180)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser(description="Clinical germline trio pedigree, sex-check, KING kinship, and Mendelian error QC")
    ap.add_argument("--vcf", required=True, help="Multi-sample or trio VCF/VCF.gz file")
    ap.add_argument("--output_dir", required=True, help="Output directory")
    ap.add_argument("--proband_id", default="", help="Proband sample ID (defaults to first sample if omitted)")
    ap.add_argument("--mother_id", default="", help="Mother sample ID for trio pedigree verification")
    ap.add_argument("--father_id", default="", help="Father sample ID for trio pedigree verification")
    ap.add_argument("--proband_sex", default="unknown", choices=["unknown", "male", "female"], help="Reported proband biological sex")
    ap.add_argument("--min_dp", type=int, default=10, help="Minimum genotype read depth DP (default 10)")
    ap.add_argument("--min_gq", type=int, default=20, help="Minimum genotype quality GQ (default 20)")
    ap.add_argument("--include_filtered", action="store_true", help="Include non-PASS FILTER variants (default evaluates PASS/. only)")
    args = ap.parse_args()

    if args.min_dp < 0 or args.min_gq < 0:
        fail("--min_dp and --min_gq must be non-negative")

    vcf_path = Path(args.vcf)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    samples, records, n_filtered_skipped, vcf_backend = _parse_vcf_genotypes(
        vcf_path, args.min_dp, args.min_gq, include_filtered=args.include_filtered
    )
    n_sites = len(records)
    n_samples = len(samples)
    sample_idx = {s: i for i, s in enumerate(samples)}

    proband = args.proband_id.strip() or samples[0]
    if proband not in sample_idx:
        fail(f"proband_id '{proband}' not found in VCF samples: {samples}")
    mother = args.mother_id.strip()
    father = args.father_id.strip()
    if mother and mother not in sample_idx:
        fail(f"mother_id '{mother}' not found in VCF samples: {samples}")
    if father and father not in sample_idx:
        fail(f"father_id '{father}' not found in VCF samples: {samples}")
    ped_ids = [x for x in (proband, mother, father) if x]
    if len(ped_ids) != len(set(ped_ids)):
        fail(f"Pedigree sample IDs must be distinct; got proband={proband!r}, mother={mother!r}, father={father!r}")

    # Build autosomal genotype matrix for KING kinship
    auto_indices = [idx for idx, r in enumerate(records) if r["chrom"] in AUTOSOMES]
    geno_mat = np.full((n_samples, len(auto_indices)), -1, dtype=np.int8)
    for col_i, rec_i in enumerate(auto_indices):
        gts = records[rec_i]["gts"]
        for s_i in range(n_samples):
            if gts[s_i] is not None:
                geno_mat[s_i, col_i] = gts[s_i]

    # 1. Per-sample QC & chrX sex inference (exclude GRCh38 PAR1/PAR2 when genome-scale chrX coords exist)
    chrx_positions = [r["pos"] for r in records if r["chrom"] == "chrX"]
    exclude_chrx_par = bool(chrx_positions) and max(chrx_positions) > 2_781_479
    sample_rows: list[dict[str, Any]] = []
    qc_flags: list[str] = []
    for s_i, sid in enumerate(samples):
        called = 0
        n_het = 0
        n_hom_alt = 0
        n_ti = 0
        n_tv = 0
        x_het = 0
        x_hom_alt = 0
        dp_vals: list[float] = []
        gq_vals: list[float] = []
        for r in records:
            gt = r["gts"][s_i]
            if np.isfinite(r["dps"][s_i]):
                dp_vals.append(r["dps"][s_i])
            if np.isfinite(r["gqs"][s_i]):
                gq_vals.append(r["gqs"][s_i])
            if gt is None:
                continue
            called += 1
            if gt == 1:
                n_het += 1
            elif gt == 2:
                n_hom_alt += 1
            if gt > 0 and r["is_snv"]:
                if r["is_ti"]:
                    n_ti += 1
                else:
                    n_tv += 1
            if r["chrom"] == "chrX":
                if exclude_chrx_par and (r["pos"] <= 2_781_479 or r["pos"] >= 155_701_383):
                    continue
                if gt == 1:
                    x_het += 1
                elif gt == 2:
                    x_hom_alt += 1

        call_rate = called / float(n_sites)
        titv = (n_ti / float(n_tv)) if n_tv > 0 else np.nan
        het_hom = (n_het / float(n_hom_alt)) if n_hom_alt > 0 else np.nan
        x_var = x_het + x_hom_alt
        x_het_rate = (x_het / float(x_var)) if x_var >= 5 else np.nan
        if np.isfinite(x_het_rate):
            inferred_sex = "male" if x_het_rate < 0.15 else ("female" if x_het_rate > 0.30 else "ambiguous")
        else:
            inferred_sex = "insufficient_chrX"

        role = "proband" if sid == proband else ("mother" if sid == mother else ("father" if sid == father else "other"))
        reported_sex = args.proband_sex if sid == proband else ("female" if sid == mother else ("male" if sid == father else "unknown"))
        sex_status = "PASS"
        if reported_sex in ("male", "female") and inferred_sex in ("male", "female") and reported_sex != inferred_sex:
            sex_status = "SEX_MISMATCH"
            qc_flags.append(f"{sid}:SEX_MISMATCH(reported={reported_sex},inferred={inferred_sex})")

        s_flags = []
        if call_rate < 0.95:
            s_flags.append("low_call_rate")
        if np.isfinite(titv) and not (1.8 <= titv <= 3.5):
            s_flags.append(f"unusual_titv({titv:.2f})")
        if sex_status == "SEX_MISMATCH":
            s_flags.append("SEX_MISMATCH")

        sample_rows.append({
            "sample_id": sid,
            "role": role,
            "n_sites_called": called,
            "call_rate": round(call_rate, 4),
            "ti_tv_ratio": round(float(titv), 3) if np.isfinite(titv) else np.nan,
            "het_hom_ratio": round(float(het_hom), 3) if np.isfinite(het_hom) else np.nan,
            "mean_dp": round(float(np.mean(dp_vals)), 2) if dp_vals else np.nan,
            "mean_gq": round(float(np.mean(gq_vals)), 2) if gq_vals else np.nan,
            "chrX_var_sites": x_var,
            "chrX_het_rate": round(float(x_het_rate), 4) if np.isfinite(x_het_rate) else np.nan,
            "reported_sex": reported_sex,
            "inferred_sex": inferred_sex,
            "sex_check": sex_status,
            "flags": ";".join(s_flags) if s_flags else "none",
        })

    sample_df = pd.DataFrame(sample_rows)

    # 2. Pairwise KING-robust kinship & pedigree check
    rel_rows: list[dict[str, Any]] = []
    for i, j in combinations(range(n_samples), 2):
        s1, s2 = samples[i], samples[j]
        res = _king_kinship(geno_mat[i], geno_mat[j])
        pair_set = {s1, s2}
        expected = "unspecified"
        status = "INFO"
        if mother and pair_set == {proband, mother}:
            expected = "parent_offspring"
            status = "PASS" if res["inferred_relation"] == "parent_offspring" else "PEDIGREE_MISMATCH"
        elif father and pair_set == {proband, father}:
            expected = "parent_offspring"
            status = "PASS" if res["inferred_relation"] == "parent_offspring" else "PEDIGREE_MISMATCH"
        elif mother and father and pair_set == {mother, father}:
            expected = "unrelated"
            if res["inferred_relation"] == "unrelated":
                status = "PASS"
            elif res["inferred_relation"] in ("third_degree", "second_degree", "full_sibling"):
                status = "PARENTAL_CONSANGUINITY"
            else:
                status = "PEDIGREE_MISMATCH"
        if status in ("PEDIGREE_MISMATCH", "PARENTAL_CONSANGUINITY"):
            qc_flags.append(f"{s1}-{s2}:{status}(inferred={res['inferred_relation']},kinship={res['kinship_king']})")
        rel_rows.append({
            "sample_1": s1,
            "sample_2": s2,
            "expected_relation": expected,
            **res,
            "pedigree_status": status,
        })
    rel_df = pd.DataFrame(rel_rows)

    # 3. Trio Mendelian Inheritance Error (MIE) & de novo AB audit
    mie_rows: list[dict[str, Any]] = []
    n_trio_eval = 0
    n_mie = 0
    n_dn_high_conf = 0
    if mother and father:
        pi, mi, fi = sample_idx[proband], sample_idx[mother], sample_idx[father]
        for r in records:
            if r["chrom"] not in AUTOSOMES:
                continue
            pg, mg, fg = r["gts"][pi], r["gts"][mi], r["gts"][fi]
            if pg is None or mg is None or fg is None:
                continue
            n_trio_eval += 1
            is_err, err_cls = _check_mendelian(pg, mg, fg)
            if is_err:
                n_mie += 1
                p_ab = r["abs"][pi]
                ab_ok = bool(np.isfinite(p_ab) and 0.25 <= p_ab <= 0.75)
                if err_cls == "de_novo_het_candidate" and (ab_ok or not np.isfinite(p_ab)):
                    n_dn_high_conf += 1
                mie_rows.append({
                    "chrom": r["chrom"],
                    "pos": r["pos"],
                    "ref": r["ref"],
                    "alt": r["alt"],
                    "proband_gt": pg,
                    "mother_gt": mg,
                    "father_gt": fg,
                    "error_class": err_cls,
                    "proband_dp": r["dps"][pi],
                    "proband_gq": r["gqs"][pi],
                    "proband_ab": round(float(p_ab), 4) if np.isfinite(p_ab) else np.nan,
                    "ab_pass_025_075": ab_ok if np.isfinite(p_ab) else None,
                })

    mie_rate = (n_mie / float(n_trio_eval)) if n_trio_eval > 0 else np.nan
    if np.isfinite(mie_rate) and mie_rate > 0.01:
        qc_flags.append(f"elevated_mendelian_error_rate({mie_rate*100:.2f}%)")

    mie_df = pd.DataFrame(mie_rows) if mie_rows else pd.DataFrame(
        columns=["chrom", "pos", "ref", "alt", "proband_gt", "mother_gt", "father_gt", "error_class", "proband_dp", "proband_gq", "proband_ab", "ab_pass_025_075"]
    )

    sample_tsv = out_dir / "trio_sample_qc.tsv"
    rel_tsv = out_dir / "trio_relatedness.tsv"
    mie_tsv = out_dir / "mendelian_errors.tsv"
    plot_png = out_dir / "trio_qc_summary.png"

    params = {
        "proband_id": proband,
        "mother_id": mother,
        "father_id": father,
        "min_dp": args.min_dp,
        "min_gq": args.min_gq,
        "include_filtered": args.include_filtered,
    }
    write_tsv(sample_df, sample_tsv, tool="germ_trio_qc", title="Per-Sample Germline VCF QC & Genetic Sex Inference", skill="germline-preprocess", inputs=[str(vcf_path)], parameters=params)
    write_tsv(rel_df, rel_tsv, tool="germ_trio_qc", title="Pairwise KING-Robust Kinship & Pedigree Verification", skill="germline-preprocess", inputs=[str(vcf_path)], parameters=params)
    write_tsv(mie_df, mie_tsv, tool="germ_trio_qc", title="Trio Mendelian Inheritance Errors & De Novo AB Audit", skill="germline-preprocess", inputs=[str(vcf_path)], parameters=params)
    _plot_trio_qc(sample_df, rel_df, plot_png)
    write_artifact(plot_png, tool="germ_trio_qc", title="Trio Sample QC & KING Pedigree Summary", skill="germline-preprocess", inputs=[str(vcf_path)], parameters=params)

    overall_status = "FAIL" if any("MISMATCH" in f for f in qc_flags) else ("WARN" if qc_flags else "PASS")
    emit({
        "status": "ok",
        "tool": "germ_trio_qc",
        "overall_qc_status": overall_status,
        "n_samples": n_samples,
        "vcf_backend": vcf_backend,
        "n_variants_parsed": n_sites,
        "n_filtered_variants_skipped": n_filtered_skipped,
        "chrX_par_excluded": exclude_chrx_par,
        "n_trio_autosomal_sites": n_trio_eval,
        "n_mendelian_errors": n_mie,
        "mendelian_error_rate": round(float(mie_rate), 5) if np.isfinite(mie_rate) else None,
        "n_de_novo_het_candidates": n_dn_high_conf,
        "qc_flags": qc_flags,
        "artifacts": {
            "sample_qc_tsv": str(sample_tsv),
            "relatedness_tsv": str(rel_tsv),
            "mendelian_errors_tsv": str(mie_tsv),
            "summary_png": str(plot_png),
        },
    })


if __name__ == "__main__":
    main()
