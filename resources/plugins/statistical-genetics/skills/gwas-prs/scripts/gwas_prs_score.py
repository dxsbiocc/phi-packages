#!/usr/bin/env python3
"""gwas_prs_score: Clumping + Thresholding (C+T) Polygenic Risk Score computation from GWAS sumstats + genotypes.

Computes individual-level Polygenic Risk Scores (PRS) directly from:
- GWAS summary statistics (`--sumstats`, auto-standardized via `parse_sumstats`)
- Individual-level genotypes (`--genotypes`): multi-sample VCF/VCF.gz OR dosage/genotype matrix TSV/CSV
  (rows = SNPs with SNP/EA/NEA or REF/ALT + sample dosage columns 0/1/2)

Performs:
- Greedy physical-window clumping (`--clump_kb`) on GWAS summary statistics
- Rigorous allele & strand harmonization (including palindromic-SNP EAF disambiguation)
- Multi-threshold P+T scoring across `--p_thresholds` (e.g. 5e-8, 1e-5, 1e-3, 0.01, 0.05, 1.0)
- Mean-dosage imputation for missing genotypes (no silent zero-inflation bias)
- Optional covariate/phenotype merge (`--phenotype`) so the output `prs_scores.tsv` feeds directly into `gwas_prs_eval.py`

Outputs `prs_scores.tsv`, `prs_snp_weights.tsv`, `prs_distribution.png`, and Contract-1.0.0 `.phi-artifact.json` sidecars.
"""
from __future__ import annotations

import argparse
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
    clump_by_distance,
    emit,
    fail,
    is_palindromic,
    parse_sumstats,
    read_table,
    setup_matplotlib,
    strand_flip,
    write_artifact,
    write_tsv,
)


def _parse_gt_dosage(tok: str, idx_gt: int, idx_ds: int) -> float:
    parts = tok.split(":")
    if idx_ds >= 0 and idx_ds < len(parts) and parts[idx_ds] not in (".", ""):
        try:
            return float(parts[idx_ds])
        except ValueError:
            pass
    if idx_gt < 0 or idx_gt >= len(parts):
        return np.nan
    gt = parts[idx_gt]
    if gt in (".", "./.", ".|."):
        return np.nan
    alleles = gt.replace("|", "/").split("/")
    if len(alleles) != 2 or "." in alleles:
        return np.nan
    try:
        a, b = int(alleles[0]), int(alleles[1])
    except ValueError:
        return np.nan
    if a < 0 or b < 0 or a > 1 or b > 1:
        return np.nan
    return float(a + b)


def _load_genotypes(path: Path) -> tuple[pd.DataFrame, list[str]]:
    """Load VCF/VCF.gz or dosage TSV/CSV into standardized DataFrame [SNP, REF, ALT, <sample_1>, ...]."""
    name = path.name.lower()
    is_vcf = name.endswith(".vcf") or name.endswith(".vcf.gz")
    if is_vcf:
        if name.endswith(".gz"):
            import gzip
            with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
                lines = fh.readlines()
        else:
            lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
        samples: list[str] = []
        rows: list[dict[str, Any]] = []
        for ln in lines:
            if ln.startswith("##"):
                continue
            if ln.startswith("#CHROM"):
                hdr = ln.rstrip("\r\n").split("\t")
                if len(hdr) < 10:
                    fail(f"VCF {path} has no sample columns")
                samples = hdr[9:]
                continue
            if ln.startswith("#") or not ln.strip():
                continue
            cols = ln.rstrip("\r\n").split("\t")
            if len(cols) < 10:
                continue
            chrom = cols[0].replace("chr", "").replace("CHR", "")
            pos = cols[1]
            snp = cols[2] if cols[2] not in (".", "") else f"{chrom}:{pos}"
            ref = cols[3].upper()
            alt = cols[4].split(",")[0].upper()
            fmt = cols[8].split(":")
            idx_gt = fmt.index("GT") if "GT" in fmt else 0
            idx_ds = fmt.index("DS") if "DS" in fmt else -1
            row: dict[str, Any] = {"SNP": snp, "REF": ref, "ALT": alt}
            for s_name, raw_s in zip(samples, cols[9 : 9 + len(samples)]):
                row[s_name] = _parse_gt_dosage(raw_s, idx_gt, idx_ds)
            rows.append(row)
        if not rows:
            fail(f"No variant records loaded from VCF {path}")
        return pd.DataFrame(rows), samples

    df = read_table(path)
    lower = {c.lower(): c for c in df.columns}
    snp_col = next((lower[c] for c in ("snp", "rsid", "variant_id", "id") if c in lower), None)
    if snp_col is None:
        fail(f"Genotype dosage table {path} requires a SNP/rsid column")
    ref_col = next((lower[c] for c in ("ref", "nea", "a2", "other_allele", "allele0") if c in lower), None)
    alt_col = next((lower[c] for c in ("alt", "ea", "a1", "effect_allele", "allele1") if c in lower), None)
    if ref_col is None or alt_col is None:
        fail(f"Genotype dosage table {path} requires allele columns (REF/ALT or EA/NEA or A1/A2)")
    meta_cols = {snp_col, ref_col, alt_col}
    for extra in ("chr", "chrom", "pos", "bp", "eaf", "af", "maf", "info"):
        if extra in lower:
            meta_cols.add(lower[extra])
    sample_cols = [c for c in df.columns if c not in meta_cols]
    if not sample_cols:
        fail(f"No sample dosage columns detected in {path}")
    out = pd.DataFrame({
        "SNP": df[snp_col].astype(str).str.strip(),
        "REF": df[ref_col].astype(str).str.strip().str.upper(),
        "ALT": df[alt_col].astype(str).str.strip().str.upper(),
    })
    for sc in sample_cols:
        out[sc] = pd.to_numeric(df[sc], errors="coerce")
    return out, sample_cols


def _plot_prs_distributions(prs_df: pd.DataFrame, score_cols: list[str], out_png: Path) -> None:
    plt = setup_matplotlib()
    n_show = min(len(score_cols), 4)
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.4), dpi=180)

    palette = ["#2563eb", "#0f766e", "#d97706", "#dc2626"]
    for idx, col in enumerate(score_cols[:n_show]):
        z_col = f"{col}_z"
        vals = prs_df[z_col].dropna().to_numpy()
        if len(vals) > 0:
            axes[0].hist(vals, bins=min(25, max(8, len(vals) // 4)), alpha=0.45, color=palette[idx % len(palette)], label=col, edgecolor="white")
    axes[0].axvline(0.0, color="#334155", linestyle="--", lw=1.0)
    axes[0].set_xlabel("Standardized PRS (Z-score)")
    axes[0].set_ylabel("Individuals")
    axes[0].set_title("C+T Standardized PRS Distributions")
    axes[0].legend(frameon=False, fontsize=8)

    # Panel B: Correlation or primary PRS rank plot
    primary_z = f"{score_cols[0]}_z"
    vals = np.sort(prs_df[primary_z].dropna().to_numpy())
    if len(vals) > 0:
        pct = np.linspace(0, 100, len(vals))
        axes[1].plot(pct, vals, color="#0f766e", lw=2.0)
        axes[1].axhline(1.2816, color="#dc2626", linestyle=":", lw=1.0, label="Top 10% (Z=1.28)")
        axes[1].axhline(-1.2816, color="#64748b", linestyle=":", lw=1.0, label="Bottom 10% (Z=-1.28)")
        axes[1].set_xlabel("Cohort Percentile (%)")
        axes[1].set_ylabel(f"{primary_z}")
        axes[1].set_title(f"Risk Stratification Curve ({score_cols[0]})")
        axes[1].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    fig.savefig(out_png, dpi=180)
    plt.close(fig)


def _ld_clump_plink2(
    ss_df: pd.DataFrame, vcf_path: Path, p_cutoff: float, window_kb: int, r2_thresh: float
) -> set[str] | None:
    """Run PLINK 2.0 `--clump` on VCF genotypes when `plink2` is installed on PATH."""
    import shutil
    import subprocess
    import tempfile

    exe = shutil.which("plink2")
    if not exe or not (vcf_path.name.lower().endswith(".vcf") or vcf_path.name.lower().endswith(".vcf.gz")):
        return None
    with tempfile.TemporaryDirectory() as td:
        ss_tmp = Path(td) / "sumstats.tsv"
        out_pref = Path(td) / "clump"
        ss_df[["SNP", "P"]].dropna().to_csv(ss_tmp, sep="\t", index=False)
        cmd = [
            exe,
            "--vcf", str(vcf_path),
            "--clump", str(ss_tmp),
            "--clump-id-field", "SNP",
            "--clump-p-field", "P",
            "--clump-p1", str(p_cutoff),
            "--clump-r2", str(r2_thresh),
            "--clump-kb", str(window_kb),
            "--out", str(out_pref),
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
        clumps_file = Path(f"{out_pref}.clumps")
        if proc.returncode != 0 or not clumps_file.is_file():
            return None
        cdf = pd.read_csv(clumps_file, sep=r"\s+", comment=None)
        id_col = next((c for c in cdf.columns if c.upper() in ("ID", "SNP")), None)
        if id_col is None:
            return None
        return set(cdf[id_col].astype(str).str.strip())


def _ld_clump_dosage_matrix(
    merged: pd.DataFrame, dosage_mat: np.ndarray, window_kb: int, r2_thresh: float
) -> np.ndarray:
    """Exact PLINK greedy LD clumping (P-value order, +/- window_kb, Pearson r^2 >= r2_thresh) on dosage matrix."""
    m = len(merged)
    if m <= 1 or window_kb <= 0:
        return np.ones(m, dtype=bool)
    order = np.argsort(merged["P"].to_numpy(dtype=float), kind="mergesort")
    chroms = merged["CHR"].astype(str).to_numpy()
    positions = pd.to_numeric(merged["POS"], errors="coerce").to_numpy(dtype=float)
    win_bp = float(window_kb) * 1000.0

    X = dosage_mat.copy()
    valid_cnt = np.sum(np.isfinite(X), axis=1)
    row_means = np.divide(np.nansum(X, axis=1), valid_cnt, out=np.zeros(m, dtype=float), where=valid_cnt > 0)
    inds = np.where(~np.isfinite(X))
    X[inds] = np.take(row_means, inds[0])
    X = X - X.mean(axis=1, keepdims=True)
    norms = np.linalg.norm(X, axis=1)

    keep = np.zeros(m, dtype=bool)
    suppressed = np.zeros(m, dtype=bool)
    for idx in order:
        if suppressed[idx]:
            continue
        keep[idx] = True
        c_i = chroms[idx]
        p_i = positions[idx]
        n_i = norms[idx]
        if not np.isfinite(p_i) or n_i <= 1e-12:
            continue
        same_win = (~suppressed) & (chroms == c_i) & (np.abs(positions - p_i) <= win_bp)
        same_win[idx] = False
        cand_idx = np.where(same_win)[0]
        if len(cand_idx) == 0:
            continue
        denom = n_i * norms[cand_idx]
        valid = denom > 1e-12
        if np.any(valid):
            r = (X[cand_idx[valid]] @ X[idx]) / denom[valid]
            suppressed[cand_idx[valid][(r * r) >= r2_thresh]] = True
    return keep


def main() -> None:
    ap = argparse.ArgumentParser(description="Clumping + Thresholding (C+T) Polygenic Risk Score computation (PLINK 2.0 / LD r^2)")
    ap.add_argument("--sumstats", required=True, help="GWAS summary-statistics TSV/CSV")
    ap.add_argument("--genotypes", required=True, help="Individual genotypes: multi-sample VCF/VCF.gz or dosage matrix TSV/CSV")
    ap.add_argument("--output_dir", required=True, help="Output directory")
    ap.add_argument("--p_thresholds", default="5e-8,1e-5,1e-3,0.01,0.05,1.0", help="Comma-separated P-value thresholds for C+T grid")
    ap.add_argument("--clump_kb", type=int, default=250, help="LD clumping window in kb (default 250)")
    ap.add_argument("--clump_r2", type=float, default=0.1, help="LD clumping r^2 threshold (default 0.1, PLINK standard)")
    ap.add_argument("--palindromic_eaf_tol", type=float, default=0.08, help="Drop palindromic SNPs with |EAF-0.5| <= tol (default 0.08)")
    ap.add_argument("--phenotype", default="", help="Optional individual phenotype/covariate TSV/CSV (with sample_id/IID) to merge for gwas_prs_eval")
    args = ap.parse_args()

    if args.clump_kb < 0:
        fail(f"--clump_kb must be non-negative, got {args.clump_kb}")
    if not (0.0 < args.clump_r2 <= 1.0):
        fail(f"--clump_r2 must be in (0, 1], got {args.clump_r2}")
    if not (0.0 <= args.palindromic_eaf_tol < 0.5):
        fail(f"--palindromic_eaf_tol must be in [0.0, 0.5), got {args.palindromic_eaf_tol}")
    try:
        p_grid = sorted({float(x.strip()) for x in args.p_thresholds.split(",") if x.strip()})
    except ValueError:
        fail(f"--p_thresholds must contain valid numeric P-values, got: {args.p_thresholds}")
    if not p_grid or any((not np.isfinite(p)) or p <= 0.0 or p > 1.0 for p in p_grid):
        fail(f"--p_thresholds values must be in (0, 1], got: {p_grid}")

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    ss_df, _ = parse_sumstats(args.sumstats, require_alleles=True, require_beta_se=True)
    geno_path = Path(args.genotypes)
    geno_df, samples = _load_genotypes(geno_path)

    ss_dedup = ss_df[ss_df["P"] <= max(p_grid)].sort_values("P").drop_duplicates(subset=["SNP"], keep="first")
    geno_dedup = geno_df.drop_duplicates(subset=["SNP"], keep="first")

    # Prefer PLINK 2.0 `--clump` when installed on PATH with VCF input; else exact cohort-LD r^2 clumping
    plink_keep = _ld_clump_plink2(ss_dedup, geno_path, max(p_grid), args.clump_kb, args.clump_r2)
    if plink_keep is not None:
        clump_backend = "plink2_ld_clump"
        merged = ss_dedup[ss_dedup["SNP"].isin(plink_keep)].merge(geno_dedup, on="SNP", how="inner").reset_index(drop=True)
    else:
        clump_backend = "cohort_dosage_ld_r2"
        merged = ss_dedup.merge(geno_dedup, on="SNP", how="inner").reset_index(drop=True)
        if not merged.empty and len(samples) >= 3:
            d_raw = merged[samples].to_numpy(dtype=float)
            d_raw[(d_raw < 0.0) | (d_raw > 2.0)] = np.nan
            keep_mask = _ld_clump_dosage_matrix(merged, d_raw, args.clump_kb, args.clump_r2)
            merged = merged.loc[keep_mask].reset_index(drop=True)
        elif not merged.empty:
            clump_backend = "distance_only_small_n"
            kept_snps = set(clump_by_distance(merged, p_cutoff=max(p_grid), window_kb=args.clump_kb)["SNP"])
            merged = merged[merged["SNP"].isin(kept_snps)].reset_index(drop=True)
    if merged.empty:
        fail("Zero overlapping SNPs between clumped summary statistics and genotype matrix")

    dosage_mat = merged[samples].to_numpy(dtype=float)  # M x N
    # Treat out-of-range dosage codes (e.g., PLINK -9 missing values) as NaN
    dosage_mat[(dosage_mat < 0.0) | (dosage_mat > 2.0)] = np.nan
    # Empirical ALT allele frequency in cohort for palindromic disambiguation (avoid empty-slice warnings)
    valid_counts = np.sum(np.isfinite(dosage_mat), axis=1)
    cohort_af = np.divide(
        np.nansum(dosage_mat, axis=1),
        2.0 * valid_counts,
        out=np.full(dosage_mat.shape[0], np.nan, dtype=float),
        where=valid_counts > 0,
    )

    aligned_rows: list[dict[str, Any]] = []
    aligned_dosages: list[np.ndarray] = []
    n_flipped = 0
    n_strand = 0
    n_dropped_pal = 0
    n_dropped_mm = 0

    for idx, r in merged.iterrows():
        ea, nea = str(r["EA"]), str(r["NEA"])
        ref, alt = str(r["REF"]), str(r["ALT"])
        beta = float(r["BETA"])
        pval = float(r["P"])
        eaf_ss = float(r["EAF"]) if pd.notna(r["EAF"]) else np.nan
        af_c = float(cohort_af[idx]) if np.isfinite(cohort_af[idx]) else np.nan
        if not np.isfinite(beta):
            continue

        # Dosage counts ALT allele. If EA == ALT & NEA == REF -> +beta; if EA == REF & NEA == ALT -> -beta.
        pal = is_palindromic(ea, nea)
        sign = 1.0
        action = "aligned_alt"
        if pal:
            if (not np.isfinite(eaf_ss)) or (not np.isfinite(af_c)) or abs(eaf_ss - 0.5) <= args.palindromic_eaf_tol or abs(af_c - 0.5) <= args.palindromic_eaf_tol:
                n_dropped_pal += 1
                continue
            same_dir = (eaf_ss < 0.5 and af_c < 0.5) or (eaf_ss > 0.5 and af_c > 0.5)
            if not same_dir:
                sign = -1.0
                n_flipped += 1
                action = "palindromic_eaf_flipped"
            else:
                action = "palindromic_eaf_aligned"
        else:
            if ea == alt and nea == ref:
                sign = 1.0
            elif ea == ref and nea == alt:
                sign = -1.0
                n_flipped += 1
                action = "allele_flipped"
            elif strand_flip(ea) == alt and strand_flip(nea) == ref:
                sign = 1.0
                n_strand += 1
                action = "strand_flipped"
            elif strand_flip(ea) == ref and strand_flip(nea) == alt:
                sign = -1.0
                n_flipped += 1
                n_strand += 1
                action = "strand_and_allele_flipped"
            else:
                n_dropped_mm += 1
                continue

        d_vec = dosage_mat[idx].copy()
        # Mean-impute missing genotypes so missingness does not shrink PRS toward 0
        nan_mask = ~np.isfinite(d_vec)
        if nan_mask.all():
            continue
        if nan_mask.any():
            d_vec[nan_mask] = float(np.nanmean(d_vec))

        aligned_dosages.append(d_vec)
        aligned_rows.append({
            "SNP": r["SNP"],
            "CHR": r["CHR"],
            "POS": r["POS"],
            "EA_sumstats": ea,
            "NEA_sumstats": nea,
            "REF_geno": ref,
            "ALT_geno": alt,
            "BETA_aligned_to_ALT": round(sign * beta, 6),
            "P": pval,
            "cohort_ALT_AF": round(af_c, 4) if np.isfinite(af_c) else np.nan,
            "harmonization": action,
        })

    if not aligned_rows:
        fail("No SNPs remained after allele/strand harmonization with genotype file")

    weights_df = pd.DataFrame(aligned_rows)
    G = np.vstack(aligned_dosages)  # M_aligned x N_samples
    beta_vec = weights_df["BETA_aligned_to_ALT"].to_numpy(dtype=float)
    p_vec = weights_df["P"].to_numpy(dtype=float)

    prs_out = pd.DataFrame({"sample_id": samples})
    threshold_summary: list[dict[str, Any]] = []
    score_cols: list[str] = []
    warnings_list: list[str] = []

    for pt in p_grid:
        mask = p_vec <= pt
        n_snps = int(mask.sum())
        tag = f"prs_p_{str(pt).replace('-', 'm').replace('.', 'p')}"
        if n_snps == 0:
            threshold_summary.append({"p_threshold": pt, "score_col": tag, "n_snps": 0})
            continue
        raw_prs = (beta_vec[mask] @ G[mask, :]) / float(n_snps)
        sd = float(np.std(raw_prs, ddof=1)) if len(raw_prs) > 1 else 0.0
        if sd > 1e-12:
            z_prs = (raw_prs - float(np.mean(raw_prs))) / sd
        else:
            z_prs = np.zeros_like(raw_prs)
            warnings_list.append(f"{tag}: zero cohort PRS variance (sd=0); Z-scores set to 0")
        prs_out[tag] = np.round(raw_prs, 6)
        prs_out[f"{tag}_z"] = np.round(z_prs, 5)
        score_cols.append(tag)
        threshold_summary.append({
            "p_threshold": pt,
            "score_col": tag,
            "n_snps": n_snps,
            "mean_raw": round(float(np.mean(raw_prs)), 6),
            "sd_raw": round(sd, 6),
        })

    if not score_cols:
        fail(f"Zero SNPs passed any threshold in p_thresholds={p_grid}")

    # Default alias `prs` pointing to the broadest populated threshold (or most informative)
    primary_col = score_cols[-1]
    prs_out["prs"] = prs_out[primary_col]

    # Optional merge with phenotype/covariates so output feeds straight into gwas_prs_eval.py
    merged_pheno = False
    if args.phenotype.strip():
        pheno_df = read_table(args.phenotype)
        id_col = next((c for c in pheno_df.columns if c.lower() in ("sample_id", "iid", "id", "subject_id")), None)
        if id_col is None:
            fail(f"Phenotype file {args.phenotype} requires sample_id/IID column")
        pheno_df[id_col] = pheno_df[id_col].astype(str).str.strip()
        pheno_df = pheno_df.drop_duplicates(subset=[id_col], keep="first")
        prs_out = prs_out.merge(pheno_df, left_on="sample_id", right_on=id_col, how="inner")
        if prs_out.empty:
            fail(f"Zero overlapping sample IDs between genotypes ({samples[:3]}) and phenotype column '{id_col}'")
        merged_pheno = True

    scores_tsv = out_dir / "prs_scores.tsv"
    weights_tsv = out_dir / "prs_snp_weights.tsv"
    plot_png = out_dir / "prs_distribution.png"

    params = {"p_thresholds": p_grid, "clump_kb": args.clump_kb, "clump_r2": args.clump_r2, "clump_backend": clump_backend, "palindromic_eaf_tol": args.palindromic_eaf_tol}
    inputs = [str(args.sumstats), str(args.genotypes)] + ([str(args.phenotype)] if merged_pheno else [])
    write_tsv(prs_out, scores_tsv, tool="gwas_prs_score", title="Individual-Level C+T Polygenic Risk Scores", skill="gwas-prs", inputs=inputs, parameters=params)
    write_tsv(weights_df, weights_tsv, tool="gwas_prs_score", title="Harmonized C+T PRS SNP Weights", skill="gwas-prs", inputs=inputs, parameters=params)
    _plot_prs_distributions(prs_out, score_cols, plot_png)
    write_artifact(plot_png, tool="gwas_prs_score", title="Standardized C+T PRS Distributions & Risk Curve", skill="gwas-prs", inputs=inputs, parameters=params)

    emit({
        "status": "ok",
        "tool": "gwas_prs_score",
        "clump_backend": clump_backend,
        "n_samples": len(prs_out),
        "n_snps_harmonized": len(weights_df),
        "primary_prs_col": primary_col,
        "phenotype_merged": merged_pheno,
        "warnings": warnings_list,
        "harmonization": {
            "n_flipped": n_flipped,
            "n_strand_flipped": n_strand,
            "n_dropped_palindromic": n_dropped_pal,
            "n_dropped_mismatch": n_dropped_mm,
        },
        "threshold_grid": threshold_summary,
        "artifacts": {
            "prs_scores_tsv": str(scores_tsv),
            "prs_snp_weights_tsv": str(weights_tsv),
            "prs_distribution_png": str(plot_png),
        },
    })


if __name__ == "__main__":
    main()
