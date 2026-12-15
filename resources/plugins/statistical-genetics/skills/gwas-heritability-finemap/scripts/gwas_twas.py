#!/usr/bin/env python3
"""Summary-statistics Transcriptome-Wide Association Study (S-PrediXcan / MetaXcan).

Implements gene-level association testing by integrating GWAS summary statistics
with cis-eQTL prediction weights and a reference LD covariance/correlation matrix.

Methodological references:
  - Barbeira, A. N. et al. Exploring the phenotypic consequences of tissue specific
    gene expression variation inferred from GWAS summary statistics.
    Nature Communications 9, 1825 (2018). (S-PrediXcan / MetaXcan Eq. 2)
  - Gusev, A. et al. Integrative approaches for large-scale transcriptome-wide
    association studies. Nature Genetics 48, 245-252 (2016). (FUSION TWAS)
  - Benjamini, Y. & Hochberg, Y. Controlling the false discovery rate: a practical
    and powerful approach to multiple testing. J. R. Stat. Soc. B 57, 289-300 (1995).
"""
from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

SCRIPT_DIR = Path(__file__).resolve().parent
PLUGIN_ROOT = SCRIPT_DIR.parents[2]
sys.path.insert(0, str(PLUGIN_ROOT / "lib"))

from _common import (  # noqa: E402
    chrom_sort_key,
    emit,
    fail,
    is_palindromic,
    is_valid_iupac_allele,
    normalize_chrom,
    parse_sumstats,
    read_table,
    resolve_column,
    setup_matplotlib,
    strand_flip,
    write_artifact,
    write_tsv,
)

GENE_CANDS = ("gene", "gene_id", "ensembl_id", "ensg", "feature", "id")
GENE_NAME_CANDS = ("gene_name", "symbol", "hgnc_symbol", "gene_symbol")
SNP_CANDS = ("snp", "rsid", "varid", "variant_id", "rs_id", "markername")
WEIGHT_CANDS = ("weight", "beta", "w", "eqtl_weight", "effect")
W_EA_CANDS = ("eff_allele", "ea", "a1", "alt", "effect_allele", "counted_allele")
W_NEA_CANDS = ("ref_allele", "nea", "a2", "ref", "other_allele", "non_effect_allele")
W_EAF_CANDS = ("eaf", "af", "maf", "freq", "effect_allele_frequency")
CHR_CANDS = ("chr", "chrom", "chromosome")
POS_CANDS = ("pos", "bp", "start", "tss", "position")


def _bh_fdr(pvals: np.ndarray) -> np.ndarray:
    arr = np.asarray(pvals, dtype=float)
    n = arr.size
    if n == 0:
        return np.array([], dtype=float)
    safe = np.where(np.isfinite(arr), np.clip(arr, 0.0, 1.0), 1.0)
    order = np.argsort(safe)
    ranked = safe[order] * n / np.arange(1, n + 1, dtype=float)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n, dtype=float)
    out[order] = np.clip(ranked, 0.0, 1.0)
    return out


def _project_psd(mat: np.ndarray, floor: float = 1e-8) -> np.ndarray:
    sym = 0.5 * (mat + mat.T)
    eigvals, eigvecs = np.linalg.eigh(sym)
    eigvals_clipped = np.maximum(eigvals, floor)
    return (eigvecs * eigvals_clipped) @ eigvecs.T


def _harmonize_allele(
    g_ea: str,
    g_nea: str,
    w_ea: str,
    w_nea: str,
    g_eaf: float,
    w_eaf: float,
    drop_palindromic: bool,
) -> tuple[int | None, str]:
    """Return (sign in {+1, -1} or None if dropped, reason)."""
    if not (
        is_valid_iupac_allele(g_ea)
        and is_valid_iupac_allele(g_nea)
        and is_valid_iupac_allele(w_ea)
        and is_valid_iupac_allele(w_nea)
    ):
        return None, "invalid_allele"
    if g_ea == g_nea or w_ea == w_nea:
        return None, "monomorphic_allele"

    pal = is_palindromic(g_ea, g_nea)
    if pal:
        if drop_palindromic:
            return None, "palindromic_dropped"
        # Same orientation or swapped? Must disambiguate using EAF when available
        if {g_ea, g_nea} != {w_ea, w_nea}:
            return None, "allele_mismatch"
        if np.isfinite(g_eaf) and np.isfinite(w_eaf):
            if abs(g_eaf - 0.5) <= 0.08 or abs(w_eaf - 0.5) <= 0.08:
                return None, "ambiguous_palindromic"
            # Direct match if frequencies are on the same side of 0.5
            same_side = (g_eaf > 0.5) == (w_eaf > 0.5)
            return (1 if same_side else -1), "palindromic_eaf_aligned"
        return None, "ambiguous_palindromic_no_eaf"

    # Non-palindromic
    if g_ea == w_ea and g_nea == w_nea:
        return 1, "direct_match"
    if g_ea == w_nea and g_nea == w_ea:
        return -1, "swapped_alleles"

    fg_ea, fg_nea = strand_flip(g_ea), strand_flip(g_nea)
    if fg_ea == w_ea and fg_nea == w_nea:
        return 1, "strand_flipped_match"
    if fg_ea == w_nea and fg_nea == w_ea:
        return -1, "strand_flipped_swap"
    return None, "allele_mismatch"


def _load_ld_lookup(
    path: str | Path | None,
    ld_type: str,
) -> tuple[dict[tuple[str, str], float], dict[str, dict[tuple[str, str], float]], str]:
    """Load LD covariance/correlation table (long pairwise or square matrix).

    Returns (global_pairs, gene_pairs, resolved_ld_type).
    """
    if path is None:
        return {}, {}, "diagonal_fallback"

    df = read_table(path)
    lower = {str(c).strip().lower(): str(c).strip() for c in df.columns}
    s1_col = next((lower[c] for c in ("rsid1", "snp1", "var1", "variant1", "id1") if c in lower), None)
    s2_col = next((lower[c] for c in ("rsid2", "snp2", "var2", "variant2", "id2") if c in lower), None)
    val_col = next((lower[c] for c in ("value", "cov", "covariance", "r", "corr", "correlation", "ld") if c in lower), None)
    gene_col = next((lower[c] for c in GENE_CANDS if c in lower), None)

    global_pairs: dict[tuple[str, str], float] = {}
    gene_pairs: dict[str, dict[tuple[str, str], float]] = {}
    diag_vals: list[float] = []
    off_vals: list[float] = []

    if s1_col is not None and s2_col is not None and val_col is not None:
        # Long-format pairwise LD table (PrediXcan covariance.txt style)
        s1_arr = df[s1_col].astype(str).str.strip().tolist()
        s2_arr = df[s2_col].astype(str).str.strip().tolist()
        v_arr = pd.to_numeric(df[val_col], errors="coerce").to_numpy(dtype=float)
        g_arr = df[gene_col].astype(str).str.strip().tolist() if gene_col is not None else None
        for idx, (u, v, val) in enumerate(zip(s1_arr, s2_arr, v_arr)):
            if not np.isfinite(val):
                continue
            if u == v:
                diag_vals.append(float(val))
            else:
                off_vals.append(abs(float(val)))
            if g_arr is not None:
                g = g_arr[idx]
                bucket = gene_pairs.setdefault(g, {})
                bucket[(u, v)] = float(val)
                bucket[(v, u)] = float(val)
            else:
                global_pairs[(u, v)] = float(val)
                global_pairs[(v, u)] = float(val)
    else:
        # Square matrix with first column = SNP IDs and remaining columns = SNP IDs
        first_col = df.columns[0]
        row_snps = df[first_col].astype(str).str.strip().tolist()
        col_snps = [str(c).strip() for c in df.columns[1:]]
        mat = df.iloc[:, 1:].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
        if mat.shape[0] != mat.shape[1] or set(row_snps) != set(col_snps) or len(set(row_snps)) != len(row_snps):
            fail(
                f"LD file '{path}' must be either a long pairwise table (SNP1, SNP2, cov/r) "
                f"or a labeled square SNP x SNP matrix with unique matching SNP IDs."
            )
        for i, u in enumerate(row_snps):
            for j, v in enumerate(col_snps):
                val = mat[i, j]
                if np.isfinite(val):
                    global_pairs[(u, v)] = float(val)
                    if u == v:
                        diag_vals.append(float(val))
                    else:
                        off_vals.append(abs(float(val)))

    resolved = ld_type
    if resolved == "auto":
        if diag_vals:
            med_diag = float(np.median(diag_vals))
            max_off = float(max(off_vals)) if off_vals else 0.0
            if abs(med_diag - 1.0) < 0.05 and max_off <= 1.05:
                resolved = "correlation"
            else:
                resolved = "covariance"
        elif val_col and val_col.lower() in {"r", "corr", "correlation"}:
            resolved = "correlation"
        else:
            resolved = "covariance"
    return global_pairs, gene_pairs, resolved


def _plot_twas_overview(res_df: pd.DataFrame, out_png: Path, fdr_alpha: float) -> None:
    plt = setup_matplotlib()
    fig, axes = plt.subplots(1, 2, figsize=(12.2, 4.9), gridspec_kw={"width_ratios": [1.35, 1.0]})

    # Panel A: Signed TWAS Z-score Manhattan/Index plot
    ax = axes[0]
    plot_df = res_df.copy()
    has_coords = bool((plot_df["chr"] != "").any() and plot_df["pos"].notna().any())
    if has_coords:
        plot_df["_ck"] = plot_df["chr"].map(chrom_sort_key)
        plot_df = plot_df.sort_values(["_ck", "pos"], na_position="last").reset_index(drop=True)
    else:
        plot_df = plot_df.sort_values("gene_id").reset_index(drop=True)

    x_vals = np.arange(len(plot_df), dtype=float)
    z_vals = plot_df["zscore"].to_numpy(dtype=float)
    sig_mask = plot_df["fdr"].to_numpy(dtype=float) <= fdr_alpha

    pos_sig = sig_mask & (z_vals >= 0)
    neg_sig = sig_mask & (z_vals < 0)
    ns_mask = ~sig_mask

    ax.scatter(x_vals[ns_mask], z_vals[ns_mask], s=18, color="#94a3b8", alpha=0.65, edgecolors="none", label="NS")
    if pos_sig.any():
        ax.scatter(
            x_vals[pos_sig],
            z_vals[pos_sig],
            s=36,
            color="#c0392b",
            alpha=0.92,
            edgecolors="white",
            linewidths=0.4,
            label=f"Positive (FDR <= {fdr_alpha:g})",
        )
    if neg_sig.any():
        ax.scatter(
            x_vals[neg_sig],
            z_vals[neg_sig],
            s=36,
            color="#1f618d",
            alpha=0.92,
            edgecolors="white",
            linewidths=0.4,
            label=f"Negative (FDR <= {fdr_alpha:g})",
        )

    ax.axhline(0.0, color="#475569", lw=0.8)
    bonf_z = float(stats.norm.isf(0.05 / (2.0 * max(1, len(plot_df)))))
    ax.axhline(bonf_z, color="#64748b", lw=0.9, ls="--", label=f"Bonferroni |Z|={bonf_z:.2f}")
    ax.axhline(-bonf_z, color="#64748b", lw=0.9, ls="--")

    # Annotate top 8 significant (or top 5 overall) genes by |Z|
    top_idx = np.argsort(-np.abs(z_vals))[: min(8, len(plot_df))]
    for idx in top_idx:
        if sig_mask[idx] or idx in top_idx[:3]:
            lbl = str(plot_df.loc[idx, "gene_name"] or plot_df.loc[idx, "gene_id"])
            dy = 0.35 if z_vals[idx] >= 0 else -0.55
            ax.annotate(
                lbl,
                xy=(x_vals[idx], z_vals[idx]),
                xytext=(x_vals[idx], z_vals[idx] + dy),
                fontsize=7.8,
                fontweight="bold" if sig_mask[idx] else "normal",
                color="#1e293b",
                ha="center",
            )

    ax.set_xlabel("Genes (ordered by genomic position)" if has_coords else "Genes (alphabetical index)")
    ax.set_ylabel("S-PrediXcan TWAS Z-score")
    ax.set_title("A. Transcriptome-Wide Gene Association Profile", fontweight="bold")
    ax.legend(frameon=False, loc="upper right", fontsize=8)
    ax.grid(axis="y", alpha=0.25, ls=":")

    # Panel B: Top ranked genes by |Z|
    ax2 = axes[1]
    top_n = min(15, len(res_df))
    top_df = res_df.reindex(res_df["zscore"].abs().sort_values(ascending=False).index).head(top_n)
    top_df = top_df.iloc[::-1].reset_index(drop=True)
    labels = [str(r["gene_name"] or r["gene_id"]) for _, r in top_df.iterrows()]
    colors = [
        "#c0392b" if (r["fdr"] <= fdr_alpha and r["zscore"] >= 0)
        else "#1f618d" if (r["fdr"] <= fdr_alpha and r["zscore"] < 0)
        else "#94a3b8"
        for _, r in top_df.iterrows()
    ]
    y_pos = np.arange(len(top_df))
    ax2.barh(y_pos, top_df["zscore"].to_numpy(dtype=float), color=colors, height=0.68, alpha=0.9)
    ax2.axvline(0.0, color="#334155", lw=0.8)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels(labels, fontsize=8.2)
    ax2.set_xlabel("TWAS Z-score")
    ax2.set_title(f"B. Top {top_n} Genes by |Z-score|", fontweight="bold")
    ax2.grid(axis="x", alpha=0.25, ls=":")

    fig.tight_layout()
    fig.savefig(out_png, dpi=180, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Run S-PrediXcan / MetaXcan summary-statistics TWAS."
    )
    parser.add_argument("--sumstats", required=True, help="GWAS summary statistics TSV/CSV.")
    parser.add_argument("--weights", required=True, help="Cis-eQTL prediction weights TSV/CSV.")
    parser.add_argument("--output_dir", required=True, help="Output directory.")
    parser.add_argument("--ld_cov", default=None, help="Optional reference LD covariance/correlation table.")
    parser.add_argument(
        "--ld_type",
        choices=["auto", "covariance", "correlation"],
        default="auto",
        help="Interpret ld_cov as covariance, correlation, or auto-detect (default auto).",
    )
    parser.add_argument("--min_snps", type=int, default=1, help="Minimum matched eQTL SNPs per gene (default 1).")
    parser.add_argument("--fdr_alpha", type=float, default=0.05, help="BH FDR significance threshold (default 0.05).")
    parser.add_argument(
        "--drop_palindromic",
        nargs="?",
        const="true",
        default="false",
        help="Drop all palindromic (A/T, C/G) SNPs instead of frequency alignment (true/false, default false).",
    )
    args = parser.parse_args()
    drop_pal = str(args.drop_palindromic).strip().lower() in {"true", "1", "yes", "y"}

    if args.min_snps < 1:
        fail("--min_snps must be >= 1")
    if not (0.0 < args.fdr_alpha < 1.0):
        fail("--fdr_alpha must be in (0, 1)")

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Load & standardize GWAS summary stats
    gwas, gwas_meta = parse_sumstats(args.sumstats, require_alleles=True, require_beta_se=False)
    gwas = gwas[np.isfinite(gwas["Z"])].copy()
    gwas = gwas.sort_values("P", ascending=True).drop_duplicates(subset=["SNP"], keep="first").reset_index(drop=True)
    if gwas.empty:
        fail("No valid GWAS variants with finite Z-scores after parsing.")

    gwas_lookup = gwas.set_index("SNP")[["EA", "NEA", "Z", "BETA", "SE", "EAF", "CHR", "POS"]].to_dict("index")

    # 2. Load eQTL weights
    wdf = read_table(args.weights)
    gene_col = resolve_column(wdf, GENE_CANDS, "gene")
    snp_col = resolve_column(wdf, SNP_CANDS, "SNP")
    weight_col = resolve_column(wdf, WEIGHT_CANDS, "weight")
    wea_col = resolve_column(wdf, W_EA_CANDS, "weight effect allele")
    wnea_col = resolve_column(wdf, W_NEA_CANDS, "weight reference/other allele")
    gname_col = resolve_column(wdf, GENE_NAME_CANDS, "gene_name", required=False)
    weaf_col = resolve_column(wdf, W_EAF_CANDS, "weight EAF", required=False)
    wchr_col = resolve_column(wdf, CHR_CANDS, "chromosome", required=False)
    wpos_col = resolve_column(wdf, POS_CANDS, "position", required=False)

    raw_gene_id = wdf[gene_col].where(wdf[gene_col].notna(), "").astype(str).str.strip()
    if gname_col:
        raw_gname = wdf[gname_col].where(wdf[gname_col].notna(), "").astype(str).str.strip()
        raw_gname = raw_gname.where((raw_gname != "") & (raw_gname.str.lower() != "nan"), raw_gene_id)
    else:
        raw_gname = raw_gene_id
    weights = pd.DataFrame(
        {
            "gene_id": raw_gene_id,
            "gene_name": raw_gname,
            "snp": wdf[snp_col].where(wdf[snp_col].notna(), "").astype(str).str.strip(),
            "weight": pd.to_numeric(wdf[weight_col], errors="coerce"),
            "w_ea": wdf[wea_col].where(wdf[wea_col].notna(), "").astype(str).str.strip().str.upper(),
            "w_nea": wdf[wnea_col].where(wdf[wnea_col].notna(), "").astype(str).str.strip().str.upper(),
            "w_eaf": pd.to_numeric(wdf[weaf_col], errors="coerce") if weaf_col else np.nan,
            "chr": wdf[wchr_col].map(normalize_chrom) if wchr_col else "",
            "pos": pd.to_numeric(wdf[wpos_col], errors="coerce") if wpos_col else np.nan,
        }
    )
    weights = weights[
        (weights["gene_id"] != "")
        & (weights["snp"] != "")
        & np.isfinite(weights["weight"])
        & (weights["weight"] != 0.0)
    ].copy()
    if weights.empty:
        fail("No valid non-zero eQTL weights found.")

    # 3. Load optional LD covariance/correlation matrix
    global_ld, gene_ld, resolved_ld_type = _load_ld_lookup(args.ld_cov, args.ld_type)
    warnings_list: list[str] = []
    if resolved_ld_type == "diagonal_fallback":
        warnings_list.append(
            "No --ld_cov matrix provided; using diagonal SNP variance approximation (assumes independent eQTL SNPs within each gene)."
        )

    # 4. Per-gene S-PrediXcan / MetaXcan computation
    harmonize_counts: dict[str, int] = {}
    records: list[dict[str, Any]] = []
    n_genes_total = int(weights["gene_id"].nunique())
    n_dup_weight_rows = 0
    n_genes_missing_ld = 0

    for gene_id, gdf in weights.groupby("gene_id", sort=False):
        if gdf["snp"].duplicated().any():
            n_dup_weight_rows += int(gdf["snp"].duplicated().sum())
            gdf = gdf.reindex(gdf["weight"].abs().sort_values(ascending=False).index).drop_duplicates(subset=["snp"], keep="first")
        n_snps_model = int(len(gdf))
        gene_name = str(gdf["gene_name"].iloc[0])
        gene_chr = str(gdf["chr"].iloc[0]) if (gdf["chr"] != "").any() else ""
        gene_pos = float(gdf["pos"].dropna().iloc[0]) if gdf["pos"].notna().any() else np.nan

        matched_snps: list[str] = []
        matched_w: list[float] = []
        matched_z: list[float] = []
        matched_beta: list[float] = []
        matched_se: list[float] = []
        matched_eaf: list[float] = []

        for _, row in gdf.iterrows():
            snp = str(row["snp"])
            ginfo = gwas_lookup.get(snp)
            if ginfo is None:
                continue
            g_eaf = float(ginfo["EAF"]) if ginfo["EAF"] is not None and np.isfinite(ginfo["EAF"]) else np.nan
            w_eaf = float(row["w_eaf"]) if np.isfinite(row["w_eaf"]) else np.nan
            sign, reason = _harmonize_allele(
                str(ginfo["EA"]),
                str(ginfo["NEA"]),
                str(row["w_ea"]),
                str(row["w_nea"]),
                g_eaf,
                w_eaf,
                drop_pal,
            )
            harmonize_counts[reason] = harmonize_counts.get(reason, 0) + 1
            if sign is None:
                continue

            matched_snps.append(snp)
            matched_w.append(float(row["weight"]))
            matched_z.append(float(sign) * float(ginfo["Z"]))
            beta_v = float(ginfo["BETA"]) if ginfo["BETA"] is not None and np.isfinite(ginfo["BETA"]) else np.nan
            se_v = float(ginfo["SE"]) if ginfo["SE"] is not None and np.isfinite(ginfo["SE"]) and ginfo["SE"] > 0 else np.nan
            matched_beta.append(float(sign) * beta_v if np.isfinite(beta_v) else np.nan)
            matched_se.append(se_v)
            eaf_use = g_eaf if np.isfinite(g_eaf) else w_eaf
            matched_eaf.append(eaf_use)

            if not gene_chr and ginfo.get("CHR"):
                gene_chr = str(ginfo["CHR"])
            if not np.isfinite(gene_pos) and ginfo.get("POS") is not None and np.isfinite(ginfo["POS"]):
                gene_pos = float(ginfo["POS"])

        m = len(matched_snps)
        if m < args.min_snps:
            continue

        w_vec = np.asarray(matched_w, dtype=float)
        z_vec = np.asarray(matched_z, dtype=float)
        beta_vec = np.asarray(matched_beta, dtype=float)
        se_vec = np.asarray(matched_se, dtype=float)
        eaf_vec = np.asarray(matched_eaf, dtype=float)

        # Build SNP genotype SD vector (sigma_l)
        eaf_sd = np.where(
            np.isfinite(eaf_vec) & (eaf_vec > 0.0) & (eaf_vec < 1.0),
            np.sqrt(2.0 * np.clip(eaf_vec, 1e-4, 1.0 - 1e-4) * (1.0 - np.clip(eaf_vec, 1e-4, 1.0 - 1e-4))),
            1.0,
        )

        # Build gene-level LD covariance matrix Sigma_g
        pair_map = gene_ld.get(str(gene_id), global_ld)
        has_ld_entries = bool(pair_map) and any((s, s) in pair_map or any((s, s2) in pair_map for s2 in matched_snps) for s in matched_snps)
        if resolved_ld_type in ("covariance", "correlation") and not has_ld_entries and m > 1:
            n_genes_missing_ld += 1
        if resolved_ld_type == "covariance" and has_ld_entries:
            sigma_mat = np.zeros((m, m), dtype=float)
            for i in range(m):
                dval = pair_map.get((matched_snps[i], matched_snps[i]))
                sigma_mat[i, i] = float(dval) if (dval is not None and dval > 0) else float(eaf_sd[i] ** 2)
                for j in range(i + 1, m):
                    cval = pair_map.get((matched_snps[i], matched_snps[j]), 0.0)
                    sigma_mat[i, j] = float(cval)
                    sigma_mat[j, i] = float(cval)
            sigma_mat = _project_psd(sigma_mat)
            sigma_l = np.sqrt(np.maximum(np.diag(sigma_mat), 1e-12))
        elif resolved_ld_type == "correlation" and has_ld_entries:
            corr_mat = np.eye(m, dtype=float)
            for i in range(m):
                for j in range(i + 1, m):
                    rval = pair_map.get((matched_snps[i], matched_snps[j]), 0.0)
                    rval = float(np.clip(rval, -0.999999, 0.999999))
                    corr_mat[i, j] = rval
                    corr_mat[j, i] = rval
            corr_mat = _project_psd(corr_mat)
            # Re-normalize diagonal to 1 after PSD projection
            d_inv = 1.0 / np.sqrt(np.maximum(np.diag(corr_mat), 1e-12))
            corr_mat = corr_mat * np.outer(d_inv, d_inv)
            sigma_l = eaf_sd
            sigma_mat = corr_mat * np.outer(sigma_l, sigma_l)
        else:
            sigma_l = eaf_sd
            sigma_mat = np.diag(sigma_l ** 2)

        # Predicted expression variance: var_g = w^T Sigma_g w
        var_g = float(w_vec @ sigma_mat @ w_vec)
        if not np.isfinite(var_g) or var_g <= 1e-12:
            continue
        sigma_g = math.sqrt(var_g)

        # S-PrediXcan Eq. 2: Z_g = sum_l (w_l * sigma_l / sigma_g * Z_l)
        z_gene = float(np.sum(w_vec * (sigma_l / sigma_g) * z_vec))
        p_gene = float(max(2.0 * stats.norm.sf(abs(z_gene)), 1e-300))

        # Effect size & SE when BETA + SE are available for all matched SNPs
        if np.all(np.isfinite(beta_vec)) and np.all(np.isfinite(se_vec)):
            effect_size = float(np.sum(w_vec * (sigma_l ** 2) * beta_vec) / var_g)
            if abs(z_gene) > 1e-8 and abs(effect_size) > 0:
                se_gene = float(abs(effect_size / z_gene))
            else:
                # Diagonal SE fallback when Z ~ 0
                se_gene = float(math.sqrt(np.sum((w_vec * (sigma_l ** 2) * se_vec) ** 2)) / var_g)
        else:
            effect_size = np.nan
            se_gene = np.nan

        top_i = int(np.argmax(np.abs(z_vec)))
        records.append(
            {
                "gene_id": str(gene_id),
                "gene_name": gene_name,
                "chr": gene_chr,
                "pos": gene_pos,
                "zscore": z_gene,
                "effect_size": effect_size,
                "se": se_gene,
                "pvalue": p_gene,
                "n_snps_model": n_snps_model,
                "n_snps_used": m,
                "frac_snps_used": round(m / max(1, n_snps_model), 4),
                "var_g": var_g,
                "top_snp": matched_snps[top_i],
                "top_snp_z": float(z_vec[top_i]),
            }
        )

    if n_dup_weight_rows > 0:
        warnings_list.append(f"Deduplicated {n_dup_weight_rows} duplicate (gene, SNP) weight rows (retained largest |weight|).")
    if n_genes_missing_ld > 0:
        warnings_list.append(f"{n_genes_missing_ld} multi-SNP gene(s) had no entries in --ld_cov and fell back to diagonal LD.")
    if not records:
        fail("No testable genes remained after allele harmonization and --min_snps filtering.")

    res_df = pd.DataFrame(records)
    res_df["fdr"] = _bh_fdr(res_df["pvalue"].to_numpy(dtype=float))
    res_df["p_bonf"] = np.minimum(res_df["pvalue"].to_numpy(dtype=float) * len(res_df), 1.0)
    res_df["significant_fdr"] = res_df["fdr"] <= args.fdr_alpha
    res_df["significant_bonf"] = res_df["p_bonf"] <= 0.05
    res_df = res_df.sort_values(["pvalue", "zscore"], ascending=[True, False]).reset_index(drop=True)

    sig_df = res_df[res_df["significant_fdr"]].copy().reset_index(drop=True)

    params_rec = {
        "ld_type": resolved_ld_type,
        "min_snps": args.min_snps,
        "fdr_alpha": args.fdr_alpha,
        "drop_palindromic": bool(drop_pal),
    }
    in_paths = [args.sumstats, args.weights] + ([args.ld_cov] if args.ld_cov else [])

    res_tsv = out_dir / "twas_results.tsv"
    sig_tsv = out_dir / "twas_significant.tsv"
    fig_png = out_dir / "twas_overview.png"

    write_tsv(
        res_df,
        res_tsv,
        tool="gwas:gene_twas",
        title="S-PrediXcan / MetaXcan Gene-Level TWAS Results",
        skill="gwas-heritability-finemap",
        inputs=in_paths,
        parameters=params_rec,
    )
    write_tsv(
        sig_df,
        sig_tsv,
        tool="gwas:gene_twas",
        title=f"TWAS Significant Genes (BH FDR <= {args.fdr_alpha:g})",
        skill="gwas-heritability-finemap",
        inputs=in_paths,
        parameters=params_rec,
    )
    _plot_twas_overview(res_df, fig_png, args.fdr_alpha)
    write_artifact(
        fig_png,
        tool="gwas:gene_twas",
        title="Transcriptome-Wide Association Study (TWAS) Overview",
        skill="gwas-heritability-finemap",
        inputs=in_paths,
        parameters=params_rec,
    )

    top_hits = res_df.head(10)[
        ["gene_id", "gene_name", "zscore", "effect_size", "se", "pvalue", "fdr", "n_snps_used", "top_snp"]
    ].to_dict(orient="records")

    emit(
        {
            "method": "S-PrediXcan / MetaXcan (Barbeira et al. Nat Commun 2018)",
            "ld_mode": resolved_ld_type,
            "n_genes_in_weights": n_genes_total,
            "n_genes_tested": int(len(res_df)),
            "n_significant_fdr": int(res_df["significant_fdr"].sum()),
            "n_significant_bonferroni": int(res_df["significant_bonf"].sum()),
            "fdr_alpha": float(args.fdr_alpha),
            "gwas_input_variants": int(gwas_meta["n_input"]),
            "harmonization_summary": harmonize_counts,
            "warnings": warnings_list,
            "top_genes": top_hits,
            "outputs": {
                "twas_results": str(res_tsv),
                "twas_significant": str(sig_tsv),
                "twas_overview_plot": str(fig_png),
            },
        }
    )


if __name__ == "__main__":
    main()
