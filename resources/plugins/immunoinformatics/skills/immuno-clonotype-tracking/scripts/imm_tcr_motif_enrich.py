#!/usr/bin/env python3
"""GLIPH2-Style TCR CDR3 Local & Gapped Motif Enrichment and Convergence Analysis.

Methodological references:
  - Huang H, Wang C, Rubelt F, Scriba TJ & Davis MM (2020) Nat. Biotechnol. 38(10):1194-1202
    (GLIPH2 local contiguous/gapped CDR3 motif enrichment and V-gene/length convergence).
  - Glanville J et al. (2017) Nature 547(7661):94-98
    (identifying antigen-specificity groups in the T-cell receptor repertoire).
  - Dash P et al. (2017) Nature 547(7661):89-93
    (CDR3 core loop definition excluding conserved N/C-terminal anchor residues).
  - Benjamini Y & Hochberg Y (1995) J. R. Stat. Soc. B 57(1):289-300
    (Benjamini-Hochberg FDR multiple testing control).
"""

from __future__ import annotations

import argparse
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats

SCRIPT_DIR = Path(__file__).resolve().parent
PLUGIN_LIB = SCRIPT_DIR.parent.parent.parent / "lib"
if PLUGIN_LIB.exists():
    sys.path.insert(0, str(PLUGIN_LIB))
sys.path.insert(0, str(SCRIPT_DIR))

from _common import (  # noqa: E402
    STANDARD_AAS,
    bh_fdr,
    emit,
    fail,
    harmonize_repertoire_inputs,
    normalize_gene_base,
    parse_str_list,
    setup_matplotlib,
    write_artifact,
    write_tsv,
)


def extract_core_motifs(cdr3: str, k_sizes: list[int], include_gapped: bool, trim_n: int, trim_c: int) -> set[tuple[str, str]]:
    """Extract unique (motif, motif_type) from the trimmed CDR3 core loop."""
    if len(cdr3) <= trim_n + trim_c + 2:
        return set()
    core = cdr3[trim_n : len(cdr3) - trim_c] if trim_c > 0 else cdr3[trim_n:]
    if not core or not all(ch in STANDARD_AAS for ch in core):
        return set()

    motifs: set[tuple[str, str]] = set()
    L = len(core)
    for k in k_sizes:
        if L >= k:
            mtype = f"contiguous_{k}mer"
            for i in range(L - k + 1):
                motifs.add((core[i : i + k], mtype))
    if include_gapped and L >= 4:
        for i in range(L - 3):
            sub = core[i : i + 4]
            motifs.add((f"{sub[0]}.{sub[2]}{sub[3]}", "gapped_4mer"))
            motifs.add((f"{sub[0]}{sub[1]}.{sub[3]}", "gapped_4mer"))
    return motifs


def collapse_unique_clonotypes(df: pd.DataFrame, locus: str) -> pd.DataFrame:
    """Filter productive clonotypes for target locus and collapse to unique (cdr3_aa, v_base)."""
    sub = df[df["productive"]].copy()
    if locus.upper() != "ALL":
        sub = sub[sub["locus"].str.upper() == locus.upper()].copy()
    if sub.empty:
        fail(f"No productive clonotypes found for locus '{locus}'.")

    sub["cdr3_aa"] = sub["cdr3_aa"].astype(str).str.strip().str.upper()
    sub = sub[sub["cdr3_aa"].map(lambda s: len(s) >= 6 and all(ch in STANDARD_AAS for ch in s))].copy()
    if sub.empty:
        fail("No valid standard-amino-acid CDR3 sequences (>= 6 aa) found.")

    sub["v_base"] = sub["v_call"].map(normalize_gene_base)
    sub["j_base"] = sub["j_call"].map(normalize_gene_base)

    agg = (
        sub.groupby(["cdr3_aa", "v_base"], as_index=False)
        .agg(
            j_base=("j_base", "first"),
            duplicate_count=("duplicate_count", "sum"),
            n_samples=("sample_id", "nunique"),
            samples=("sample_id", lambda s: ",".join(sorted(set(map(str, s)))[:5])),
        )
    )
    agg["cdr3_len"] = agg["cdr3_aa"].str.len()
    return agg


def build_empirical_null_clonotypes(target_df: pd.DataFrame, trim_n: int, trim_c: int, n_multiplier: int = 5, seed: int = 42) -> list[str]:
    """Generate position-matched shuffled CDR3 cores as fallback background when no reference repertoire is supplied."""
    rng = np.random.default_rng(seed)
    cores_by_len: dict[int, list[str]] = defaultdict(list)
    for seq in target_df["cdr3_aa"]:
        if len(seq) > trim_n + trim_c + 2:
            c = seq[trim_n : len(seq) - trim_c] if trim_c > 0 else seq[trim_n:]
            cores_by_len[len(c)].append(c)

    bg_seqs: list[str] = []
    pad_n = "C" * trim_n
    pad_c = "F" * trim_c
    for clen, c_list in cores_by_len.items():
        pos_pools = [[s[pos] for s in c_list] for pos in range(clen)]
        n_gen = len(c_list) * n_multiplier
        for _ in range(n_gen):
            core_s = "".join(pos_pools[pos][int(rng.integers(0, len(pos_pools[pos])))] for pos in range(clen))
            bg_seqs.append(pad_n + core_s + pad_c)
    return bg_seqs


def make_motif_plot(motif_df: pd.DataFrame, out_path: Path, bg_mode: str) -> None:
    plt = setup_matplotlib()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 5.2), dpi=300)

    m_colors = {
        "contiguous_3mer": "#1B4F72",
        "contiguous_4mer": "#C0392B",
        "gapped_4mer": "#0F766E",
    }
    plot_df = motif_df[np.isfinite(motif_df["fisher_pvalue"]) & (motif_df["fold_enrichment"] > 0)].copy()
    plot_df["log2_fe"] = np.log2(plot_df["fold_enrichment"].to_numpy(dtype=float))
    plot_df["neg_log10_p"] = -np.log10(np.maximum(plot_df["fisher_pvalue"].to_numpy(dtype=float), 1e-300))

    sig_df = plot_df[plot_df["significant"]]
    ns_df = plot_df[~plot_df["significant"]]

    if not ns_df.empty:
        ax1.scatter(ns_df["log2_fe"], ns_df["neg_log10_p"], s=18, alpha=0.45, color="#94A3B8", label="NS")
    for mtype, grp in sig_df.groupby("motif_type"):
        ax1.scatter(
            grp["log2_fe"],
            grp["neg_log10_p"],
            s=36,
            alpha=0.88,
            color=m_colors.get(str(mtype), "#D97706"),
            edgecolors="#0F172A",
            linewidths=0.4,
            label=str(mtype),
        )

    for _, r in sig_df.head(10).iterrows():
        ax1.annotate(
            str(r["motif"]),
            xy=(float(r["log2_fe"]), float(r["neg_log10_p"])),
            xytext=(4, 3),
            textcoords="offset points",
            fontsize=7.8,
            fontweight="bold",
            color="#0F172A",
        )

    ax1.axvline(1.0, linestyle="--", color="#64748B", linewidth=0.8)
    ax1.set_xlabel(r"$\log_2(\mathrm{Fold\ Enrichment})$ (Target vs Reference)", fontsize=9.5)
    ax1.set_ylabel(r"$-\log_{10}(\mathrm{Fisher\ }P)$", fontsize=9.5)
    ax1.set_title(f"A. CDR3 Motif Enrichment Volcano ({bg_mode})", fontsize=10.2, fontweight="bold", loc="left")
    ax1.legend(frameon=False, fontsize=7.8, loc="upper left")

    top_b = (sig_df if len(sig_df) > 0 else plot_df).head(12).copy()
    if not top_b.empty:
        top_b = top_b.iloc[::-1]
        y_pos = np.arange(len(top_b))
        cols_b = [m_colors.get(str(mt), "#1B4F72") for mt in top_b["motif_type"]]
        ax2.barh(y_pos, top_b["fold_enrichment"].to_numpy(dtype=float), color=cols_b, alpha=0.88, edgecolor="#0F172A", linewidth=0.5)
        ax2.set_yticks(y_pos)
        ax2.set_yticklabels([f"{r['motif']} (n={int(r['n_target_clones'])})" for _, r in top_b.iterrows()], fontsize=8.3)
        max_fe = float(top_b["fold_enrichment"].max())
        for yi, (_, r) in enumerate(top_b.iterrows()):
            v_txt = f"{r['v_gene_top']} ({100*r['v_gene_purity']:.0f}%)" if r["v_gene_top"] else ""
            ax2.text(
                float(r["fold_enrichment"]) + max_fe * 0.02,
                yi,
                f"FDR={r['fdr']:.1e} {v_txt}".strip(),
                va="center",
                ha="left",
                fontsize=7.3,
                color="#0F172A",
            )
        ax2.set_xlim(0, max_fe * 1.48)
        ax2.set_xlabel("Fold Enrichment (Target / Reference Frequency)", fontsize=9.5)
        ax2.set_title("B. Top Enriched CDR3 Specificity Motifs", fontsize=10.2, fontweight="bold", loc="left")
    else:
        ax2.axis("off")
        ax2.text(0.5, 0.5, "No candidate motifs", ha="center", va="center")

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="GLIPH2-style TCR CDR3 local & gapped motif enrichment and V-gene convergence analysis."
    )
    parser.add_argument("--target_repertoire", required=True, help="Target/enriched TCR repertoire TSV/CSV (AIRR/10x/MiXCR/TRUST4).")
    parser.add_argument("--output_dir", required=True, help="Output directory.")
    parser.add_argument(
        "--reference_repertoire",
        default=None,
        help="Optional reference/control TCR repertoire TSV/CSV. If omitted, uses --target_samples/--reference_samples split or position-matched shuffled background.",
    )
    parser.add_argument("--target_samples", nargs="*", default=None, help="Optional target sample_id(s) inside a multi-sample repertoire.")
    parser.add_argument("--reference_samples", nargs="*", default=None, help="Optional reference sample_id(s) inside a multi-sample repertoire.")
    parser.add_argument("--locus", default="TRB", help="Target TCR locus (default TRB; pass ALL to pool).")
    parser.add_argument("--k_sizes", default="3,4", help="Comma-separated contiguous motif lengths (default 3,4).")
    parser.add_argument("--include_gapped", nargs="?", const="true", default="true", help="Include single-gap 4-mer motifs X.XX / XX.X (default true).")
    parser.add_argument("--trim_n", type=int, default=3, help="Conserved N-terminal CDR3 anchor residues to trim (default 3).")
    parser.add_argument("--trim_c", type=int, default=3, help="Conserved C-terminal CDR3 anchor residues to trim (default 3).")
    parser.add_argument("--min_target_clones", type=int, default=3, help="Minimum unique target clonotypes containing motif (default 3).")
    parser.add_argument("--fdr_cutoff", type=float, default=0.05, help="BH FDR threshold (default 0.05).")
    parser.add_argument("--min_fold_enrichment", type=float, default=2.0, help="Minimum fold enrichment for significant call (default 2.0).")
    args = parser.parse_args()

    k_sizes = sorted({int(x) for x in parse_str_list([args.k_sizes]) if int(x) >= 2})
    if not k_sizes:
        fail("--k_sizes must contain integers >= 2 (e.g. 3,4).")
    include_gapped = str(args.include_gapped).strip().lower() in {"true", "1", "yes", "y"}

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    tgt_raw, _ = harmonize_repertoire_inputs([args.target_repertoire])
    tgt_samps = parse_str_list(args.target_samples)
    ref_samps = parse_str_list(args.reference_samples)

    if args.reference_repertoire:
        ref_raw, _ = harmonize_repertoire_inputs([args.reference_repertoire])
        if tgt_samps:
            tgt_raw = tgt_raw[tgt_raw["sample_id"].isin(tgt_samps)].copy()
        if ref_samps:
            ref_raw = ref_raw[ref_raw["sample_id"].isin(ref_samps)].copy()
        tgt_clones = collapse_unique_clonotypes(tgt_raw, args.locus)
        ref_clones = collapse_unique_clonotypes(ref_raw, args.locus)
        ref_seqs = ref_clones["cdr3_aa"].tolist()
        bg_mode = "explicit_reference"
    elif tgt_samps and ref_samps:
        t_sub = tgt_raw[tgt_raw["sample_id"].isin(tgt_samps)].copy()
        r_sub = tgt_raw[tgt_raw["sample_id"].isin(ref_samps)].copy()
        tgt_clones = collapse_unique_clonotypes(t_sub, args.locus)
        ref_clones = collapse_unique_clonotypes(r_sub, args.locus)
        ref_seqs = ref_clones["cdr3_aa"].tolist()
        bg_mode = "sample_split_reference"
    else:
        tgt_clones = collapse_unique_clonotypes(tgt_raw, args.locus)
        ref_seqs = build_empirical_null_clonotypes(tgt_clones, args.trim_n, args.trim_c, n_multiplier=5, seed=42)
        bg_mode = "position_matched_null"

    n_tgt = len(tgt_clones)
    n_ref = len(ref_seqs)
    if n_tgt < args.min_target_clones:
        fail(f"Target repertoire has only {n_tgt} unique productive clonotypes (< min_target_clones={args.min_target_clones}).")
    if n_ref < 5:
        fail(f"Reference background has too few sequences ({n_ref}).")

    v_counts_global = Counter(v for v in tgt_clones["v_base"] if v)
    n_v_total = sum(v_counts_global.values())
    len_counts_global = Counter(int(x) for x in tgt_clones["cdr3_len"])

    tgt_motif_idx: dict[tuple[str, str], list[int]] = defaultdict(list)
    for idx, seq in enumerate(tgt_clones["cdr3_aa"]):
        for m_key in extract_core_motifs(seq, k_sizes, include_gapped, args.trim_n, args.trim_c):
            tgt_motif_idx[m_key].append(idx)

    cand_keys = {k for k, v in tgt_motif_idx.items() if len(v) >= args.min_target_clones}
    if not cand_keys:
        fail(f"No CDR3 motifs found in >= {args.min_target_clones} unique target clonotypes.")

    ref_motif_counts: Counter[tuple[str, str]] = Counter()
    for seq in ref_seqs:
        for m_key in extract_core_motifs(seq, k_sizes, include_gapped, args.trim_n, args.trim_c):
            if m_key in cand_keys:
                ref_motif_counts[m_key] += 1

    rows: list[dict[str, Any]] = []
    for m_key in sorted(cand_keys):
        motif, mtype = m_key
        idxs = tgt_motif_idx[m_key]
        k_tgt = len(idxs)
        k_ref = int(ref_motif_counts.get(m_key, 0))

        table = [[k_tgt, n_tgt - k_tgt], [k_ref, n_ref - k_ref]]
        _, pval = stats.fisher_exact(table, alternative="greater")

        tgt_freq = k_tgt / n_tgt
        ref_freq = k_ref / n_ref
        fe = ((k_tgt + 0.5) / (n_tgt + 1.0)) / ((k_ref + 0.5) / (n_ref + 1.0))
        or_val = ((k_tgt + 0.5) * (n_ref - k_ref + 0.5)) / max((n_tgt - k_tgt + 0.5) * (k_ref + 0.5), 1e-12)

        sub_c = tgt_clones.iloc[idxs]
        v_list = [v for v in sub_c["v_base"] if v]
        if v_list and n_v_total > 0:
            v_top, v_top_cnt = Counter(v_list).most_common(1)[0]
            v_purity = v_top_cnt / len(v_list)
            v_global_k = v_counts_global[v_top]
            v_conv_p = float(stats.hypergeom.sf(v_top_cnt - 1, n_v_total, v_global_k, len(v_list)))
        else:
            v_top, v_purity, v_conv_p = "", 0.0, 1.0

        lens = sub_c["cdr3_len"].to_numpy(dtype=int)
        len_mode, len_mode_cnt = Counter(lens.tolist()).most_common(1)[0]
        len_conv_p = float(stats.hypergeom.sf(len_mode_cnt - 1, n_tgt, len_counts_global[len_mode], len(lens)))
        rows.append({
            "motif": motif,
            "motif_type": mtype,
            "n_target_clones": k_tgt,
            "n_ref_clones": k_ref,
            "target_freq": round(tgt_freq, 6),
            "ref_freq": round(ref_freq, 6),
            "fold_enrichment": round(float(fe), 4),
            "odds_ratio": round(float(or_val), 4),
            "fisher_pvalue": float(pval),
            "v_gene_top": v_top,
            "v_gene_purity": round(float(v_purity), 4),
            "v_convergence_p": float(v_conv_p),
            "modal_cdr3_len": int(len_mode),
            "len_convergence_p": float(len_conv_p),
            "mean_cdr3_len": round(float(np.mean(lens)), 2),
            "sd_cdr3_len": round(float(np.std(lens, ddof=1)) if len(lens) > 1 else 0.0, 2),
            "target_abundance_sum": round(float(sub_c["duplicate_count"].sum()), 2),
            "example_cdr3s": ";".join(sub_c.sort_values("duplicate_count", ascending=False)["cdr3_aa"].head(5).tolist()),
        })

    motif_df = pd.DataFrame(rows)
    motif_df["fdr"] = bh_fdr(motif_df["fisher_pvalue"].to_numpy(dtype=float))
    motif_df["significant"] = (
        (motif_df["fdr"] <= args.fdr_cutoff)
        & (motif_df["fold_enrichment"] >= args.min_fold_enrichment)
    )
    motif_df = motif_df.sort_values(["fisher_pvalue", "fold_enrichment"], ascending=[True, False]).reset_index(drop=True)

    sig_motifs = motif_df[motif_df["significant"]]
    export_set = sig_motifs if len(sig_motifs) > 0 else motif_df.head(10)
    member_rows: list[dict[str, Any]] = []
    for _, mr in export_set.iterrows():
        m_key = (str(mr["motif"]), str(mr["motif_type"]))
        for idx in tgt_motif_idx[m_key]:
            cr = tgt_clones.iloc[idx]
            member_rows.append({
                "motif": mr["motif"],
                "motif_type": mr["motif_type"],
                "motif_fdr": mr["fdr"],
                "cdr3_aa": cr["cdr3_aa"],
                "v_base": cr["v_base"],
                "j_base": cr["j_base"],
                "cdr3_len": int(cr["cdr3_len"]),
                "duplicate_count": float(cr["duplicate_count"]),
                "samples": cr["samples"],
            })
    members_df = pd.DataFrame(member_rows)

    motif_path = out_dir / "tcr_enriched_motifs.tsv"
    member_path = out_dir / "tcr_motif_members.tsv"
    fig_path = out_dir / "imm_tcr_motif_enrich.png"

    params_meta = {
        "locus": args.locus,
        "background_mode": bg_mode,
        "k_sizes": k_sizes,
        "include_gapped": include_gapped,
        "trim_n": args.trim_n,
        "trim_c": args.trim_c,
        "min_target_clones": args.min_target_clones,
        "fdr_cutoff": args.fdr_cutoff,
        "min_fold_enrichment": args.min_fold_enrichment,
    }
    write_tsv(motif_df, motif_path, tool="imm_tcr_motif_enrich", title="GLIPH2-Style Enriched TCR CDR3 Motifs",
              skill="immuno-clonotype-tracking", inputs=[args.target_repertoire, args.reference_repertoire], parameters=params_meta)
    write_tsv(members_df, member_path, tool="imm_tcr_motif_enrich", title="TCR Clonotype Members of Enriched CDR3 Motifs",
              skill="immuno-clonotype-tracking", inputs=[args.target_repertoire, args.reference_repertoire], parameters=params_meta)

    make_motif_plot(motif_df, fig_path, bg_mode)
    write_artifact(fig_path, tool="imm_tcr_motif_enrich", title="TCR CDR3 Motif Enrichment Volcano & Convergence Plot",
                   skill="immuno-clonotype-tracking", inputs=[args.target_repertoire, args.reference_repertoire], parameters=params_meta)

    emit({
        "status": "ok",
        "tool": "imm_tcr_motif_enrich",
        "locus": args.locus,
        "background_mode": bg_mode,
        "n_target_clonotypes": n_tgt,
        "n_reference_clonotypes": n_ref,
        "n_motifs_tested": int(len(motif_df)),
        "n_significant_motifs": int(motif_df["significant"].sum()),
        "top_motifs": motif_df.head(10).to_dict(orient="records"),
        "outputs": {
            "enriched_motifs": str(motif_path),
            "motif_members": str(member_path),
            "figure": str(fig_path),
        },
    })


if __name__ == "__main__":
    main()
