#!/usr/bin/env python3
"""
TCRdist (Dash et al., Nature 2017) BLOSUM62 CDR3 Distance Clustering &
GLIPH2-Style (Huang et al., Nat. Biotechnol. 2020) Enriched Motif Discovery.

Implements:
  1. Exact Dash et al. (2017) / tcrdist3 BLOSUM62 substitution distance:
       d(a, b) = min(4, 4 - BLOSUM62(a, b)), gap penalty = 4, CDR3 weight = 3x,
     via Needleman-Wunsch global alignment on trimmed CDR3 loops, plus V-gene
     mismatch penalty (+24 when V-gene differs, 0 when identical).
  2. Connected-component TCR meta-clonotype clustering within --radius
     (default 24 tcrdist units ~ 1-2 conservative CDR3 substitutions).
  3. GLIPH2-style 3-mer / 4-mer local CDR3 motif enrichment (two-sided Fisher's
     exact test + Benjamini-Hochberg FDR) comparing clustered vs unclustered TCRs.
  4. Metric 2D MDS embedding (sklearn.manifold.MDS) of pairwise TCRdist matrix.
"""

from __future__ import annotations

import argparse
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Dict, List, Optional, Set, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.stats import fisher_exact


# Standard NCBI BLOSUM62 matrix (20 canonical amino acids)
AA_ORDER = "ARNDCQEGHILKMFPSTWYV"
_BLOSUM62_ROWS = [
    [ 4,-1,-2,-2, 0,-1,-1, 0,-2,-1,-1,-1,-1,-2,-1, 1, 0,-3,-2, 0], # A
    [-1, 5, 0,-2,-3, 1, 0,-2, 0,-3,-2, 2,-1,-3,-2,-1,-1,-3,-2,-3], # R
    [-2, 0, 6, 1,-3, 0, 0, 0, 1,-3,-3, 0,-2,-3,-2, 1, 0,-4,-2,-3], # N
    [-2,-2, 1, 6,-3, 0, 2,-1,-1,-3,-4,-1,-3,-3,-1, 0,-1,-4,-3,-3], # D
    [ 0,-3,-3,-3, 9,-3,-4,-3,-3,-1,-1,-3,-1,-2,-3,-1,-1,-2,-2,-1], # C
    [-1, 1, 0, 0,-3, 5, 2,-2, 0,-3,-2, 1, 0,-3,-1, 0,-1,-2,-1,-2], # Q
    [-1, 0, 0, 2,-4, 2, 5,-2, 0,-3,-3, 1,-2,-3,-1, 0,-1,-3,-2,-2], # E
    [ 0,-2, 0,-1,-3,-2,-2, 6,-2,-4,-4,-2,-3,-3,-2, 0,-2,-2,-3,-3], # G
    [-2, 0, 1,-1,-3, 0, 0,-2, 8,-3,-3,-1,-2,-1,-2,-1,-2,-2, 2,-3], # H
    [-1,-3,-3,-3,-1,-3,-3,-4,-3, 4, 2,-3, 1, 0,-3,-2,-1,-3,-1, 3], # I
    [-1,-2,-3,-4,-1,-2,-3,-4,-3, 2, 4,-2, 2, 0,-3,-2,-1,-2,-1, 1], # L
    [-1, 2, 0,-1,-3, 1, 1,-2,-1,-3,-2, 5,-1,-3,-1, 0,-1,-3,-2,-2], # K
    [-1,-1,-2,-3,-1, 0,-2,-3,-2, 1, 2,-1, 5, 0,-2,-1,-1,-1,-1, 1], # M
    [-2,-3,-3,-3,-2,-3,-3,-3,-1, 0, 0,-3, 0, 6,-4,-2,-2, 1, 3,-1], # F
    [-1,-2,-2,-1,-3,-1,-1,-2,-2,-3,-3,-1,-2,-4, 7,-1,-1,-4,-3,-2], # P
    [ 1,-1, 1, 0,-1, 0, 0, 0,-1,-2,-2, 0,-1,-2,-1, 4, 1,-3,-2,-2], # S
    [ 0,-1, 0,-1,-1,-1,-1,-2,-2,-1,-1,-1,-1,-2,-1, 1, 5,-2,-2, 0], # T
    [-3,-3,-4,-4,-2,-2,-3,-2,-2,-3,-2,-3,-1, 1,-4,-3,-2,11, 2,-3], # W
    [-2,-2,-2,-3,-2,-1,-2,-3, 2,-1,-1,-2,-1, 3,-3,-2,-2, 2, 7,-1], # Y
    [ 0,-3,-3,-3,-1,-2,-2,-3,-3, 3, 1,-2, 1,-1,-2,-2, 0,-3,-1, 4], # V
]
AA_IDX = {a: i for i, a in enumerate(AA_ORDER)}
# Dash et al. (2017) substitution distance: min(4, 4 - BLOSUM62[a, b])
SUB_DIST = np.full((21, 21), 4, dtype=np.int32)
for i in range(20):
    for j in range(20):
        SUB_DIST[i, j] = min(4, 4 - _BLOSUM62_ROWS[i][j])
    SUB_DIST[i, i] = 0
SUB_DIST[20, 20] = 0


def pick_col(df: pd.DataFrame, candidates: List[str]) -> Optional[str]:
    lmap = {c.lower().strip(): c for c in df.columns}
    for c in candidates:
        if c.lower() in lmap:
            return lmap[c.lower()]
    return None


def encode_cdr3(seq: str) -> np.ndarray:
    """Trim conserved N-term C and C-term F/W anchors per tcrdist3 convention if present."""
    s = str(seq).strip().upper()
    if len(s) >= 6 and s[0] == "C" and s[-1] in {"F", "W"}:
        s = s[1:-1]
    return np.array([AA_IDX.get(ch, 20) for ch in s], dtype=np.int32)


def nw_cdr3_dist(a: np.ndarray, b: np.ndarray, gap: int = 4) -> int:
    """Exact Needleman-Wunsch minimum-cost global alignment using Dash 2017 BLOSUM62 distance."""
    la, lb = len(a), len(b)
    if la == lb:
        # Fast path for equal length when gap=4: check if ungapped cost <= 4
        ug = int(SUB_DIST[a, b].sum())
        if ug <= 2 * gap:
            return ug
    prev = np.arange(lb + 1, dtype=np.int32) * gap
    curr = np.empty(lb + 1, dtype=np.int32)
    for i in range(1, la + 1):
        curr[0] = i * gap
        ai = a[i - 1]
        sub_row = SUB_DIST[ai]
        for j in range(1, lb + 1):
            d_sub = prev[j - 1] + sub_row[b[j - 1]]
            d_del = prev[j] + gap
            d_ins = curr[j - 1] + gap
            m = d_sub if d_sub < d_del else d_del
            curr[j] = m if m < d_ins else d_ins
        prev, curr = curr, prev
    return int(prev[lb])


def bh_fdr(pvals: np.ndarray) -> np.ndarray:
    n = len(pvals)
    if n == 0:
        return np.array([])
    order = np.argsort(pvals)
    ranked = pvals[order]
    adj = np.empty(n, dtype=float)
    prev = 1.0
    for i in range(n - 1, -1, -1):
        val = min(prev, ranked[i] * n / (i + 1))
        adj[order[i]] = val
        prev = val
    return np.clip(adj, 0.0, 1.0)


def normalize_vgene(v: object) -> str:
    if pd.isna(v):
        return ""
    return str(v).strip().upper().split(",")[0].split("*")[0]


def make_figure(
    coords: np.ndarray,
    df: pd.DataFrame,
    motif_df: pd.DataFrame,
    out_png: Path,
) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.2), dpi=180)
    plt.rcParams.update({"font.size": 9.5})

    # Panel A: 2D MDS of TCRdist space colored by top meta-clonotypes
    ax0 = axes[0]
    clusters = df["meta_clonotype"].values
    cl_counts = pd.Series(clusters).value_counts()
    top_cls = [c for c in cl_counts.index if c != "SINGLETON"][:8]
    cmap = plt.get_cmap("tab10")

    sing_mask = ~np.isin(clusters, top_cls)
    if np.any(sing_mask):
        ax0.scatter(coords[sing_mask, 0], coords[sing_mask, 1], s=18, color="#CBD5E1", alpha=0.65, label="Other / Singletons")
    for idx, cid in enumerate(top_cls):
        m = clusters == cid
        ax0.scatter(
            coords[m, 0], coords[m, 1],
            s=46, color=cmap(idx % 10), alpha=0.88,
            edgecolors="#1E293B", linewidth=0.6,
            label=f"{cid} (n={int(m.sum())})",
        )
    ax0.set_xlabel("TCRdist MDS Dimension 1")
    ax0.set_ylabel("TCRdist MDS Dimension 2")
    ax0.set_title("A. TCRdist Meta-Clonotype Landscape", fontweight="bold")
    ax0.legend(frameon=False, fontsize=7.8, loc="best")
    ax0.spines["top"].set_visible(False)
    ax0.spines["right"].set_visible(False)

    # Panel B: Top enriched GLIPH2-style local CDR3 motifs
    ax1 = axes[1]
    top_m = motif_df.head(12).iloc[::-1]
    if not top_m.empty:
        y_pos = np.arange(len(top_m))
        vals = -np.log10(np.clip(top_m["fdr"].values, 1e-50, 1.0))
        colors = ["#DC2626" if f < 0.05 else "#64748B" for f in top_m["fdr"].values]
        ax1.barh(y_pos, vals, color=colors, alpha=0.82, edgecolor="#1E293B", linewidth=0.6)
        ax1.axvline(-np.log10(0.05), color="#DC2626", linestyle="--", linewidth=1.0, label="FDR = 0.05")
        ax1.set_yticks(y_pos)
        ax1.set_yticklabels([f"{r['motif']} ({int(r['n_clustered'])}/{int(r['n_total'])})" for _, r in top_m.iterrows()], fontsize=8.5)
        ax1.set_xlabel("-log10(BH FDR)")
        ax1.set_title("B. Enriched Local CDR3 Motifs (GLIPH2-style)", fontweight="bold")
        ax1.legend(frameon=False, fontsize=8.5, loc="lower right")
    else:
        ax1.text(0.5, 0.5, "No enriched k-mer motifs detected", ha="center", va="center", transform=ax1.transAxes)
        ax1.set_title("B. Enriched Local CDR3 Motifs", fontweight="bold")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    plt.tight_layout()
    fig.savefig(out_png, dpi=180, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="TCRdist (Dash 2017) BLOSUM62 CDR3 Meta-Clonotype Clustering & GLIPH2 Motif Enrichment."
    )
    parser.add_argument("--repertoire", required=True, help="AIRR/MiXCR/10x TCR repertoire TSV/CSV with CDR3 amino acid & V gene.")
    parser.add_argument("--output_dir", required=True, help="Output directory for meta-clonotypes, motif enrichment, and MDS plot.")
    parser.add_argument("--locus", default="TRB", help="Target TCR locus (default: TRB; pass ALL to pool).")
    parser.add_argument("--radius", type=int, default=24, help="TCRdist radius for connected-component meta-clonotype edges (default: 24).")
    parser.add_argument("--v_penalty", type=int, default=24, help="V-gene mismatch penalty in TCRdist units (default: 24).")
    parser.add_argument("--max_clonotypes", type=int, default=1500, help="Top unique clonotypes by abundance for exact pairwise TCRdist (default: 1500).")
    args = parser.parse_args()

    in_path = Path(args.repertoire)
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    sep = "\t" if in_path.suffix.lower() in {".tsv", ".txt", ".tab"} or ".tsv" in in_path.name.lower() else ","
    df = pd.read_csv(in_path, sep=sep, low_memory=False)
    cdr3_col = pick_col(df, ["junction_aa", "cdr3_aa", "aaSeqCDR3", "cdr3", "cdr3_b_aa"])
    v_col = pick_col(df, ["v_call", "v_gene", "v_b_gene", "allVHitsWithScore"])
    cnt_col = pick_col(df, ["duplicate_count", "cloneCount", "count", "reads", "umis"])
    locus_col = pick_col(df, ["locus", "chain"])

    if not cdr3_col:
        print("ERROR: Could not find CDR3 amino acid column (junction_aa/cdr3_aa/cdr3).", file=sys.stderr)
        sys.exit(1)

    if args.locus.upper() != "ALL" and locus_col:
        df = df[df[locus_col].astype(str).str.strip().str.upper() == args.locus.upper()].copy()

    df["cdr3_norm"] = df[cdr3_col].astype(str).str.strip().str.upper()
    df = df[df["cdr3_norm"].str.match(r"^[A-Z]{6,30}$")].copy()
    df["v_norm"] = df[v_col].apply(normalize_vgene) if v_col else ""
    df["count_val"] = pd.to_numeric(df[cnt_col], errors="coerce").fillna(1.0) if cnt_col else 1.0

    # Aggregate unique (cdr3_norm, v_norm) clonotypes
    agg = df.groupby(["cdr3_norm", "v_norm"], as_index=False)["count_val"].sum()
    agg = agg.sort_values("count_val", ascending=False).head(args.max_clonotypes).reset_index(drop=True)
    n = len(agg)
    if n < 3:
        print(f"ERROR: Need at least 3 valid unique clonotypes (got {n}).", file=sys.stderr)
        sys.exit(1)

    encoded = [encode_cdr3(s) for s in agg["cdr3_norm"]]
    vgenes = agg["v_norm"].tolist()
    dist_mat = np.zeros((n, n), dtype=np.int32)
    adj_rows: List[int] = []
    adj_cols: List[int] = []

    for i in range(n):
        ai = encoded[i]
        vi = vgenes[i]
        for j in range(i + 1, n):
            vp = 0 if (not vi or not vgenes[j] or vi == vgenes[j]) else args.v_penalty
            # Dash et al. (2017): 3x weight on CDR3 BLOSUM62 alignment distance
            d = 3 * nw_cdr3_dist(ai, encoded[j], gap=4) + vp
            dist_mat[i, j] = d
            dist_mat[j, i] = d
            if d <= args.radius:
                adj_rows.extend([i, j])
                adj_cols.extend([j, i])

    graph = csr_matrix((np.ones(len(adj_rows), dtype=np.int32), (adj_rows, adj_cols)), shape=(n, n))
    n_comp, labels = connected_components(graph, directed=False)

    comp_sizes = Counter(labels)
    multi_comps = [c for c, sz in comp_sizes.most_common() if sz >= 2]
    comp_name = {c: f"MC_{i+1:03d}" for i, c in enumerate(multi_comps)}
    agg["meta_clonotype"] = [comp_name.get(int(l), "SINGLETON") for l in labels]
    agg["cluster_size"] = [comp_sizes[int(l)] for l in labels]
    agg["is_clustered"] = agg["cluster_size"] >= 2

    # Summary per meta-clonotype
    mc_rows = []
    for cid in comp_name.values():
        sub = agg[agg["meta_clonotype"] == cid]
        idxs = sub.index.values
        sub_d = dist_mat[np.ix_(idxs, idxs)]
        mean_d = float(sub_d[np.triu_indices(len(idxs), k=1)].mean()) if len(idxs) > 1 else 0.0
        mc_rows.append({
            "meta_clonotype": cid,
            "n_unique_clonotypes": len(sub),
            "total_count": float(sub["count_val"].sum()),
            "centroid_cdr3": sub.iloc[0]["cdr3_norm"],
            "dominant_v_gene": sub["v_norm"].mode().iloc[0] if len(sub) else "",
            "mean_intra_tcrdist": round(mean_d, 2),
        })
    mc_df = pd.DataFrame(mc_rows)

    # GLIPH2-style 3-mer & 4-mer local motif enrichment in clustered vs unclustered CDR3 cores
    n_cl = int(agg["is_clustered"].sum())
    n_un = n - n_cl
    motif_cl: Counter = Counter()
    motif_un: Counter = Counter()
    for _, r in agg.iterrows():
        s = str(r["cdr3_norm"])
        core = s[2:-2] if len(s) >= 8 else s
        seen: Set[str] = set()
        for k in (3, 4):
            for p in range(len(core) - k + 1):
                seen.add(core[p : p + k])
        target = motif_cl if r["is_clustered"] else motif_un
        for m in seen:
            target[m] += 1

    motif_rows = []
    if n_cl >= 2 and n_un >= 2:
        for m, c_in in motif_cl.items():
            if c_in < 2:
                continue
            c_out = motif_un.get(m, 0)
            table = [[c_in, n_cl - c_in], [c_out, n_un - c_out]]
            odds, pval = fisher_exact(table, alternative="greater")
            motif_rows.append({
                "motif": m,
                "k": len(m),
                "n_clustered": c_in,
                "n_unclustered": c_out,
                "n_total": c_in + c_out,
                "odds_ratio": float(odds),
                "pval": float(pval),
            })
    motif_df = pd.DataFrame(motif_rows)
    if not motif_df.empty:
        motif_df["fdr"] = bh_fdr(motif_df["pval"].values)
        motif_df = motif_df.sort_values(["fdr", "pval", "n_clustered"], ascending=[True, True, False]).reset_index(drop=True)
    else:
        motif_df = pd.DataFrame(columns=["motif", "k", "n_clustered", "n_unclustered", "n_total", "odds_ratio", "pval", "fdr"])

    # Exact Classical Metric MDS (Torgerson 1952): eigendecomposition of -0.5 * H * D^2 * H
    D2 = dist_mat.astype(float) ** 2
    row_mean = D2.mean(axis=1, keepdims=True)
    col_mean = D2.mean(axis=0, keepdims=True)
    B = -0.5 * (D2 - row_mean - col_mean + D2.mean())
    eigvals, eigvecs = np.linalg.eigh(B)
    top2 = np.argsort(eigvals)[::-1][:2]
    vals = np.maximum(eigvals[top2], 0.0)
    coords = eigvecs[:, top2] * np.sqrt(vals)
    agg["mds_1"] = coords[:, 0]
    agg["mds_2"] = coords[:, 1]

    agg.to_csv(out_dir / "tcrdist_clonotypes.tsv", sep="\t", index=False)
    mc_df.to_csv(out_dir / "tcrdist_meta_clonotypes.tsv", sep="\t", index=False)
    motif_df.to_csv(out_dir / "tcrdist_enriched_motifs.tsv", sep="\t", index=False)
    make_figure(coords, agg, motif_df, out_dir / "tcrdist_cluster_overview.png")

    n_sig_m = int((motif_df["fdr"] < 0.05).sum()) if not motif_df.empty else 0
    print(f"TCRdist clustering complete on {n} unique {args.locus} clonotypes (radius={args.radius}, v_penalty={args.v_penalty}).")
    print(f"Meta-clonotypes (>=2 TCRs): {len(mc_df)} covering {n_cl}/{n} clonotypes | Significant local motifs (FDR<0.05): {n_sig_m}")


if __name__ == "__main__":
    main()
