#!/usr/bin/env python3
"""
AIRR-seq B-Cell Receptor (BCR) Somatic Hypermutation (SHM), Isotype
Class-Switch Recombination (CSR), and Clonal Lineage Tree Analysis.

Implements standard Immcantation / AIRR Community Rearrangement metrics:
  1. Nucleotide SHM frequency & Replacement/Silent (R/S) mutation ratio
     from sequence_alignment vs germline_alignment (or 1 - v_identity fallback).
  2. Automatic clonal clustering (Change-O style V+J+junction length + normalized
     Hamming distance) if clone_id is absent.
  3. Isotype class-switch profiling (IGHM/IGHD vs IGHG1-4/IGHA1-2/IGHE),
     Kruskal-Wallis SHM comparison across isotypes, and intra-clonal CSR detection.
  4. Exact germline-rooted Minimum Spanning Tree (MST) clonal lineage
     reconstruction via scipy.sparse.csgraph.minimum_spanning_tree.
"""

from __future__ import annotations

import argparse
import re
import sys
from collections import Counter, defaultdict, deque
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import minimum_spanning_tree
from scipy.stats import kruskal


CODON_TABLE: Dict[str, str] = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

ISOTYPE_ORDER = [
    "IGHM", "IGHD", "IGHG3", "IGHG1", "IGHA1", "IGHG2", "IGHG4", "IGHE", "IGHA2",
    "IGHG", "IGHA", "IGKC", "IGLC", "UNKNOWN",
]
UNSWITCHED_ISOTYPES = {"IGHM", "IGHD"}
SWITCHED_ISOTYPES = {
    "IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHG",
    "IGHA1", "IGHA2", "IGHA", "IGHE",
}


def pick_col(df: pd.DataFrame, candidates: List[str]) -> Optional[str]:
    lower_map = {c.lower().strip(): c for c in df.columns}
    for cand in candidates:
        if cand.lower() in lower_map:
            return lower_map[cand.lower()]
    return None


def normalize_gene(call: object) -> str:
    if pd.isna(call):
        return ""
    s = str(call).strip().split(",")[0].split("*")[0]
    return s.upper()


def normalize_isotype(raw: object) -> str:
    if pd.isna(raw):
        return "UNKNOWN"
    s = str(raw).strip().upper().split(",")[0].split("*")[0]
    if not s or s in {"NONE", "NA", "NAN", "."}:
        return "UNKNOWN"
    # Map common aliases (IgM, IgG1, IGHG1, etc.)
    s = s.replace("-", "").replace("_", "")
    alias_map = {
        "IGM": "IGHM", "IGHM": "IGHM",
        "IGD": "IGHD", "IGHD": "IGHD",
        "IGG1": "IGHG1", "IGHG1": "IGHG1",
        "IGG2": "IGHG2", "IGHG2": "IGHG2", "IGHG2A": "IGHG2", "IGHG2B": "IGHG2", "IGHG2C": "IGHG2",
        "IGG3": "IGHG3", "IGHG3": "IGHG3",
        "IGG4": "IGHG4", "IGHG4": "IGHG4",
        "IGG": "IGHG", "IGHG": "IGHG",
        "IGA1": "IGHA1", "IGHA1": "IGHA1",
        "IGA2": "IGHA2", "IGHA2": "IGHA2",
        "IGA": "IGHA", "IGHA": "IGHA",
        "IGE": "IGHE", "IGHE": "IGHE",
        "IGK": "IGKC", "IGKC": "IGKC",
        "IGL": "IGLC", "IGLC": "IGLC",
    }
    if s in alias_map:
        return alias_map[s]
    for prefix in ("IGHG1", "IGHG2", "IGHG3", "IGHG4", "IGHA1", "IGHA2", "IGHM", "IGHD", "IGHE", "IGHG", "IGHA", "IGKC", "IGLC"):
        if s.startswith(prefix):
            return prefix
    return s


def compute_alignment_shm(seq_aln: str, germ_aln: str) -> Tuple[int, int, float, int, int]:
    """Compute exact nucleotide mutations, aligned length, SHM freq, R and S counts."""
    s1 = str(seq_aln).upper().replace(".", "-")
    s2 = str(germ_aln).upper().replace(".", "-")
    L = min(len(s1), len(s2))
    if L == 0:
        return 0, 0, np.nan, 0, 0

    valid = {"A", "C", "G", "T"}
    mut_count = 0
    aligned_len = 0
    for i in range(L):
        a, b = s1[i], s2[i]
        if a in valid and b in valid:
            aligned_len += 1
            if a != b:
                mut_count += 1

    # In-frame codon R/S calculation on ungapped/valid codons
    r_count = 0
    s_count = 0
    n_codons = L // 3
    for c in range(n_codons):
        c1 = s1[3 * c : 3 * c + 3]
        c2 = s2[3 * c : 3 * c + 3]
        if c1 == c2:
            continue
        if all(ch in valid for ch in c1) and all(ch in valid for ch in c2):
            aa1 = CODON_TABLE.get(c1)
            aa2 = CODON_TABLE.get(c2)
            if aa1 and aa2:
                # Count nucleotide diffs in this codon
                n_diff = sum(1 for x, y in zip(c1, c2) if x != y)
                if aa1 != aa2:
                    r_count += n_diff
                else:
                    s_count += n_diff

    shm_freq = (mut_count / aligned_len) if aligned_len > 0 else np.nan
    return mut_count, aligned_len, shm_freq, r_count, s_count


def hamming_dna(s1: str, s2: str) -> Tuple[int, int]:
    """Hamming distance ignoring gaps/ambiguous N bases. Returns (mismatches, compared_len)."""
    valid = {"A", "C", "G", "T"}
    L = min(len(s1), len(s2))
    mm = 0
    comp = 0
    for i in range(L):
        a, b = s1[i], s2[i]
        if a in valid and b in valid:
            comp += 1
            if a != b:
                mm += 1
    return mm, comp


def assign_clones_changeo(
    df: pd.DataFrame,
    v_col: Optional[str],
    j_col: Optional[str],
    junc_col: Optional[str],
    threshold: float,
) -> List[str]:
    """Change-O style single-linkage clonal clustering by V gene + J gene + junction length + Hamming distance."""
    n = len(df)
    if not (v_col and j_col and junc_col):
        return [f"CLONE_{i+1}" for i in range(n)]

    groups: Dict[Tuple[str, str, int], List[int]] = defaultdict(list)
    juncs: List[str] = []
    for idx, row in df.iterrows():
        v = normalize_gene(row[v_col])
        j = normalize_gene(row[j_col])
        jc = re.sub(r"[^ACGTN]", "", str(row[junc_col]).upper()) if pd.notna(row[junc_col]) else ""
        juncs.append(jc)
        groups[(v, j, len(jc))].append(idx)

    clone_labels = [""] * n
    next_clone = 1

    # Union-Find within each (V, J, junction_len) bucket
    for key, idxs in groups.items():
        if not key[0] or not key[1] or key[2] == 0 or len(idxs) == 1:
            for i in idxs:
                clone_labels[i] = f"CLONE_{next_clone}"
                next_clone += 1
            continue

        m = len(idxs)
        parent = list(range(m))

        def find(x: int) -> int:
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x

        def union(a: int, b: int) -> None:
            ra, rb = find(a), find(b)
            if ra != rb:
                parent[rb] = ra

        for a in range(m):
            sa = juncs[idxs[a]]
            for b in range(a + 1, m):
                sb = juncs[idxs[b]]
                mm, comp = hamming_dna(sa, sb)
                if comp > 0 and (mm / comp) <= threshold:
                    union(a, b)

        comp_map: Dict[int, str] = {}
        for a in range(m):
            r = find(a)
            if r not in comp_map:
                comp_map[r] = f"CLONE_{next_clone}"
                next_clone += 1
            clone_labels[idxs[a]] = comp_map[r]

    return clone_labels


def build_clone_mst(
    clone_id: str,
    sub: pd.DataFrame,
    seq_col: str,
    germ_col: Optional[str],
    id_col: str,
) -> Tuple[List[Dict[str, object]], int, int, str]:
    """
    Build exact germline-rooted Minimum Spanning Tree for a B-cell clone.
    Returns (edge_records, total_mutations, max_depth, founder_isotype).
    """
    # Deduplicate identical sequences within clone while preserving representative ID & dominant isotype
    seq_groups: Dict[str, List[int]] = defaultdict(list)
    for pos, (_, row) in enumerate(sub.iterrows()):
        seq = str(row[seq_col]).upper().replace(".", "-")
        if seq and seq != "NAN":
            seq_groups[seq].append(pos)

    if len(seq_groups) < 2:
        return [], 0, 0, str(sub["isotype"].mode().iloc[0]) if len(sub) else "UNKNOWN"

    nodes: List[Dict[str, object]] = []
    # Check if germline sequence is available
    has_germline = False
    if germ_col and germ_col in sub.columns:
        germ_vals = [str(v).upper().replace(".", "-") for v in sub[germ_col].dropna().tolist() if str(v).strip()]
        if germ_vals:
            germ_seq = Counter(germ_vals).most_common(1)[0][0]
            nodes.append({
                "node_id": f"{clone_id}::GERMLINE",
                "seq": germ_seq,
                "isotype": "GERMLINE",
                "multiplicity": 0,
                "shm_freq": 0.0,
            })
            has_germline = True

    for seq, positions in seq_groups.items():
        rows = sub.iloc[positions]
        rep_id = str(rows[id_col].iloc[0])
        dom_iso = str(rows["isotype"].mode().iloc[0])
        mean_shm = float(np.nanmean(rows["shm_freq"].values)) if rows["shm_freq"].notna().any() else np.nan
        nodes.append({
            "node_id": rep_id,
            "seq": seq,
            "isotype": dom_iso,
            "multiplicity": len(positions),
            "shm_freq": mean_shm,
        })

    n_nodes = len(nodes)
    dist_mat = np.zeros((n_nodes, n_nodes), dtype=float)
    for i in range(n_nodes):
        si = str(nodes[i]["seq"])
        for j in range(i + 1, n_nodes):
            sj = str(nodes[j]["seq"])
            mm, comp = hamming_dna(si, sj)
            # Small epsilon so 0-distance edges (e.g. unmutated sequence == germline) are still represented in sparse graph
            w = float(mm) + 1e-6 if comp > 0 else 1e6
            dist_mat[i, j] = w
            dist_mat[j, i] = w

    mst = minimum_spanning_tree(csr_matrix(dist_mat))
    coo = mst.tocoo()

    adj: Dict[int, List[Tuple[int, int]]] = defaultdict(list)
    for u, v, w in zip(coo.row, coo.col, coo.data):
        muts = int(round(w - 1e-6)) if w < 1e5 else 0
        adj[int(u)].append((int(v), muts))
        adj[int(v)].append((int(u), muts))

    # Choose root: germline node (0) if present, else node with lowest SHM
    if has_germline:
        root = 0
    else:
        shm_vals = [float(nd["shm_freq"]) if np.isfinite(nd["shm_freq"]) else 1e9 for nd in nodes]
        root = int(np.argmin(shm_vals))

    # BFS from root to orient edges parent -> child and compute tree depth
    visited = {root}
    depth = {root: 0}
    queue = deque([root])
    edges: List[Dict[str, object]] = []
    total_muts = 0
    founder_isotype = "UNKNOWN"

    while queue:
        u = queue.popleft()
        for v, muts in sorted(adj[u], key=lambda x: x[1]):
            if v in visited:
                continue
            visited.add(v)
            depth[v] = depth[u] + 1
            total_muts += muts
            p_iso = str(nodes[u]["isotype"])
            c_iso = str(nodes[v]["isotype"])
            if u == root and founder_isotype == "UNKNOWN" and c_iso != "GERMLINE":
                founder_isotype = c_iso
            csr_event = (
                p_iso not in {"GERMLINE", "UNKNOWN"}
                and c_iso not in {"GERMLINE", "UNKNOWN"}
                and p_iso != c_iso
            )
            edges.append({
                "clone_id": clone_id,
                "parent_node": nodes[u]["node_id"],
                "child_node": nodes[v]["node_id"],
                "hamming_mutations": muts,
                "parent_isotype": p_iso,
                "child_isotype": c_iso,
                "child_multiplicity": nodes[v]["multiplicity"],
                "child_depth": depth[v],
                "isotype_switch_event": csr_event,
            })
            queue.append(v)

    if founder_isotype == "UNKNOWN":
        founder_isotype = str(nodes[root]["isotype"])

    max_depth = max(depth.values()) if depth else 0
    return edges, total_muts, max_depth, founder_isotype


def classify_shm_tier(freq: float) -> str:
    if not np.isfinite(freq):
        return "NA"
    if freq < 0.01:
        return "UNMUTATED(<1%)"
    if freq < 0.02:
        return "LOW_SHM(1-2%)"
    if freq < 0.05:
        return "MODERATE_SHM(2-5%)"
    return "HIGH_SHM(>=5%)"


def make_figure(
    df: pd.DataFrame,
    clone_df: pd.DataFrame,
    kw_p: float,
    out_png: Path,
) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.2), dpi=180)
    plt.rcParams.update({"font.size": 9.5})

    # Panel A: SHM frequency (%) by isotype
    ax0 = axes[0]
    valid_shm = df[df["shm_freq"].notna()].copy()
    valid_shm["shm_pct"] = valid_shm["shm_freq"] * 100.0
    iso_counts = valid_shm["isotype"].value_counts()
    present_isos = [iso for iso in ISOTYPE_ORDER if iso in iso_counts.index and iso_counts[iso] >= 1]
    if not present_isos:
        present_isos = list(iso_counts.index[:8])

    data_groups = [valid_shm.loc[valid_shm["isotype"] == iso, "shm_pct"].values for iso in present_isos]
    if data_groups:
        bp = ax0.boxplot(
            data_groups,
            positions=np.arange(len(present_isos)),
            widths=0.52,
            patch_artist=True,
            showfliers=False,
            medianprops={"color": "#1E293B", "linewidth": 1.6},
            boxprops={"linewidth": 1.0, "color": "#475569"},
            whiskerprops={"color": "#475569"},
            capprops={"color": "#475569"},
        )
        palette = []
        for iso in present_isos:
            if iso in UNSWITCHED_ISOTYPES:
                palette.append("#93C5FD")
            elif iso.startswith("IGHG"):
                palette.append("#FCA5A5")
            elif iso.startswith("IGHA"):
                palette.append("#FCD34D")
            elif iso == "IGHE":
                palette.append("#C4B5FD")
            else:
                palette.append("#CBD5E1")
        for patch, color in zip(bp["boxes"], palette):
            patch.set_facecolor(color)
            patch.set_alpha(0.75)

        rng = np.random.default_rng(42)
        for idx, vals in enumerate(data_groups):
            if len(vals) > 0:
                sample_vals = vals if len(vals) <= 150 else rng.choice(vals, 150, replace=False)
                jitter = rng.normal(0, 0.08, size=len(sample_vals))
                ax0.scatter(idx + jitter, sample_vals, s=12, alpha=0.55, color="#334155", edgecolors="none")

        ax0.axhline(2.0, color="#DC2626", linestyle="--", linewidth=1.1, label="2% SHM clinical threshold")
        ax0.set_xticks(np.arange(len(present_isos)))
        ax0.set_xticklabels([f"{iso}\n(n={iso_counts[iso]})" for iso in present_isos], fontsize=8.5)
        ax0.set_ylabel("Somatic Hypermutation Frequency (%)")
        p_txt = f"Kruskal-Wallis p = {kw_p:.2e}" if np.isfinite(kw_p) else "Kruskal-Wallis: N/A"
        ax0.set_title(f"A. BCR SHM Across Isotypes ({p_txt})", fontweight="bold")
        ax0.legend(frameon=False, fontsize=8.5, loc="upper left")
    else:
        ax0.text(0.5, 0.5, "No SHM values available", ha="center", va="center", transform=ax0.transAxes)
        ax0.set_title("A. BCR SHM Across Isotypes", fontweight="bold")
    ax0.spines["top"].set_visible(False)
    ax0.spines["right"].set_visible(False)

    # Panel B: Expanded Clonal Lineages (Mean SHM vs Tree Mutations, colored by CSR status)
    ax1 = axes[1]
    if len(clone_df) > 0:
        plot_df = clone_df.copy()
        plot_df["mean_shm_pct"] = plot_df["mean_shm_freq"] * 100.0
        switched = plot_df[plot_df["has_csr_switch"] == True]
        unswitched = plot_df[plot_df["has_csr_switch"] == False]

        if len(unswitched) > 0:
            ax1.scatter(
                unswitched["mean_shm_pct"],
                unswitched["tree_total_mutations"],
                s=np.clip(unswitched["n_seqs"] * 22, 35, 360),
                color="#60A5FA",
                alpha=0.75,
                edgecolors="#1E3A8A",
                linewidth=0.8,
                label="Single-isotype clone",
            )
        if len(switched) > 0:
            ax1.scatter(
                switched["mean_shm_pct"],
                switched["tree_total_mutations"],
                s=np.clip(switched["n_seqs"] * 22, 35, 360),
                color="#F87171",
                alpha=0.82,
                edgecolors="#7F1D1D",
                linewidth=0.9,
                label="Intra-clonal CSR switch",
            )

        # Annotate top 6 clones by size
        for _, r in plot_df.sort_values("n_seqs", ascending=False).head(6).iterrows():
            if np.isfinite(r["mean_shm_pct"]):
                ax1.annotate(
                    f"{r['clone_id']} (n={int(r['n_seqs'])})",
                    (r["mean_shm_pct"], r["tree_total_mutations"]),
                    textcoords="offset points",
                    xytext=(5, 4),
                    fontsize=7.8,
                    color="#1E293B",
                )

        ax1.set_xlabel("Clone Mean SHM Frequency (%)")
        ax1.set_ylabel("MST Lineage Total Mutations")
        ax1.set_title("B. Expanded B-Cell Clonal Lineages (Size = Bubble Area)", fontweight="bold")
        ax1.legend(frameon=False, fontsize=8.5, loc="upper left")
    else:
        ax1.text(0.5, 0.5, "No expanded clones met min_clone_size", ha="center", va="center", transform=ax1.transAxes)
        ax1.set_title("B. Expanded B-Cell Clonal Lineages", fontweight="bold")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    plt.tight_layout()
    fig.savefig(out_png, dpi=180, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="AIRR-seq BCR Somatic Hypermutation (SHM), Isotype Class-Switch, and MST Clonal Lineage Analysis."
    )
    parser.add_argument("--rearrangements", required=True, help="AIRR-seq BCR rearrangements TSV/CSV (Change-O, IgBLAST, MiXCR, or 10x VDJ).")
    parser.add_argument("--output_dir", required=True, help="Output directory for SHM, isotype, lineage tables and figure.")
    parser.add_argument("--locus", default="IGH", help="Target BCR locus to analyze (default: IGH; pass ALL to keep IGH/IGK/IGL).")
    parser.add_argument("--min_clone_size", type=int, default=3, help="Minimum sequences per clone for MST lineage reconstruction (default: 3).")
    parser.add_argument("--clone_threshold", type=float, default=0.15, help="Normalized junction Hamming distance threshold if clone_id is absent (default: 0.15).")
    parser.add_argument("--include_nonproductive", action="store_true", help="Include non-productive rearrangements (default: productive only).")
    args = parser.parse_args()

    in_path = Path(args.rearrangements)
    if not in_path.exists():
        print(f"ERROR: Input file not found: {in_path}", file=sys.stderr)
        sys.exit(1)

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    sep = "\t" if in_path.suffix.lower() in {".tsv", ".txt", ".tab"} or ".tsv" in in_path.name.lower() else ","
    df = pd.read_csv(in_path, sep=sep, low_memory=False)
    if df.empty:
        print("ERROR: Input rearrangements table is empty.", file=sys.stderr)
        sys.exit(1)

    # Identify AIRR / 10x columns
    id_col = pick_col(df, ["sequence_id", "contig_id", "cloneId", "id"])
    if not id_col:
        df["sequence_id"] = [f"SEQ_{i+1}" for i in range(len(df))]
        id_col = "sequence_id"

    sample_col = pick_col(df, ["sample_id", "sample", "repertoire_id", "subject_id"])
    if not sample_col:
        df["sample_id"] = "SAMPLE_1"
        sample_col = "sample_id"

    locus_col = pick_col(df, ["locus", "chain"])
    v_col = pick_col(df, ["v_call", "v_gene", "allVHitsWithScore"])
    j_col = pick_col(df, ["j_call", "j_gene", "allJHitsWithScore"])
    c_col = pick_col(df, ["c_call", "c_gene", "isotype", "allCHitsWithScore"])
    prod_col = pick_col(df, ["productive", "is_productive"])
    clone_col = pick_col(df, ["clone_id", "clonotype_id", "raw_clonotype_id"])
    seq_aln_col = pick_col(df, ["sequence_alignment", "v_sequence_alignment"])
    germ_aln_col = pick_col(df, ["germline_alignment_d_mask", "germline_alignment", "v_germline_alignment"])
    v_ident_col = pick_col(df, ["v_identity", "v_germline_identity", "identity"])
    junc_col = pick_col(df, ["junction", "cdr3_nt", "nSeqCDR3"])
    seq_fallback_col = seq_aln_col or junc_col or pick_col(df, ["sequence", "sequence_vdj"])

    # Filter productive
    n_raw = len(df)
    if prod_col and not args.include_nonproductive:
        prod_mask = df[prod_col].astype(str).str.strip().str.upper().isin({"T", "TRUE", "1", "YES"})
        df = df[prod_mask].copy()

    # Filter locus
    if args.locus.upper() != "ALL":
        target_locus = args.locus.upper()
        if locus_col:
            df = df[df[locus_col].astype(str).str.strip().str.upper() == target_locus].copy()
        elif v_col:
            df = df[df[v_col].astype(str).str.strip().str.upper().str.startswith(target_locus)].copy()

    df = df.reset_index(drop=True)
    if df.empty:
        print(f"ERROR: No rearrangements remaining after productive/locus ({args.locus}) filtering (input rows: {n_raw}).", file=sys.stderr)
        sys.exit(1)

    # Normalize isotype
    if c_col:
        df["isotype"] = df[c_col].apply(normalize_isotype)
    else:
        df["isotype"] = "UNKNOWN"

    # Compute SHM
    shm_counts: List[float] = []
    aligned_lens: List[float] = []
    shm_freqs: List[float] = []
    r_counts: List[float] = []
    s_counts: List[float] = []
    shm_method = "none"

    if seq_aln_col and germ_aln_col:
        shm_method = "alignment_exact"
        for _, row in df.iterrows():
            sa = row[seq_aln_col]
            ga = row[germ_aln_col]
            if pd.notna(sa) and pd.notna(ga):
                mc, al, sf, rc, sc = compute_alignment_shm(str(sa), str(ga))
                shm_counts.append(mc)
                aligned_lens.append(al)
                shm_freqs.append(sf)
                r_counts.append(rc)
                s_counts.append(sc)
            else:
                shm_counts.append(np.nan)
                aligned_lens.append(np.nan)
                shm_freqs.append(np.nan)
                r_counts.append(np.nan)
                s_counts.append(np.nan)
    elif v_ident_col:
        shm_method = "v_identity"
        vals = pd.to_numeric(df[v_ident_col], errors="coerce")
        scale = 100.0 if vals.dropna().max() > 1.05 else 1.0
        for v in vals:
            if pd.notna(v):
                sf = max(0.0, 1.0 - float(v) / scale)
                shm_freqs.append(sf)
            else:
                shm_freqs.append(np.nan)
            shm_counts.append(np.nan)
            aligned_lens.append(np.nan)
            r_counts.append(np.nan)
            s_counts.append(np.nan)
    else:
        shm_counts = [np.nan] * len(df)
        aligned_lens = [np.nan] * len(df)
        shm_freqs = [np.nan] * len(df)
        r_counts = [np.nan] * len(df)
        s_counts = [np.nan] * len(df)

    df["shm_count"] = shm_counts
    df["aligned_nt_len"] = aligned_lens
    df["shm_freq"] = shm_freqs
    df["r_mutations"] = r_counts
    df["s_mutations"] = s_counts
    df["shm_tier"] = [classify_shm_tier(x) for x in shm_freqs]

    # Clone assignment
    if clone_col and df[clone_col].notna().any():
        df["clone_id_norm"] = df[clone_col].astype(str).str.strip()
        clone_source = "input_clone_id"
    else:
        df["clone_id_norm"] = assign_clones_changeo(df, v_col, j_col, junc_col, args.clone_threshold)
        clone_source = f"changeo_hamming_{args.clone_threshold}"

    # Per-sequence SHM output
    seq_out_cols = [id_col, sample_col, "clone_id_norm", "isotype", "shm_count", "aligned_nt_len", "shm_freq", "r_mutations", "s_mutations", "shm_tier"]
    if v_col:
        seq_out_cols.insert(3, v_col)
    if j_col:
        seq_out_cols.insert(4, j_col)
    seq_out = df[seq_out_cols].rename(columns={"clone_id_norm": "clone_id"})
    seq_out.to_csv(out_dir / "bcr_shm_per_sequence.tsv", sep="\t", index=False)

    # Isotype summary per sample
    iso_rows: List[Dict[str, object]] = []
    for sample, sdf in df.groupby(sample_col):
        total = len(sdf)
        for iso, idf in sdf.groupby("isotype"):
            valid_f = idf["shm_freq"].dropna()
            r_sum = float(np.nansum(idf["r_mutations"].values)) if idf["r_mutations"].notna().any() else np.nan
            s_sum = float(np.nansum(idf["s_mutations"].values)) if idf["s_mutations"].notna().any() else np.nan
            rs_ratio = (r_sum / s_sum) if (np.isfinite(r_sum) and np.isfinite(s_sum) and s_sum > 0) else np.nan
            iso_rows.append({
                "sample_id": sample,
                "isotype": iso,
                "n_seqs": len(idf),
                "fraction": len(idf) / total,
                "mean_shm_freq": float(valid_f.mean()) if len(valid_f) else np.nan,
                "median_shm_freq": float(valid_f.median()) if len(valid_f) else np.nan,
                "pct_mutated_ge2pct": float((valid_f >= 0.02).mean() * 100.0) if len(valid_f) else np.nan,
                "rs_ratio": rs_ratio,
                "is_class_switched": iso in SWITCHED_ISOTYPES,
            })
    iso_df = pd.DataFrame(iso_rows)
    iso_df.to_csv(out_dir / "bcr_isotype_summary.tsv", sep="\t", index=False)

    # Kruskal-Wallis test across isotypes
    kw_groups = [
        grp["shm_freq"].dropna().values
        for _, grp in df.groupby("isotype")
        if grp["shm_freq"].notna().sum() >= 2
    ]
    if len(kw_groups) >= 2:
        try:
            _, kw_p = kruskal(*kw_groups)
            kw_p = float(kw_p)
        except ValueError:
            kw_p = np.nan
    else:
        kw_p = np.nan

    # Clonal lineage MST reconstruction
    all_edges: List[Dict[str, object]] = []
    clone_rows: List[Dict[str, object]] = []
    for cid, csub in df.groupby("clone_id_norm"):
        if len(csub) < args.min_clone_size:
            continue
        valid_f = csub["shm_freq"].dropna()
        r_sum = float(np.nansum(csub["r_mutations"].values)) if csub["r_mutations"].notna().any() else np.nan
        s_sum = float(np.nansum(csub["s_mutations"].values)) if csub["s_mutations"].notna().any() else np.nan
        rs_ratio = (r_sum / s_sum) if (np.isfinite(r_sum) and np.isfinite(s_sum) and s_sum > 0) else np.nan

        isos = sorted({x for x in csub["isotype"].unique() if x != "UNKNOWN"})
        heavy_isos = [x for x in isos if x.startswith("IGH")]
        has_csr = len(heavy_isos) >= 2

        if seq_fallback_col:
            edges, total_muts, max_depth, founder_iso = build_clone_mst(
                str(cid), csub, seq_fallback_col, germ_aln_col, id_col
            )
            all_edges.extend(edges)
            n_unique = csub[seq_fallback_col].dropna().nunique()
        else:
            total_muts, max_depth, founder_iso, n_unique = 0, 0, (isos[0] if isos else "UNKNOWN"), len(csub)

        clone_rows.append({
            "clone_id": cid,
            "n_seqs": len(csub),
            "n_unique_seqs": int(n_unique),
            "mean_shm_freq": float(valid_f.mean()) if len(valid_f) else np.nan,
            "max_shm_freq": float(valid_f.max()) if len(valid_f) else np.nan,
            "rs_ratio": rs_ratio,
            "isotypes": ",".join(isos) if isos else "UNKNOWN",
            "n_isotypes": len(isos),
            "has_csr_switch": has_csr,
            "tree_total_mutations": total_muts,
            "max_tree_depth": max_depth,
            "founder_isotype": founder_iso,
        })

    clone_df = pd.DataFrame(clone_rows)
    if not clone_df.empty:
        clone_df = clone_df.sort_values(["n_seqs", "tree_total_mutations"], ascending=[False, False])
    clone_df.to_csv(out_dir / "bcr_clone_lineage_summary.tsv", sep="\t", index=False)

    edge_df = pd.DataFrame(
        all_edges,
        columns=[
            "clone_id", "parent_node", "child_node", "hamming_mutations",
            "parent_isotype", "child_isotype", "child_multiplicity",
            "child_depth", "isotype_switch_event",
        ],
    )
    edge_df.to_csv(out_dir / "bcr_lineage_edges.tsv", sep="\t", index=False)

    # Global CSR rate
    n_switched = int(df["isotype"].isin(SWITCHED_ISOTYPES).sum())
    n_unswitched = int(df["isotype"].isin(UNSWITCHED_ISOTYPES).sum())
    csr_rate = (n_switched / (n_switched + n_unswitched)) if (n_switched + n_unswitched) > 0 else np.nan

    make_figure(df, clone_df, kw_p, out_dir / "bcr_shm_lineage_overview.png")

    print(f"Analyzed {len(df)} productive {args.locus} rearrangements ({n_raw} input rows).")
    print(f"SHM method: {shm_method} | Clone assignment: {clone_source}")
    if df["shm_freq"].notna().any():
        print(f"Median SHM: {df['shm_freq'].median()*100:.2f}% | Mean SHM: {df['shm_freq'].mean()*100:.2f}%")
    if np.isfinite(csr_rate):
        print(f"Class-switched fraction (IgG/IgA/IgE vs IgM/IgD): {csr_rate*100:.1f}% ({n_switched}/{n_switched+n_unswitched})")
    print(f"Expanded clones (>= {args.min_clone_size} seqs): {len(clone_df)} | MST lineage edges: {len(edge_df)}")
    if not clone_df.empty:
        n_csr_clones = int(clone_df["has_csr_switch"].sum())
        print(f"Clones with intra-clonal isotype switching: {n_csr_clones}/{len(clone_df)}")


if __name__ == "__main__":
    main()
