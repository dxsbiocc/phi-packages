#!/usr/bin/env python3
"""Multi-Fragment Golden Gate Overhang Fidelity & Gibson Overlap Junction Optimizer.

Methodological references:
  - Potapov V et al. (2018) ACS Synth. Biol. 7(11):2665-2674
    (comprehensive profiling of 4-base overhang ligation fidelity by T4 DNA ligase
     and orthogonal high-fidelity Golden Gate junction set optimization).
  - Pryor JM et al. (2020) PLoS ONE 15(9):e0238592
    (enabling high-order one-pot Golden Gate assemblies via overhang fidelity design).
  - SantaLucia J Jr (1998) Proc. Natl. Acad. Sci. USA 95(4):1460-1465 &
    Owczarzy R et al. (2008) Biochemistry 47(19):5336-5353
    (nearest-neighbor DNA duplex thermodynamics and salt-corrected Tm).
  - Gibson DG et al. (2009) Nat. Methods 6(5):343-345
    (isothermal multi-fragment DNA assembly).
"""

from __future__ import annotations

import argparse
import itertools
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

SCRIPT_DIR = Path(__file__).resolve().parent
PLUGIN_LIB = SCRIPT_DIR.parent.parent.parent / "lib"
if PLUGIN_LIB.exists():
    sys.path.insert(0, str(PLUGIN_LIB))
sys.path.insert(0, str(SCRIPT_DIR))

from _common import (  # noqa: E402
    NN_PARAMS,
    calc_tm_santalucia_owczarzy,
    dimer_dg37,
    emit,
    fail,
    find_restriction_sites,
    gc_fraction,
    hairpin_dg37,
    max_homopolymer,
    parse_list_arg,
    parse_sequences,
    resolve_enzyme,
    revcomp,
    setup_matplotlib,
    write_artifact,
)

# Standard 4-bp overhang pairing biophysical model calibrated to Potapov et al. (2018)
# T4 DNA ligase fidelity patterns:
# - Exact Watson-Crick match: high ligation efficiency (1.0)
# - 1-bp G:T / T:G wobble mismatch at internal or terminal positions: substantial misligation risk
# - 1-bp non-wobble mismatch (especially terminal 3' vs internal): moderate-to-low risk
# - >=2 mismatches: negligible ligation (< 1e-4)
WOBBLE_PAIRS = {("G", "T"), ("T", "G")}
WC_PAIRS = {("A", "T"), ("T", "A"), ("G", "C"), ("C", "G")}


def _oh_duplex_stability(oh: str) -> float:
    """Nearest-neighbor duplex -dG37 (kcal/mol) for a 4-bp overhang."""
    dh = 0.0
    ds = 0.0
    for i in range(len(oh) - 1):
        h_i, s_i = NN_PARAMS.get(oh[i : i + 2], (-8.0, -21.9))
        dh += h_i
        ds += s_i
    return -(dh - 310.15 * (ds / 1000.0))


def overhang_ligation_rate(oh1: str, oh2: str) -> float:
    """Predicted relative T4 DNA ligase ligation rate between 5'->3' overhangs oh1 and oh2.

    oh1 (5'->3') anneals antiparallel to oh2 (3'<-5'), so oh1[i] pairs with oh2[3 - i].
    Exact cognate ligation occurs when oh2 == revcomp(oh1).
    Calibrated to Potapov et al. (2018) ACS Synth. Biol. T4 ligase mismatch profiles.
    """
    if len(oh1) != 4 or len(oh2) != 4:
        return 0.0
    mismatches = 0
    wobbles = 0
    terminal_mm = 0
    for i in range(4):
        b1 = oh1[i]
        b2 = oh2[3 - i]
        if (b1, b2) in WC_PAIRS:
            continue
        mismatches += 1
        if (b1, b2) in WOBBLE_PAIRS:
            wobbles += 1
        if i in (0, 3):
            terminal_mm += 1

    if mismatches == 0:
        # Cognate Watson-Crick ligation; slight efficiency modulation by GC/NN stability
        gc = (oh1.count("G") + oh1.count("C")) / 4.0
        eff = 1.0 if 0.25 <= gc <= 0.75 else 0.85
        return eff
    if mismatches == 1:
        # Potapov et al. (2018): G:T wobble mismatches are the dominant source of misligation
        if wobbles == 1:
            return 0.14 if terminal_mm == 1 else 0.08
        # Non-wobble single mismatch (terminal much more tolerated than internal)
        return 0.025 if terminal_mm == 1 else 0.008
    if mismatches == 2 and wobbles == 2:
        return 0.004
    return 0.0001


def build_candidate_overhangs() -> list[str]:
    """Enumerate non-palindromic, non-homopolymer, balanced-GC (25-75%) 4-bp overhangs."""
    cands: list[str] = []
    seen_canon: set[str] = set()
    for tup in itertools.product("ACGT", repeat=4):
        s = "".join(tup)
        rc = revcomp(s)
        if s == rc:
            continue  # Exclude palindromes (self-ligation!)
        if max_homopolymer(s) >= 3:
            continue  # Exclude AAA/CCC/GGG/TTT runs
        gc = gc_fraction(s)
        if gc < 0.25 or gc > 0.75:
            continue
        canon = min(s, rc)
        if canon not in seen_canon:
            seen_canon.add(canon)
            cands.append(s)
    return sorted(cands)


def evaluate_overhang_set(oh_list: list[str]) -> tuple[float, list[float], np.ndarray]:
    """Compute exact Potapov-style assembly fidelity F = prod_i (L_{i,rc(i)} / sum_j L_{i,j}).

    Considers all 2K overhangs (each overhang and its reverse complement) present in a one-pot reaction.
    Returns (overall_fidelity, per_junction_fidelities, K x K max cross-talk matrix).
    """
    k = len(oh_list)
    # Pool of 2K 5'->3' sticky ends in the tube: [oh_0, rc_0, oh_1, rc_1, ...]
    ends: list[str] = []
    for oh in oh_list:
        ends.append(oh)
        ends.append(revcomp(oh))

    per_j_fid: list[float] = []
    cross_mat = np.zeros((k, k), dtype=float)

    for i in range(k):
        oh_i = ends[2 * i]
        rc_i = ends[2 * i + 1]
        cognate = overhang_ligation_rate(oh_i, rc_i)

        # Total ligation competition for oh_i against all 2K ends in the pot
        tot_a = 0.0
        tot_b = 0.0
        for j in range(k):
            oh_j = ends[2 * j]
            rc_j = ends[2 * j + 1]
            r_ij = overhang_ligation_rate(oh_i, oh_j)
            r_irj = overhang_ligation_rate(oh_i, rc_j)
            r_rij = overhang_ligation_rate(rc_i, oh_j)
            r_rirj = overhang_ligation_rate(rc_i, rc_j)
            tot_a += r_ij + r_irj
            tot_b += r_rij + r_rirj
            if i == j:
                cross_mat[i, j] = cognate
            else:
                cross_mat[i, j] = max(r_ij, r_irj, r_rij, r_rirj)

        fid_a = cognate / max(tot_a, 1e-12)
        fid_b = cognate / max(tot_b, 1e-12)
        per_j_fid.append(min(fid_a, fid_b))

    overall = 1.0
    for f in per_j_fid:
        overall *= f
    return float(overall), per_j_fid, cross_mat


def optimize_goldengate_overhangs(
    n_junctions: int,
    fixed_overhangs: list[str],
    seed: int = 42,
) -> tuple[list[str], float, list[float], np.ndarray]:
    """Multi-start greedy + 2-opt coordinate-ascent optimizer for maximal Golden Gate fidelity."""
    rng = np.random.default_rng(seed)
    pool = build_candidate_overhangs()

    fixed_clean: list[str] = []
    used_canon: set[str] = set()
    for oh in fixed_overhangs:
        s = oh.strip().upper()
        if len(s) != 4 or any(c not in "ACGT" for c in s):
            fail(f"Invalid 4-bp fixed overhang: '{oh}'")
        if s == revcomp(s):
            fail(f"Fixed overhang '{s}' is palindromic and causes self-ligation.")
        canon = min(s, revcomp(s))
        if canon in used_canon:
            fail(f"Duplicate or reverse-complement duplicate fixed overhang: '{s}'")
        used_canon.add(canon)
        fixed_clean.append(s)

    if len(fixed_clean) > n_junctions:
        fail(f"Provided {len(fixed_clean)} fixed overhangs but only {n_junctions} junctions requested.")

    avail = [s for s in pool if min(s, revcomp(s)) not in used_canon]
    n_free = n_junctions - len(fixed_clean)
    if len(avail) < n_free:
        fail(f"Not enough orthogonal non-palindromic 4-bp overhangs ({len(avail)}) for {n_free} free junctions.")

    # Precompute pairwise max cross-ligation matrix across all pool + fixed candidates for fast scoring
    all_ohs = fixed_clean + avail
    m = len(all_ohs)
    pair_risk = np.zeros((m, m), dtype=float)
    for i in range(m):
        oi, ri = all_ohs[i], revcomp(all_ohs[i])
        for j in range(i, m):
            oj, rj = all_ohs[j], revcomp(all_ohs[j])
            if i == j:
                # Self-misligation (oh with oh, or rc with rc)
                r = overhang_ligation_rate(oi, oi) + overhang_ligation_rate(ri, ri)
            else:
                r = (
                    overhang_ligation_rate(oi, oj)
                    + overhang_ligation_rate(oi, rj)
                    + overhang_ligation_rate(ri, oj)
                    + overhang_ligation_rate(ri, rj)
                )
            pair_risk[i, j] = r
            pair_risk[j, i] = r

    n_fix = len(fixed_clean)
    best_set_idx: list[int] | None = None
    best_fid = -1.0

    # 8 randomized greedy starts + local swap refinement
    for start_i in range(8):
        sel = list(range(n_fix))
        remaining = list(range(n_fix, m))
        if start_i > 0:
            rng.shuffle(remaining)

        while len(sel) < n_junctions:
            if not sel:
                pick = remaining[int(rng.integers(0, min(10, len(remaining))))] if start_i > 0 else remaining[0]
            else:
                # Choose candidate minimizing sum of cross-ligation risk with already selected overhangs
                sel_arr = np.array(sel, dtype=int)
                rem_arr = np.array(remaining, dtype=int)
                costs = pair_risk[np.ix_(rem_arr, sel_arr)].sum(axis=1) + 0.5 * pair_risk[rem_arr, rem_arr]
                min_c = float(np.min(costs))
                best_ties = np.where(costs <= min_c + 1e-6)[0]
                pick = int(rem_arr[best_ties[int(rng.integers(0, len(best_ties)))]])
            sel.append(pick)
            remaining.remove(pick)

        # Coordinate-ascent 1-swap polish on free slots
        cur_ohs = [all_ohs[i] for i in sel]
        cur_fid, _, _ = evaluate_overhang_set(cur_ohs)
        for _pass in range(3):
            improved = False
            for pos in range(n_fix, n_junctions):
                other_idx = [sel[p] for p in range(n_junctions) if p != pos]
                if not other_idx:
                    continue
                other_arr = np.array(other_idx, dtype=int)
                cand_arr = np.array([i for i in range(n_fix, m) if i not in sel], dtype=int)
                if len(cand_arr) == 0:
                    break
                # Top 12 lowest-risk candidates for exact fidelity check
                approx_costs = pair_risk[np.ix_(cand_arr, other_arr)].sum(axis=1) + 0.5 * pair_risk[cand_arr, cand_arr]
                top_cands = cand_arr[np.argsort(approx_costs)[:12]]
                for c_idx in top_cands:
                    trial = list(sel)
                    trial[pos] = int(c_idx)
                    tfid, _, _ = evaluate_overhang_set([all_ohs[i] for i in trial])
                    if tfid > cur_fid + 1e-6:
                        sel = trial
                        cur_fid = tfid
                        improved = True
                        break
            if not improved:
                break

        if cur_fid > best_fid:
            best_fid = cur_fid
            best_set_idx = list(sel)

    assert best_set_idx is not None
    final_ohs = [all_ohs[i] for i in best_set_idx]
    fid, per_j, cmat = evaluate_overhang_set(final_ohs)
    return final_ohs, fid, per_j, cmat


def _pair_offtarget_dg37(seq_a: str, seq_b: str) -> float:
    """Minimum off-target heterodimer dG37 across sense/revcomp orientations."""
    return min(
        dimer_dg37(seq_a, seq_b),
        dimer_dg37(seq_a, revcomp(seq_b)),
        dimer_dg37(revcomp(seq_a), seq_b),
    )


def optimize_gibson_junctions(
    records: list[dict[str, Any]],
    circular: bool,
    target_tm: float,
    min_ov: int,
    max_ov: int,
) -> tuple[list[dict[str, Any]], np.ndarray]:
    """Optimize Gibson/HiFi terminal overlap lengths for each junction minimizing |Tm - target|,
    hairpin stability, and cross-junction mispriming (2-pass joint de-confliction)."""
    n = len(records)
    n_junc = n if circular else n - 1
    if n_junc < 1:
        fail("Gibson junction optimization requires at least 2 fragments (or 1 fragment with circular=true).")
    if min_ov < 15 or max_ov < min_ov:
        fail(f"Invalid Gibson overlap range: min_overlap={min_ov}, max_overlap={max_ov}.")

    # Pass 1: score every candidate overlap window [min_ov, max_ov] per junction
    all_cands: list[list[tuple[float, dict[str, Any]]]] = []
    best_juncs: list[dict[str, Any]] = []
    best_base_pen: list[float] = []
    for i in range(n_junc):
        left = records[i]
        right = records[(i + 1) % n]
        l_seq = left["seq"]
        r_seq = right["seq"]
        if len(l_seq) < max_ov or len(r_seq) < max_ov:
            fail(f"Fragment '{left['id']}' or '{right['id']}' is shorter than max_overlap ({max_ov} bp).")

        j_cands: list[tuple[float, dict[str, Any]]] = []
        for ov_len in range(min_ov, max_ov + 1):
            half_l = ov_len // 2
            half_r = ov_len - half_l
            ov_seq = l_seq[-half_l:] + r_seq[:half_r]
            tm_info = calc_tm_santalucia_owczarzy(ov_seq, na_mm=50.0, mg_mm=1.5, primer_nm=250.0)
            tm_c = tm_info["tm_c"]
            gc = gc_fraction(ov_seq)
            hp_dg = hairpin_dg37(ov_seq)
            sd_dg = dimer_dg37(ov_seq, ov_seq)
            hp_run = max_homopolymer(ov_seq)

            pen = (
                abs(tm_c - target_tm) * 1.5
                + max(0.0, abs(gc - 0.50) - 0.15) * 40.0
                + max(0.0, -hp_dg - 2.0) * 2.0
                + max(0.0, -sd_dg - 5.0) * 1.2
                + max(0, hp_run - 4) * 3.0
            )
            cand = {
                "junction_id": f"J{i + 1}",
                "left_fragment": left["id"],
                "right_fragment": right["id"],
                "sequence": ov_seq,
                "length_bp": ov_len,
                "tm_c": tm_c,
                "gc_pct": round(100.0 * gc, 1),
                "hairpin_dg37": hp_dg,
                "self_dimer_dg37": sd_dg,
                "max_homopolymer": hp_run,
                "left_rev_primer_tail": revcomp(r_seq[:half_r]) + revcomp(l_seq[-20:]),
                "right_fwd_primer_tail": l_seq[-half_l:] + r_seq[:20],
            }
            j_cands.append((pen, cand))
        j_cands.sort(key=lambda x: x[0])
        all_cands.append(j_cands)
        best_base_pen.append(j_cands[0][0])
        best_juncs.append(j_cands[0][1])

    # Pass 2: active cross-junction mispriming de-confliction when any off-target dimer dG37 < -7.0
    k = len(best_juncs)
    if k > 1:
        for _pass in range(2):
            changed = False
            for i in range(k):
                cur_seq = best_juncs[i]["sequence"]
                cur_worst = min(
                    _pair_offtarget_dg37(cur_seq, best_juncs[j]["sequence"])
                    for j in range(k) if j != i
                )
                if cur_worst >= -7.0:
                    continue
                cur_total = best_base_pen[i] + max(0.0, -cur_worst - 7.0) * 4.0
                best_alt_pen = cur_total
                best_alt_cand = None
                best_alt_base = best_base_pen[i]
                for base_p, cand in all_cands[i]:
                    if base_p >= best_alt_pen:
                        break
                    w_off = min(
                        _pair_offtarget_dg37(cand["sequence"], best_juncs[j]["sequence"])
                        for j in range(k) if j != i
                    )
                    tot_p = base_p + max(0.0, -w_off - 7.0) * 4.0
                    if tot_p < best_alt_pen - 1e-6:
                        best_alt_pen = tot_p
                        best_alt_cand = cand
                        best_alt_base = base_p
                if best_alt_cand is not None:
                    best_juncs[i] = best_alt_cand
                    best_base_pen[i] = best_alt_base
                    changed = True
            if not changed:
                break

    # Compute final K x K cross-junction dimer dG37 matrix (sense & revcomp)
    cross_mat = np.zeros((k, k), dtype=float)
    for i in range(k):
        si = best_juncs[i]["sequence"]
        for j in range(k):
            sj = best_juncs[j]["sequence"]
            if i == j:
                cross_mat[i, j] = calc_tm_santalucia_owczarzy(si)["dg37"]
            else:
                cross_mat[i, j] = _pair_offtarget_dg37(si, sj)

    for i in range(k):
        off_dgs = [cross_mat[i, j] for j in range(k) if j != i]
        worst_off = min(off_dgs) if off_dgs else 0.0
        best_juncs[i]["worst_offtarget_dg37"] = round(float(worst_off), 2)
        best_juncs[i]["qc_flag"] = (
            "PASS"
            if (abs(best_juncs[i]["tm_c"] - target_tm) <= 3.0 and best_juncs[i]["hairpin_dg37"] >= -3.5 and worst_off >= -7.0)
            else "REVIEW"
        )
    return best_juncs, cross_mat


def make_opt_plot(
    method: str,
    junc_df: pd.DataFrame,
    cross_mat: np.ndarray,
    overall_metric_txt: str,
    out_path: Path,
) -> None:
    plt = setup_matplotlib()
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.1), dpi=300)

    labels = junc_df["junction_id"].tolist()
    k = len(labels)

    if method == "GoldenGate":
        im = ax1.imshow(cross_mat, cmap="YlOrRd", vmin=0.0, vmax=1.0, aspect="auto")
        cbar = fig.colorbar(im, ax=ax1, fraction=0.046, pad=0.04)
        cbar.set_label("Relative Ligation Rate", fontsize=8.5)
        ax1.set_title("A. Overhang Cognate vs Cross-Ligation Matrix", fontsize=10.2, fontweight="bold", loc="left")
        tick_lbls = [f"{r['junction_id']}\n({r['sequence']})" for _, r in junc_df.iterrows()]
        ax1.set_xticks(range(k))
        ax1.set_yticks(range(k))
        ax1.set_xticklabels(tick_lbls, fontsize=7.5, rotation=35, ha="right")
        ax1.set_yticklabels(tick_lbls, fontsize=7.5)
        if k <= 12:
            for i in range(k):
                for j in range(k):
                    v = cross_mat[i, j]
                    if i == j or v >= 0.005:
                        ax1.text(j, i, f"{v:.2f}" if v >= 0.01 else f"{v:.3f}", ha="center", va="center",
                                 fontsize=7.0, color="white" if v > 0.55 else "#0F172A")

        fids = junc_df["junction_fidelity_pct"].to_numpy(dtype=float)
        cols = ["#0F766E" if f >= 95.0 else "#D97706" if f >= 90.0 else "#C0392B" for f in fids]
        ax2.bar(range(k), fids, color=cols, edgecolor="#0F172A", linewidth=0.5, alpha=0.9)
        ax2.axhline(95.0, linestyle="--", color="#64748B", linewidth=0.9, label="95% Target Fidelity")
        ax2.set_xticks(range(k))
        ax2.set_xticklabels([f"{r['junction_id']}\n{r['sequence']}" for _, r in junc_df.iterrows()], fontsize=7.5, rotation=30, ha="right")
        ax2.set_ylim(max(0.0, float(np.min(fids)) - 10.0), 102.0)
        ax2.set_ylabel("Per-Junction Fidelity (%)", fontsize=9.5)
        ax2.set_title(f"B. Golden Gate Fidelity ({overall_metric_txt})", fontsize=10.2, fontweight="bold", loc="left")
        ax2.legend(frameon=False, fontsize=8.0, loc="lower right")
    else:
        # Gibson cross-hybridization dG37 (mask diagonal for off-target contrast)
        off_mat = cross_mat.copy()
        np.fill_diagonal(off_mat, np.nan)
        vmin = float(np.nanmin(off_mat)) if k > 1 else -10.0
        im = ax1.imshow(off_mat, cmap="RdYlBu", vmin=min(vmin, -10.0), vmax=0.0, aspect="auto")
        cbar = fig.colorbar(im, ax=ax1, fraction=0.046, pad=0.04)
        cbar.set_label("Off-Target Dimer dG37 (kcal/mol)", fontsize=8.5)
        ax1.set_title("A. Cross-Junction Mispriming Matrix (dG37)", fontsize=10.2, fontweight="bold", loc="left")
        ax1.set_xticks(range(k))
        ax1.set_yticks(range(k))
        ax1.set_xticklabels(labels, fontsize=8.2)
        ax1.set_yticklabels(labels, fontsize=8.2)
        if k <= 12:
            for i in range(k):
                for j in range(k):
                    if i != j:
                        ax1.text(j, i, f"{off_mat[i, j]:.1f}", ha="center", va="center", fontsize=7.5, color="#0F172A")
                    else:
                        ax1.text(j, i, "Cognate", ha="center", va="center", fontsize=7.0, color="#64748B")

        tms = junc_df["tm_c"].to_numpy(dtype=float)
        cols = ["#1B4F72" if fl == "PASS" else "#D97706" for fl in junc_df["qc_flag"]]
        ax2.bar(range(k), tms, color=cols, edgecolor="#0F172A", linewidth=0.5, alpha=0.9)
        ax2.set_xticks(range(k))
        ax2.set_xticklabels([f"{r['junction_id']}\n({int(r['length_bp'])}bp)" for _, r in junc_df.iterrows()], fontsize=8.0)
        ax2.set_ylabel("Salt-Corrected Overlap Tm (C)", fontsize=9.5)
        ax2.set_title(f"B. Gibson Overlap Tm Uniformity ({overall_metric_txt})", fontsize=10.2, fontweight="bold", loc="left")

    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Multi-fragment Golden Gate overhang fidelity & Gibson overlap junction optimizer."
    )
    parser.add_argument("--output_dir", required=True, help="Output directory.")
    parser.add_argument("--method", default="GoldenGate", choices=["GoldenGate", "Gibson"], help="Assembly method (default GoldenGate).")
    parser.add_argument("--fragments", default=None, help="Multi-record FASTA/GenBank of ordered DNA fragments (required for Gibson; optional for GoldenGate).")
    parser.add_argument("--n_junctions", type=int, default=None, help="Number of Golden Gate junctions to optimize when --fragments is omitted.")
    parser.add_argument("--enzyme", default="BsaI", help="Type IIS enzyme for GoldenGate (default BsaI).")
    parser.add_argument("--fixed_overhangs", nargs="*", default=None, help="Optional fixed 4-bp overhangs (e.g. vector overhangs AATG,GCTT).")
    parser.add_argument("--circular", nargs="?", const="true", default="true", help="Circular construct assembly (default true).")
    parser.add_argument("--target_tm", type=float, default=60.0, help="Target Gibson overlap Tm in C (default 60.0).")
    parser.add_argument("--min_overlap", type=int, default=20, help="Min Gibson overlap length in bp (default 20).")
    parser.add_argument("--max_overlap", type=int, default=40, help="Max Gibson overlap length in bp (default 40).")
    parser.add_argument("--seed", type=int, default=42, help="Random seed (default 42).")
    args = parser.parse_args()

    circular = str(args.circular).strip().lower() in {"true", "1", "yes", "y"}
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    records: list[dict[str, Any]] = []
    if args.fragments:
        records = parse_sequences(args.fragments)

    internal_site_warnings: list[dict[str, Any]] = []

    if args.method == "GoldenGate":
        enz_name, enz_spec = resolve_enzyme(args.enzyme)
        if not enz_spec.get("is_type_iis", False):
            fail(f"GoldenGate requires a Type IIS enzyme (e.g. BsaI, BsmBI, BbsI, PaqCI); got '{enz_name}'.")
        rec_site = enz_spec["site"]
        spacer_len = max(1, enz_spec["top_cut"] - len(rec_site))
        spacer = "A" * spacer_len

        if records:
            n_junc = len(records) if circular else max(1, len(records) - 1)
            # Audit internal Type IIS sites in every fragment (critical real-world Golden Gate failure mode!)
            for rec in records:
                hits = find_restriction_sites(rec["seq"], [enz_name])
                if hits:
                    internal_site_warnings.append({
                        "fragment": rec["id"],
                        "enzyme": enz_name,
                        "n_internal_sites": len(hits),
                        "positions_1based": [h["pos_0"] + 1 for h in hits[:10]],
                    })
        elif args.n_junctions is not None and args.n_junctions >= 2:
            n_junc = int(args.n_junctions)
        else:
            fail("GoldenGate requires either --fragments or --n_junctions >= 2.")

        fixed_ohs = parse_list_arg(args.fixed_overhangs, [])
        ohs, overall_fid, per_j_fid, cross_mat = optimize_goldengate_overhangs(n_junc, fixed_ohs, seed=args.seed)

        rows: list[dict[str, Any]] = []
        for i, oh in enumerate(ohs):
            off_rates = [cross_mat[i, j] for j in range(n_junc) if j != i]
            worst_off = max(off_rates) if off_rates else 0.0
            left_name = records[i]["id"] if records else f"Part_{i + 1}"
            right_name = records[(i + 1) % len(records)]["id"] if records else f"Part_{(i + 1) % n_junc + 1}"
            # Design 5'-clamp + Type IIS site + spacer + overhang primer tails
            fwd_tail = f"GCTA{rec_site}{spacer}{oh}"
            rev_tail = f"GCTA{rec_site}{spacer}{revcomp(oh)}"
            rows.append({
                "junction_id": f"J{i + 1}",
                "left_fragment": left_name,
                "right_fragment": right_name,
                "sequence": oh,
                "revcomp_overhang": revcomp(oh),
                "gc_pct": round(100.0 * gc_fraction(oh), 1),
                "duplex_stability_kcal": round(_oh_duplex_stability(oh), 2),
                "junction_fidelity_pct": round(100.0 * per_j_fid[i], 2),
                "worst_cross_ligation_rate": round(float(worst_off), 4),
                "is_fixed": oh in [x.strip().upper() for x in fixed_ohs],
                "right_fwd_primer_tail": fwd_tail,
                "left_rev_primer_tail": rev_tail,
            })
        junc_df = pd.DataFrame(rows)
        metric_summary = {
            "overall_assembly_fidelity_pct": round(100.0 * overall_fid, 2),
            "min_junction_fidelity_pct": round(100.0 * min(per_j_fid), 2),
            "enzyme": enz_name,
            "n_fragments_with_internal_sites": len(internal_site_warnings),
        }
        plot_txt = f"Overall={100.0 * overall_fid:.1f}%, {enz_name}"
    else:
        if not records:
            fail("Gibson mode requires --fragments (multi-record FASTA/GenBank).")
        j_list, cross_mat = optimize_gibson_junctions(
            records, circular=circular, target_tm=args.target_tm, min_ov=args.min_overlap, max_ov=args.max_overlap
        )
        junc_df = pd.DataFrame(j_list)
        tm_span = float(junc_df["tm_c"].max() - junc_df["tm_c"].min())
        metric_summary = {
            "target_tm_c": args.target_tm,
            "mean_tm_c": round(float(junc_df["tm_c"].mean()), 2),
            "tm_spread_c": round(tm_span, 2),
            "worst_hairpin_dg37": round(float(junc_df["hairpin_dg37"].min()), 2),
            "worst_offtarget_dg37": round(float(junc_df["worst_offtarget_dg37"].min()), 2),
            "n_pass_qc": int((junc_df["qc_flag"] == "PASS").sum()),
        }
        plot_txt = f"Mean Tm={metric_summary['mean_tm_c']:.1f}C, Spread={tm_span:.1f}C"

    junc_path = out_dir / "multifrag_junctions.tsv"
    mat_path = out_dir / "multifrag_compatibility_matrix.tsv"
    fig_path = out_dir / "mc_multifrag_opt.png"

    junc_df.to_csv(junc_path, sep="\t", index=False)
    mat_df = pd.DataFrame(np.round(cross_mat, 4), index=junc_df["junction_id"], columns=junc_df["junction_id"])
    mat_df.insert(0, "junction_id", mat_df.index)
    mat_df.to_csv(mat_path, sep="\t", index=False)

    params_meta = {
        "method": args.method,
        "enzyme": args.enzyme if args.method == "GoldenGate" else None,
        "circular": circular,
        "n_junctions": int(len(junc_df)),
        "target_tm": args.target_tm if args.method == "Gibson" else None,
    }
    write_artifact(junc_path, tool="mc_multifrag_opt", title="Optimized Multi-Fragment Assembly Junctions",
                   skill="cloning-assembly", inputs=[args.fragments], parameters=params_meta, shape=junc_df.shape)
    write_artifact(mat_path, tool="mc_multifrag_opt", title="Junction Compatibility / Cross-Talk Matrix",
                   skill="cloning-assembly", inputs=[args.fragments], parameters=params_meta, shape=mat_df.shape)

    make_opt_plot(args.method, junc_df, cross_mat, plot_txt, fig_path)
    write_artifact(fig_path, tool="mc_multifrag_opt", title="Multi-Fragment Assembly Fidelity & Compatibility Diagnostics",
                   skill="cloning-assembly", inputs=[args.fragments], parameters=params_meta)

    emit({
        "status": "ok",
        "tool": "mc_multifrag_opt",
        "method": args.method,
        "n_junctions": int(len(junc_df)),
        "summary_metrics": metric_summary,
        "internal_site_warnings": internal_site_warnings,
        "junctions": junc_df.to_dict(orient="records"),
        "outputs": {
            "junctions_table": str(junc_path),
            "compatibility_matrix": str(mat_path),
            "figure": str(fig_path),
        },
    })


if __name__ == "__main__":
    main()
