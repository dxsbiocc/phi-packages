#!/usr/bin/env python3
"""chem_scaffold_mmp: Bemis-Murcko Scaffold Decomposition, Taylor-Butina Clustering & Hussain-Rea MMPA.

Built directly on official RDKit C++ algorithms (zero approximations):
- `rdkit.Chem.Scaffolds.MurckoScaffold`: exact Bemis-Murcko core & carbon-skeleton generic scaffolds.
- `rdkit.ML.Cluster.Butina`: exact Taylor-Butina ECFP4 Tanimoto series clustering.
- `rdkit.Chem.rdMMPA.FragmentMol`: exact Hussain & Rea (J. Chem. Inf. Model. 2010) Matched Molecular
  Pair Analysis (MMP), grouping single-cut R-group transformations (`R1 >> R2`) sharing an identical
  core context and summarizing mean/median delta-potency, delta-cLogP, and delta-TPSA.

Outputs `scaffold_clusters.tsv`, `mmp_pairs.tsv`, `mmp_transformations.tsv`, and `scaffold_mmp_overview.png`.
"""
from __future__ import annotations

import argparse
import sys
from collections import defaultdict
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
    HAS_RDKIT,
    emit,
    fail,
    read_compounds,
    setup_matplotlib,
    write_artifact,
    write_fallback_png,
    write_tsv,
)


def _normalize_potency(raw: float, scale: str) -> float:
    if not np.isfinite(raw):
        return np.nan
    if scale == "pIC50":
        return float(raw)
    if raw <= 0:
        return np.nan
    if scale == "nM":
        return float(9.0 - np.log10(raw))
    if scale == "uM":
        return float(6.0 - np.log10(raw))
    return float(raw)


def _plot_overview(scaf_df: pd.DataFrame, trans_df: pd.DataFrame, out_png: Path) -> None:
    plt = setup_matplotlib()
    if plt is None:
        write_fallback_png(out_png)
        return
    fig, axes = plt.subplots(1, 2, figsize=(11.2, 4.5), dpi=240)

    # Panel A: Top Bemis-Murcko scaffolds by compound count
    top_scaf = scaf_df["murcko_scaffold"].value_counts().head(10)
    if not top_scaf.empty:
        labels = [s[:22] + ("..." if len(s) > 22 else "") for s in top_scaf.index]
        y = np.arange(len(top_scaf))
        axes[0].barh(y, top_scaf.values, color="#0f766e", alpha=0.88)
        axes[0].set_yticks(y)
        axes[0].set_yticklabels(labels, fontsize=7.5, family="monospace")
        axes[0].invert_yaxis()
        axes[0].set_xlabel("Compounds")
        axes[0].set_title("Top Bemis-Murcko Scaffolds")
        axes[0].spines["top"].set_visible(False)
        axes[0].spines["right"].set_visible(False)

    # Panel B: Top MMP transformations by mean delta_potency (or pair count)
    if not trans_df.empty and trans_df["mean_delta_potency"].notna().any():
        sub = trans_df.dropna(subset=["mean_delta_potency"]).head(10)
        y = np.arange(len(sub))
        cols = ["#0f766e" if v >= 0 else "#dc2626" for v in sub["mean_delta_potency"]]
        axes[1].barh(y, sub["mean_delta_potency"], color=cols, alpha=0.88)
        axes[1].axvline(0.0, color="#334155", lw=0.9, linestyle="--")
        axes[1].set_yticks(y)
        axes[1].set_yticklabels([t[:26] for t in sub["transformation"]], fontsize=7.5, family="monospace")
        axes[1].invert_yaxis()
        axes[1].set_xlabel("Mean Delta Potency (pIC50)")
        axes[1].set_title("Top Matched Molecular Pair Transformations")
        axes[1].spines["top"].set_visible(False)
        axes[1].spines["right"].set_visible(False)
    else:
        axes[1].text(0.5, 0.5, "No potency MMP transformations detected", ha="center", va="center")
        axes[1].set_axis_off()

    fig.tight_layout()
    fig.savefig(out_png, dpi=240)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser(description="Bemis-Murcko Scaffold Decomposition, Butina Clustering & Hussain-Rea MMPA (RDKit)")
    ap.add_argument("--compounds", required=True, help="Compound table (.tsv/.csv/.smi/.sdf)")
    ap.add_argument("--output_dir", required=True, help="Output directory")
    ap.add_argument("--potency_col", default="", help="Optional potency column (e.g. pIC50, ic50_nm) for MMP delta-potency analysis")
    ap.add_argument("--potency_scale", default="pIC50", choices=["pIC50", "nM", "uM"], help="Scale of --potency_col (default pIC50)")
    ap.add_argument("--cluster_cutoff", type=float, default=0.35, help="Taylor-Butina Tanimoto distance cutoff (default 0.35 => similarity >= 0.65)")
    ap.add_argument("--max_mmp_rgroup_atoms", type=int, default=13, help="Maximum heavy atoms in a variable R-group for MMPA (default 13)")
    args = ap.parse_args()

    if not HAS_RDKIT:
        fail("chem_scaffold_mmp requires RDKit (included in plugin:drug-discovery environment)")
    if not (0.0 < args.cluster_cutoff < 1.0):
        fail(f"--cluster_cutoff must be in (0, 1), got {args.cluster_cutoff}")

    from rdkit import Chem, DataStructs  # type: ignore
    from rdkit.Chem import Descriptors, AllChem, rdMMPA  # type: ignore
    from rdkit.Chem.Scaffolds import MurckoScaffold  # type: ignore
    from rdkit.ML.Cluster import Butina  # type: ignore

    in_path = Path(args.compounds)
    if not in_path.is_file():
        fail(f"Compounds file not found: {in_path}")
    raw_comps = read_compounds(in_path)
    if not raw_comps:
        fail(f"No valid compounds read from {in_path}")

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    mols = []
    fps = []
    records: list[dict[str, Any]] = []
    for idx, c in enumerate(raw_comps):
        cid = str(c.get("compound_id") or f"CMPD_{idx+1:04d}")
        smi = str(c.get("smiles") or "").strip()
        if not smi:
            continue
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            continue
        can_smi = Chem.MolToSmiles(mol, isomericSmiles=True)
        scaf_mol = MurckoScaffold.GetScaffoldForMol(mol)
        scaf_smi = Chem.MolToSmiles(scaf_mol) if scaf_mol and scaf_mol.GetNumAtoms() > 0 else "ACYCLIC"
        try:
            gen_mol = MurckoScaffold.MakeScaffoldGeneric(scaf_mol) if scaf_mol and scaf_mol.GetNumAtoms() > 0 else None
            gen_smi = Chem.MolToSmiles(gen_mol) if gen_mol else "ACYCLIC"
        except Exception:
            gen_smi = scaf_smi

        pot = np.nan
        if args.potency_col and args.potency_col in c and c[args.potency_col] not in (None, ""):
            try:
                pot = _normalize_potency(float(c[args.potency_col]), args.potency_scale)
            except ValueError:
                pot = np.nan

        fp = AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)
        mols.append(mol)
        fps.append(fp)
        records.append({
            "compound_id": cid,
            "smiles": can_smi,
            "murcko_scaffold": scaf_smi,
            "generic_scaffold": gen_smi,
            "mw": round(float(Descriptors.MolWt(mol)), 2),
            "clogp": round(float(Descriptors.MolLogP(mol)), 3),
            "tpsa": round(float(Descriptors.TPSA(mol)), 2),
            "n_heavy_atoms": int(mol.GetNumHeavyAtoms()),
            "potency_pic50": round(pot, 4) if np.isfinite(pot) else np.nan,
        })

    if not records:
        fail("No valid RDKit molecules parsed from input compounds")

    # 1. Taylor-Butina clustering on ECFP4 Tanimoto distance matrix
    n = len(fps)
    dists: list[float] = []
    for i in range(1, n):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[:i])
        dists.extend([1.0 - float(s) for s in sims])
    clusters = Butina.ClusterData(dists, n, args.cluster_cutoff, isDistData=True)
    cluster_assign = {}
    centroid_flags = {}
    for cl_idx, members in enumerate(clusters, 1):
        for pos, m_idx in enumerate(members):
            cluster_assign[m_idx] = cl_idx
            centroid_flags[m_idx] = (pos == 0)
    for i, rec in enumerate(records):
        rec["butina_cluster_id"] = cluster_assign[i]
        rec["is_cluster_centroid"] = centroid_flags[i]

    # 2. Hussain-Rea Matched Molecular Pair Analysis (RDKit rdMMPA.FragmentMol, single acyclic bond cut)
    core_index: dict[str, list[tuple[int, str]]] = defaultdict(list)
    for i, mol in enumerate(mols):
        try:
            frags = rdMMPA.FragmentMol(mol, maxCuts=1, resultsAsMols=False, maxCutBonds=30)
        except Exception:
            frags = []
        seen_for_mol: set[tuple[str, str]] = set()
        for _, side_chains in frags:
            if not side_chains or "." not in side_chains:
                continue
            p1, p2 = side_chains.split(".", 1)
            m1, m2 = Chem.MolFromSmiles(p1), Chem.MolFromSmiles(p2)
            if m1 is None or m2 is None:
                continue
            n1, n2 = m1.GetNumHeavyAtoms(), m2.GetNumHeavyAtoms()
            # Larger piece = conserved core, smaller piece = variable R-group (<= max_mmp_rgroup_atoms)
            for core_s, rg_s, core_n, rg_n in ((p1, p2, n1, n2), (p2, p1, n2, n1)):
                if rg_n <= args.max_mmp_rgroup_atoms and core_n >= rg_n and (core_s, rg_s) not in seen_for_mol:
                    seen_for_mol.add((core_s, rg_s))
                    core_index[core_s].append((i, rg_s))

    mmp_rows: list[dict[str, Any]] = []
    seen_pairs: set[tuple[int, int, str]] = set()
    trans_bucket: dict[str, list[dict[str, float]]] = defaultdict(list)

    for core_s, items in core_index.items():
        if len(items) < 2:
            continue
        for (i, r1), (j, r2) in combinations(items, 2):
            if i == j or r1 == r2:
                continue
            # Canonical transformation direction (lexicographical R1 >> R2)
            if r1 > r2:
                i, j = j, i
                r1, r2 = r2, r1
            pk = (i, j, f"{r1}>>{r2}")
            if pk in seen_pairs:
                continue
            seen_pairs.add(pk)
            ri, rj = records[i], records[j]
            dpot = (rj["potency_pic50"] - ri["potency_pic50"]) if (np.isfinite(ri["potency_pic50"]) and np.isfinite(rj["potency_pic50"])) else np.nan
            dlogp = round(rj["clogp"] - ri["clogp"], 3)
            dtpsa = round(rj["tpsa"] - ri["tpsa"], 2)
            trans_key = f"{r1}>>{r2}"
            mmp_rows.append({
                "compound_1": ri["compound_id"],
                "compound_2": rj["compound_id"],
                "core_context": core_s,
                "r_from": r1,
                "r_to": r2,
                "transformation": trans_key,
                "delta_potency_pic50": round(float(dpot), 4) if np.isfinite(dpot) else np.nan,
                "delta_clogp": dlogp,
                "delta_tpsa": dtpsa,
            })
            trans_bucket[trans_key].append({"dpot": dpot, "dlogp": dlogp, "dtpsa": dtpsa})

    trans_rows: list[dict[str, Any]] = []
    for tkey, vals in trans_bucket.items():
        dpots = [v["dpot"] for v in vals if np.isfinite(v["dpot"])]
        trans_rows.append({
            "transformation": tkey,
            "n_pairs": len(vals),
            "mean_delta_potency": round(float(np.mean(dpots)), 4) if dpots else np.nan,
            "median_delta_potency": round(float(np.median(dpots)), 4) if dpots else np.nan,
            "mean_delta_clogp": round(float(np.mean([v["dlogp"] for v in vals])), 3),
            "mean_delta_tpsa": round(float(np.mean([v["dtpsa"] for v in vals])), 2),
        })
    trans_rows.sort(
        key=lambda r: (abs(r["mean_delta_potency"]) if np.isfinite(r["mean_delta_potency"]) else -1.0, r["n_pairs"]),
        reverse=True,
    )

    scaf_df = pd.DataFrame(records)
    mmp_df = pd.DataFrame(mmp_rows) if mmp_rows else pd.DataFrame(
        columns=["compound_1", "compound_2", "core_context", "r_from", "r_to", "transformation", "delta_potency_pic50", "delta_clogp", "delta_tpsa"]
    )
    trans_df = pd.DataFrame(trans_rows) if trans_rows else pd.DataFrame(
        columns=["transformation", "n_pairs", "mean_delta_potency", "median_delta_potency", "mean_delta_clogp", "mean_delta_tpsa"]
    )

    scaf_tsv = out_dir / "scaffold_clusters.tsv"
    mmp_tsv = out_dir / "mmp_pairs.tsv"
    trans_tsv = out_dir / "mmp_transformations.tsv"
    plot_png = out_dir / "scaffold_mmp_overview.png"

    params = {"potency_col": args.potency_col, "cluster_cutoff": args.cluster_cutoff, "max_mmp_rgroup_atoms": args.max_mmp_rgroup_atoms}
    write_tsv(records, list(scaf_df.columns), scaf_tsv, tool="chem_scaffold_mmp", title="Bemis-Murcko Scaffolds & Taylor-Butina Clusters", skill="chem-sar-docking", inputs=[str(in_path)], parameters=params)
    write_tsv(mmp_rows, list(mmp_df.columns), mmp_tsv, tool="chem_scaffold_mmp", title="Hussain-Rea Matched Molecular Pairs (RDKit rdMMPA)", skill="chem-sar-docking", inputs=[str(in_path)], parameters=params)
    write_tsv(trans_rows, list(trans_df.columns), trans_tsv, tool="chem_scaffold_mmp", title="Aggregated MMP R-Group Transformation Summary", skill="chem-sar-docking", inputs=[str(in_path)], parameters=params)
    _plot_overview(scaf_df, trans_df, plot_png)
    write_artifact(plot_png, tool="chem_scaffold_mmp", title="Scaffold Distribution & Top MMP Transformations", skill="chem-sar-docking", inputs=[str(scaf_tsv)], parameters=params)

    emit({
        "ok": True,
        "tool": "chem_scaffold_mmp",
        "n_compounds": len(records),
        "n_unique_murcko_scaffolds": int(scaf_df["murcko_scaffold"].nunique()),
        "n_butina_clusters": len(clusters),
        "n_mmp_pairs": len(mmp_rows),
        "n_unique_transformations": len(trans_rows),
        "top_transformations": trans_rows[:5],
        "artifacts": {
            "scaffold_clusters_tsv": str(scaf_tsv),
            "mmp_pairs_tsv": str(mmp_tsv),
            "mmp_transformations_tsv": str(trans_tsv),
            "overview_png": str(plot_png),
        },
    })


if __name__ == "__main__":
    main()
