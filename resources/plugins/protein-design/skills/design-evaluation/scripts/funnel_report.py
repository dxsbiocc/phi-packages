#!/usr/bin/env python3
"""Summarize protein design campaign funnel counts, metric quantiles, missing-value
checks, parent backbone diversity, and top ranked candidates from DESIGN_FILTER outputs.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import click
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "lib"))
from _common import emit, fail  # noqa: E402

KEY_METRICS = (
    "ipsae",
    "ipsae_max",
    "confidence_score",
    "ranking_score",
    "complex_plddt",
    "plddt",
    "mean_plddt",
    "ptm",
    "iptm",
    "ligand_iptm",
    "min_pae_interface",
    "min_pae_interaction",
    "ca_rmsd",
    "backbone_rmsd",
    "n_bb_clashes",
    "dsasa_A2",
    "mean_ligand_atom_rasa",
    "interface_contacts",
    "interface_hbonds",
    "ligand_contacts",
    "clash_count",
    "affinity_pred_value",
    "affinity_probability_binary",
)


def _summarize_metrics(df: pd.DataFrame) -> dict[str, dict[str, Any]]:
    stats: dict[str, dict[str, Any]] = {}
    if df.empty:
        return stats
    cols = list(df.columns)
    candidate_cols = [c for c in KEY_METRICS if c in cols]
    for col in cols:
        if any(col.endswith(f".{k}") for k in KEY_METRICS) and col not in candidate_cols:
            candidate_cols.append(col)

    for col in candidate_cols:
        s = pd.to_numeric(df[col], errors="coerce")
        valid = s.dropna()
        if valid.empty:
            continue
        stats[col] = {
            "count": int(len(valid)),
            "missing": int(len(s) - len(valid)),
            "min": round(float(valid.min()), 4),
            "median": round(float(valid.median()), 4),
            "p90": round(float(valid.quantile(0.9)), 4),
            "max": round(float(valid.max()), 4),
        }
    return stats


def _find_col(df: pd.DataFrame, suffix: str) -> str | None:
    for col in df.columns:
        if col == suffix or col.endswith(f".{suffix}"):
            return col
    return None


@click.command(context_settings={"help_option_names": ["-h", "--help"]})
@click.option("--merged_tsv", "--merged-tsv", required=True, type=click.Path(exists=True, path_type=Path), help="Path to merged.tsv from design-filter or merged evaluation tables.")
@click.option("--filtered_tsv", "--filtered-tsv", default="", type=str, help="Optional path to filtered.tsv.")
@click.option("--summary_json", "--summary-json", default="", type=str, help="Optional path to summary.json.")
@click.option("--top_k", "--top-k", default=10, type=int, show_default=True, help="Number of top candidates to include in preview.")
def main(
    merged_tsv: Path,
    filtered_tsv: str,
    summary_json: str,
    top_k: int,
) -> None:
    """Generate campaign funnel diagnostics JSON with metric quantiles and diversity counts."""
    try:
        merged_df = pd.read_csv(merged_tsv, sep="\t")
    except Exception as exc:  # noqa: BLE001
        fail(f"Failed to read merged_tsv {merged_tsv}: {exc}")

    if "passed_filter" in merged_df.columns:
        passing_df = merged_df[merged_df["passed_filter"].astype(str).str.strip().str.lower() == "true"]
    else:
        passing_df = merged_df

    if filtered_tsv and Path(filtered_tsv).is_file():
        selected_df = pd.read_csv(Path(filtered_tsv), sep="\t")
    else:
        selected_df = passing_df

    summary_meta: dict[str, Any] = {}
    if summary_json and Path(summary_json).is_file():
        summary_meta = json.loads(Path(summary_json).read_text(encoding="utf-8"))

    parent_col = _find_col(merged_df, "parent_design_id")
    seq_col = _find_col(merged_df, "sequence") or _find_col(merged_df, "sequence_fingerprint")

    n_total = int(len(merged_df))
    n_pass = int(len(passing_df))
    n_sel = int(len(selected_df))

    preview_cols = [c for c in selected_df.columns if c in ("design_id", "id", parent_col, "ipsae", "iptm", "ptm", "mean_plddt", "plddt", "ca_rmsd", "n_bb_clashes", "dsasa_A2", "interface_tier", "ranking_score") and c is not None]
    if not preview_cols:
        preview_cols = list(selected_df.columns[:8])
    top_preview = selected_df[preview_cols].head(top_k).where(pd.notna(selected_df[preview_cols].head(top_k)), None).to_dict(orient="records")

    emit({
        "merged_tsv": str(merged_tsv),
        "funnel": {
            "total": n_total,
            "passed": n_pass,
            "selected": n_sel,
            "pass_rate": round(n_pass / n_total, 4) if n_total else 0.0,
            "unique_parents_total": int(merged_df[parent_col].nunique()) if parent_col else None,
            "unique_parents_selected": int(selected_df[parent_col].nunique()) if parent_col and len(selected_df) else 0 if parent_col else None,
            "unique_sequences_selected": int(selected_df[seq_col].nunique()) if seq_col and len(selected_df) else None,
        },
        "metrics_all": _summarize_metrics(merged_df),
        "metrics_selected": _summarize_metrics(selected_df),
        "top_candidates": top_preview,
        "summary_meta": summary_meta,
    })


if __name__ == "__main__":
    main()
