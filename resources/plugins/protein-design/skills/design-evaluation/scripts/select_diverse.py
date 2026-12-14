#!/usr/bin/env python3
"""Select a maximally diverse subset of protein designs under pairwise identity cutoffs.

1:1 port of RosettaCommons/chaperone ``src/blocks/util_blocks/select_diverse.py``
combined with ``order-collection`` unique-sequence deduplication:
1. Deduplicates identical protein sequences (retaining best ranked representative).
2. Computes exact all-pairs Needleman-Wunsch sequence identity under BLOSUM62
   via ``biotite.sequence.align.align_optimal``.
3. Runs Chaperone's deterministic greedy maximum independent set (quality-ordered pass
   + minimum-degree elimination pass, keeping the larger set) so no two selected
   designs exceed ``max_identity``.
"""

from __future__ import annotations

import sys
from pathlib import Path
from typing import Any

import click
import numpy as np
import pandas as pd
from biotite.sequence import ProteinSequence
from biotite.sequence.align import SubstitutionMatrix, align_optimal, get_sequence_identity

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "lib"))
from _common import emit, fail, write_artifact  # noqa: E402

MAX_LOCAL_POOL = 600


def _read_fasta(path: Path) -> pd.DataFrame:
    rows: list[dict[str, str]] = []
    header: str | None = None
    chunks: list[str] = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                rows.append({"design_id": header.split()[0], "sequence": "".join(chunks).upper()})
            header = line[1:].strip()
            chunks = []
        else:
            chunks.append(line)
    if header is not None:
        rows.append({"design_id": header.split()[0], "sequence": "".join(chunks).upper()})
    return pd.DataFrame(rows)


def _load_candidates(path: Path, seq_col: str, id_col: str) -> tuple[pd.DataFrame, str, str]:
    suf = path.suffix.lower()
    if suf in (".fa", ".fasta", ".faa"):
        df = _read_fasta(path)
        return df, "design_id", "sequence"
    sep = "\t" if suf in (".tsv", ".txt") else ","
    df = pd.read_csv(path, sep=sep)
    if df.empty:
        fail(f"Input table is empty: {path}")

    if not seq_col:
        for cand in ("sequence", "binder_sequence", "designed_sequence", "seq", "aa_seq"):
            if cand in df.columns:
                seq_col = cand
                break
        if not seq_col:
            fail(f"Could not auto-detect sequence column in {list(df.columns)}; pass --seq_col.")

    if not id_col:
        for cand in ("design_id", "id", "name", "candidate_id"):
            if cand in df.columns:
                id_col = cand
                break
        if not id_col:
            df.insert(0, "design_id", [f"design_{i + 1}" for i in range(len(df))])
            id_col = "design_id"

    return df, id_col, seq_col


def _identity_matrix(sequences: list[str]) -> np.ndarray:
    """Exact all-pairs Needleman-Wunsch identity under BLOSUM62 (Chaperone select_diverse.py)."""
    matrix = SubstitutionMatrix.std_protein_matrix()
    # Replace non-canonical letters (e.g. X/U/O) with A so Biotite ProteinSequence accepts them
    valid_aa = set("ACDEFGHIKLMNPQRSTVWY")
    parsed = []
    for s in sequences:
        cleaned = "".join(ch for ch in s.upper() if ch not in ("*", "-", " ", "\t"))
        cleaned = "".join(ch if ch in valid_aa else "A" for ch in cleaned)
        parsed.append(ProteinSequence(cleaned or "A"))
    n = len(parsed)
    ident = np.eye(n, dtype=float)
    for i in range(n):
        for j in range(i + 1, n):
            aln = align_optimal(
                parsed[i], parsed[j], matrix, gap_penalty=(-10, -1), max_number=1
            )[0]
            val = float(get_sequence_identity(aln))
            ident[i, j] = ident[j, i] = val
    return ident


def _independent_set(
    conflicts: list[set[int]],
    ranking: list[int],
    target: int | None,
) -> list[int]:
    """Chaperone deterministic greedy MIS: quality-ordered pass vs minimum-degree pass."""
    def grow(order: list[int]) -> list[int]:
        chosen: list[int] = []
        blocked: set[int] = set()
        for node in order:
            if node in blocked:
                continue
            chosen.append(node)
            blocked |= conflicts[node]
            if target is not None and len(chosen) == target:
                break
        return chosen

    best = grow(ranking)
    if target is not None and len(best) >= target:
        return best

    remaining = set(range(len(conflicts)))
    order: list[int] = []
    while remaining:
        node = min(remaining, key=lambda n: (len(conflicts[n] & remaining), n))
        order.append(node)
        remaining.discard(node)
    candidate = grow(order)
    return candidate if len(candidate) > len(best) else best


@click.command(context_settings={"help_option_names": ["-h", "--help"]})
@click.option("--input", "input_path", required=True, type=click.Path(exists=True, path_type=Path), help="Candidate table (.tsv/.csv) or FASTA (.fa/.fasta).")
@click.option("--output_dir", "--output-dir", required=True, type=click.Path(path_type=Path), help="Output directory for diverse_selected.tsv, diverse_selected.fasta, and .phi-artifact.json.")
@click.option("--max_identity", "--max-identity", default=0.5, type=float, show_default=True, help="Maximum allowed pairwise BLOSUM62 NW sequence identity between selected designs.")
@click.option("--target_count", "--target-count", default=0, type=int, show_default=True, help="Maximum number of diverse designs to select (0 = keep full maximum independent set).")
@click.option("--rank_by", "--rank-by", default="", type=str, help="Optional numeric column to rank candidates before diversity selection (e.g. ipsae, iptm, min_pae).")
@click.option("--rank_direction", "--rank-direction", default="max", type=click.Choice(["max", "min"], case_sensitive=False), show_default=True, help="Whether higher ('max') or lower ('min') rank_by values are better.")
@click.option("--seq_col", "--seq-col", default="", type=str, help="Sequence column name (auto-detected if omitted).")
@click.option("--id_col", "--id-col", default="", type=str, help="Design ID column name (auto-detected if omitted).")
@click.option("--max_pool", "--max-pool", default=MAX_LOCAL_POOL, type=int, show_default=True, help="Local-host pre-cap on top ranked unique sequences before O(N^2) alignment.")
def main(
    input_path: Path,
    output_dir: Path,
    max_identity: float,
    target_count: int,
    rank_by: str,
    rank_direction: str,
    seq_col: str,
    id_col: str,
    max_pool: int,
) -> None:
    """Select maximally diverse protein designs via Chaperone BLOSUM62 NW + greedy MIS."""
    if not (0.0 <= max_identity <= 1.0):
        fail(f"max_identity must be in [0.0, 1.0], got {max_identity}")
    if target_count < 0:
        fail(f"target_count must be >= 0, got {target_count}")
    if max_pool < 1:
        fail(f"max_pool must be >= 1, got {max_pool}")
    df, id_c, seq_c = _load_candidates(input_path, seq_col, id_col)
    n_input = int(len(df))
    df[seq_c] = df[seq_c].astype(str).str.strip().str.upper()
    df = df[df[seq_c].str.len() > 0].copy()

    # Sort by rank_by if provided; treat missing values as worst (Chaperone rule)
    if rank_by:
        if rank_by not in df.columns:
            fail(f"rank_by column {rank_by!r} not found in {list(df.columns)}")
        df[rank_by] = pd.to_numeric(df[rank_by], errors="coerce")
        ascending = rank_direction.lower() == "min"
        df = df.sort_values(by=rank_by, ascending=ascending, na_position="last")

    # Unique-sequence invariant (Chaperone order-collection)
    df = df.drop_duplicates(subset=[seq_c], keep="first").reset_index(drop=True)
    n_unique = int(len(df))

    truncated = False
    if n_unique > max_pool:
        df = df.iloc[:max_pool].copy()
        truncated = True

    seqs = df[seq_c].tolist()
    ident = _identity_matrix(seqs)
    n = len(seqs)
    conflicts: list[set[int]] = [
        {j for j in range(n) if j != i and ident[i, j] > max_identity}
        for i in range(n)
    ]

    chosen_idx = _independent_set(
        conflicts,
        ranking=list(range(n)),
        target=target_count if target_count > 0 else None,
    )
    sel_df = df.iloc[chosen_idx].copy()

    # Compute max pairwise identity within the selected subset for verification
    max_sel_ident = 0.0
    if len(chosen_idx) >= 2:
        sub = ident[np.ix_(chosen_idx, chosen_idx)].copy()
        np.fill_diagonal(sub, 0.0)
        max_sel_ident = round(float(sub.max()), 4)

    output_dir.mkdir(parents=True, exist_ok=True)
    out_tsv = output_dir / "diverse_selected.tsv"
    out_fa = output_dir / "diverse_selected.fasta"
    sel_df.to_csv(out_tsv, sep="\t", index=False)

    fa_lines = [f">{row[id_c]}\n{row[seq_c]}" for _, row in sel_df.iterrows()]
    out_fa.write_text("\n".join(fa_lines) + ("\n" if fa_lines else ""), encoding="utf-8")

    metrics = {
        "n_input_rows": n_input,
        "n_unique_sequences": n_unique,
        "n_evaluated": int(n),
        "pool_truncated": truncated,
        "n_selected": int(len(sel_df)),
        "max_identity_cutoff": max_identity,
        "max_selected_pairwise_identity": max_sel_ident,
    }
    sidecar = write_artifact(
        output_dir,
        tool_name="pd_select_diverse",
        title="Diverse Protein Design Subset Selection (BLOSUM62 MIS)",
        summary=f"Selected {metrics['n_selected']} diverse designs from {n_unique} unique sequences (max pairwise identity: {max_sel_ident}).",
        table_files=[out_tsv, out_fa],
        inputs=[input_path],
        params={
            "max_identity": max_identity,
            "target_count": target_count,
            "rank_by": rank_by or None,
            "rank_direction": rank_direction,
        },
        metrics=metrics,
    )
    emit({"selected_tsv": str(out_tsv), "selected_fasta": str(out_fa), "artifact": str(sidecar), "metrics": metrics})


if __name__ == "__main__":
    main()
