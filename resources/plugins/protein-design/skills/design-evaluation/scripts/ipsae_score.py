#!/usr/bin/env python3
"""ipSAE — interaction prediction Score from Aligned Errors (Park & Cong / Dunbrack 2025).

1:1 port of RosettaCommons/chaperone ``src/blocks/metrics/ipsae.py`` for local CPU
evaluation of AlphaFold 3, RosettaFold 3, and Boltz-2 PAE confidence JSON files.

For each binder<->target chain pair:
  d0 = max(1.0, 1.24 * (L - 15)^(1/3) - 1.8)  (L = count of target tokens with any PAE < cutoff)
  s  = 1 / (1 + (PAE / d0)^2)
  ipSAE(a->b) = max_i mean_{j in valid_b} (s[i, j] * I(PAE[i, j] < cutoff))
  ipSAE(a, b) = max(ipSAE(a->b), ipSAE(b->a))
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

import click
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "lib"))
from _common import emit, fail, write_artifact  # noqa: E402


def _ptm_d0(length: int) -> float:
    if length < 27:
        return 1.0
    return max(1.0, 1.24 * (length - 15) ** (1.0 / 3.0) - 1.8)


def _ipsae_directional(
    pae: np.ndarray,
    src_idx: np.ndarray,
    tgt_idx: np.ndarray,
    pae_cutoff: float,
) -> float:
    if len(src_idx) == 0 or len(tgt_idx) == 0:
        return 0.0
    sub = pae[np.ix_(src_idx, tgt_idx)]
    valid = np.isfinite(sub) & (sub < pae_cutoff)
    n_valid_tgt = int(valid.any(axis=0).sum())
    if n_valid_tgt < 2:
        return 0.0
    d0 = _ptm_d0(n_valid_tgt)
    safe_sub = np.where(valid, sub, 0.0)
    s = 1.0 / (1.0 + (safe_sub / d0) ** 2)
    s_per_src = (s * valid).sum(axis=1) / n_valid_tgt
    return float(s_per_src.max())


def compute_ipsae(
    pae: np.ndarray,
    token_chain_ids: list[str],
    binder_chain: str | None,
    target_chains: list[str] | None,
    pae_cutoff: float = 10.0,
) -> dict[str, Any]:
    n = len(token_chain_ids)
    if pae.shape != (n, n):
        raise ValueError(f"PAE shape {pae.shape} does not match token_chain_ids length {n}")

    chain_to_idx: dict[str, list[int]] = {}
    for i, c in enumerate(token_chain_ids):
        chain_to_idx.setdefault(str(c), []).append(i)
    chain_to_idx_np = {c: np.asarray(ix, dtype=int) for c, ix in chain_to_idx.items()}

    if not binder_chain:
        # Auto-select smallest chain as binder
        binder_chain = min(chain_to_idx_np, key=lambda c: (len(chain_to_idx_np[c]), c))

    if binder_chain not in chain_to_idx_np:
        raise ValueError(f"binder_chain={binder_chain!r} not found among chains {sorted(chain_to_idx_np)}")

    if not target_chains:
        target_chains = [c for c in sorted(chain_to_idx_np) if c != binder_chain]
    else:
        target_chains = [c for c in target_chains if c in chain_to_idx_np and c != binder_chain]

    if not target_chains:
        return {
            "binder_chain": binder_chain,
            "target_chains": "",
            "ipsae": None,
            "ipsae_max": None,
            "min_pae_interface": None,
            "ipsae_per_chain": "{}",
        }

    binder_idx = chain_to_idx_np[binder_chain]
    per_chain: dict[str, float] = {}
    min_pae = float("inf")
    for tc in target_chains:
        tc_idx = chain_to_idx_np[tc]
        a_to_b = _ipsae_directional(pae, binder_idx, tc_idx, pae_cutoff)
        b_to_a = _ipsae_directional(pae, tc_idx, binder_idx, pae_cutoff)
        per_chain[f"{binder_chain}_{tc}"] = round(max(a_to_b, b_to_a), 5)
        sub = pae[np.ix_(binder_idx, tc_idx)]
        sub_rev = pae[np.ix_(tc_idx, binder_idx)]
        finite_a = sub[np.isfinite(sub)]
        finite_b = sub_rev[np.isfinite(sub_rev)]
        m = float(min(finite_a.min(initial=np.inf), finite_b.min(initial=np.inf)))
        if m < min_pae:
            min_pae = m

    return {
        "binder_chain": binder_chain,
        "target_chains": ",".join(target_chains),
        "ipsae": round(float(min(per_chain.values())), 5),
        "ipsae_max": round(float(max(per_chain.values())), 5),
        "min_pae_interface": round(min_pae, 4) if min_pae != float("inf") else None,
        "ipsae_per_chain": json.dumps(per_chain, sort_keys=True),
    }


def _collect_confidence_files(target: Path) -> list[Path]:
    if target.is_file():
        return [target]
    if target.is_dir():
        files = sorted(
            p for p in target.rglob("*.json")
            if ("confidence" in p.name.lower() or "pae" in p.name.lower())
            and not p.name.lower().endswith("summary_confidences.json")
        )
        if not files:
            files = sorted(
                p for p in target.glob("*.json")
                if not p.name.lower().endswith("summary_confidences.json")
            )
        if len(files) > 2000:
            fail(f"Found {len(files)} JSON files (> local cap 2000). Batch-score via wrapper.")
        return files
    fail(f"Confidence input path not found: {target}")
    return []


@click.command(context_settings={"help_option_names": ["-h", "--help"]})
@click.option("--input", "input_path", required=True, type=click.Path(exists=True, path_type=Path), help="Single AF3/RF3 *_confidences.json file or directory of confidence JSONs.")
@click.option("--output_dir", "--output-dir", required=True, type=click.Path(path_type=Path), help="Output directory for ipsae_scores.tsv and .phi-artifact.json.")
@click.option("--binder_chain", "--binder-chain", default="", type=str, help="Binder chain ID (auto-selects shortest chain if omitted).")
@click.option("--target_chains", "--target-chains", default="", type=str, help="Optional comma-separated target chain IDs (defaults to all non-binder chains).")
@click.option("--pae_cutoff", "--pae-cutoff", default=10.0, type=float, show_default=True, help="PAE distance cutoff in Angstrom (Dunbrack/Chaperone default 10.0).")
def main(
    input_path: Path,
    output_dir: Path,
    binder_chain: str,
    target_chains: str,
    pae_cutoff: float,
) -> None:
    """Compute Chaperone/Dunbrack ipSAE interface confidence scores from AF3/RF3 PAE JSONs."""
    if pae_cutoff <= 0:
        fail(f"pae_cutoff must be > 0, got {pae_cutoff}")
    files = _collect_confidence_files(input_path)
    if not files:
        fail(f"No confidence JSON files found under {input_path}")

    tgt_list = [c.strip() for c in target_chains.split(",") if c.strip()] or None
    rows: list[dict[str, Any]] = []
    for jf in files:
        try:
            data = json.loads(jf.read_text(encoding="utf-8"))
            pae_raw = data.get("pae")
            chain_ids = data.get("token_chain_ids")
            if pae_raw is None or chain_ids is None:
                raise ValueError("JSON missing required 'pae' and/or 'token_chain_ids' fields")
            res = compute_ipsae(
                np.asarray(pae_raw, dtype=np.float64),
                [str(c) for c in chain_ids],
                binder_chain or None,
                tgt_list,
                pae_cutoff=pae_cutoff,
            )
            design_id = jf.stem.replace("_confidences", "").replace("_full_data_0", "")
            rows.append({"design_id": design_id, "file": str(jf), **res, "status": "ok"})
        except Exception as exc:  # noqa: BLE001
            rows.append({"design_id": jf.stem, "file": str(jf), "status": f"error: {exc}"})

    output_dir.mkdir(parents=True, exist_ok=True)
    out_tsv = output_dir / "ipsae_scores.tsv"
    df = pd.DataFrame(rows)
    df.to_csv(out_tsv, sep="\t", index=False)

    ok_df = df[df["status"] == "ok"]
    valid_ipsae = ok_df["ipsae"].dropna() if "ipsae" in ok_df else pd.Series(dtype=float)
    metrics = {
        "n_files": int(len(df)),
        "n_ok": int(len(ok_df)),
        "n_ipsae_ge_0_6": int((valid_ipsae >= 0.6).sum()),
        "median_ipsae": round(float(valid_ipsae.median()), 5) if len(valid_ipsae) else None,
        "max_ipsae": round(float(valid_ipsae.max()), 5) if len(valid_ipsae) else None,
    }

    sidecar = write_artifact(
        output_dir,
        tool_name="pd_ipsae_score",
        title="ipSAE Interface Confidence Scores",
        summary=f"Scored {metrics['n_ok']}/{metrics['n_files']} PAE JSONs (ipSAE >= 0.6: {metrics['n_ipsae_ge_0_6']}).",
        table_files=[out_tsv],
        inputs=[input_path],
        params={"binder_chain": binder_chain or "auto", "target_chains": tgt_list, "pae_cutoff": pae_cutoff},
        metrics=metrics,
    )
    emit({"output_tsv": str(out_tsv), "artifact": str(sidecar), "metrics": metrics})


if __name__ == "__main__":
    main()
