#!/usr/bin/env python3
"""fetch_genesets: Download & cache MSigDB GMTs, OmniPath CollecTRI regulons, or OmniPath L-R pairs."""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import sys
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

USER_AGENT = "phi-omics-fetch/1.0"

MSIGDB_HS_BASE = "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs"
MSIGDB_MM_BASE = "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Mm"

MSIGDB_HS = {
    "hallmark": "h.all.v2024.1.Hs.symbols.gmt",
    "reactome": "c2.cp.reactome.v2024.1.Hs.symbols.gmt",
    "go_bp": "c5.go.bp.v2024.1.Hs.symbols.gmt",
    "celltype": "c8.all.v2024.1.Hs.symbols.gmt",
}
MSIGDB_MM = {
    "hallmark": "mh.all.v2024.1.Mm.symbols.gmt",
    "reactome": "m2.cp.reactome.v2024.1.Mm.symbols.gmt",
    "go_bp": "m5.go.bp.v2024.1.Mm.symbols.gmt",
    "celltype": "m8.all.v2024.1.Mm.symbols.gmt",
}
TAXIDS = {"human": 9606, "mouse": 10090}


def _emit(payload: dict) -> None:
    print(json.dumps(payload, ensure_ascii=False))
    sys.exit(0)


def _fail(msg: str) -> None:
    print(json.dumps({"error": str(msg)}, ensure_ascii=False))
    sys.exit(1)


def _http_get_bytes(url: str, retries: int = 3, timeout: int = 90) -> bytes:
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read()
        except urllib.error.HTTPError as err:
            last_err = err
            if err.code not in {429, 500, 502, 503, 504} or attempt == retries - 1:
                raise
        except (urllib.error.URLError, TimeoutError, OSError) as err:
            last_err = err
            if attempt == retries - 1:
                raise
        time.sleep(min(8.0, 2.0 ** attempt))
    raise RuntimeError(f"Failed to download {url}: {last_err}")


def _clean_gmt(text: str) -> tuple[str, int, int]:
    rows: list[str] = []
    genes: set[str] = set()
    for ln in text.splitlines():
        s = ln.strip()
        if not s or s.startswith("#"):
            continue
        parts = [p.strip() for p in s.split("\t")]
        if len(parts) < 3 or not parts[0]:
            continue
        gs = [g for g in parts[2:] if g]
        if not gs:
            continue
        genes.update(gs)
        rows.append("\t".join([parts[0], parts[1] or "na", *gs]))
    return "\n".join(rows) + ("\n" if rows else ""), len(rows), len(genes)


def _convert_collectri(text: str) -> tuple[str, int, int]:
    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]
    if len(lines) < 2:
        _fail("Downloaded OmniPath CollecTRI table is empty")
    hdr = {c.strip().lower(): i for i, c in enumerate(lines[0].split("\t"))}
    si = hdr.get("source_genesymbol", hdr.get("source"))
    ti = hdr.get("target_genesymbol", hdr.get("target"))
    if si is None or ti is None:
        _fail(f"Missing source/target columns in CollecTRI table: {list(hdr.keys())}")
    stim_i = hdr.get("consensus_stimulation")
    inh_i = hdr.get("consensus_inhibition")
    wt_i = hdr.get("weight", hdr.get("mor"))
    edges: dict[tuple[str, str], float] = {}
    tfs: set[str] = set()
    for raw_ln in lines[1:]:
        cols = raw_ln.split("\t")
        if max(si, ti) >= len(cols):
            continue
        tf, tgt = cols[si].strip(), cols[ti].strip()
        if not tf or not tgt:
            continue
        w = 1.0
        if wt_i is not None and wt_i < len(cols):
            try:
                w = float(cols[wt_i].strip())
            except ValueError:
                w = 1.0
        elif inh_i is not None and stim_i is not None and max(inh_i, stim_i) < len(cols):
            inh = cols[inh_i].strip() in {"1", "True", "true"}
            stim = cols[stim_i].strip() in {"1", "True", "true"}
            w = -1.0 if (inh and not stim) else 1.0
        edges[(tf, tgt)] = w
        tfs.add(tf)
    if not edges:
        _fail("Zero TF-target interactions parsed from CollecTRI response")
    out = ["source\ttarget\tweight"] + [f"{tf}\t{tgt}\t{w:g}" for (tf, tgt), w in sorted(edges.items())]
    return "\n".join(out) + "\n", len(tfs), len(edges)


def _convert_ligrec(text: str) -> tuple[str, int, int]:
    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]
    if len(lines) < 2:
        _fail("Downloaded OmniPath ligrec table is empty")
    hdr = {c.strip().lower(): i for i, c in enumerate(lines[0].split("\t"))}
    si = hdr.get("source_genesymbol", hdr.get("ligand"))
    ti = hdr.get("target_genesymbol", hdr.get("receptor"))
    if si is None or ti is None:
        _fail(f"Missing ligand/receptor columns in OmniPath response: {list(hdr.keys())}")
    pairs: set[tuple[str, str]] = set()
    ligs: set[str] = set()
    for raw_ln in lines[1:]:
        cols = raw_ln.split("\t")
        if max(si, ti) >= len(cols):
            continue
        lig, rec = cols[si].strip(), cols[ti].strip()
        if lig and rec:
            pairs.add((lig, rec))
            ligs.add(lig)
    if not pairs:
        _fail("Zero ligand-receptor pairs parsed from OmniPath response")
    out = ["ligand\treceptor"] + [f"{l}\t{r}" for l, r in sorted(pairs)]
    return "\n".join(out) + "\n", len(ligs), len(pairs)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--collection",
        default="hallmark",
        choices=["hallmark", "reactome", "go_bp", "celltype", "collectri", "ligrec"],
    )
    ap.add_argument("--species", default="human", choices=["human", "mouse"])
    ap.add_argument("--source_url", default=None)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--output_dir", required=True)
    args = ap.parse_args()

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    ext = "tsv" if args.collection in {"collectri", "ligrec"} else "gmt"
    out_file = out_dir / f"{args.collection}_{args.species}.{ext}"
    manifest_file = out_dir / f"sc_{args.collection}_{args.species}_manifest.json"

    if out_file.is_file() and manifest_file.is_file() and not args.force:
        cached = json.loads(manifest_file.read_text(encoding="utf-8"))
        if hashlib.sha256(out_file.read_bytes()).hexdigest() == cached.get("sha256"):
            cached["cached"] = True
            _emit(cached)

    taxid = TAXIDS[args.species]
    if args.source_url:
        url = args.source_url
        label = f"custom ({url})"
    elif args.collection == "collectri":
        url = f"https://omnipathdb.org/interactions?datasets=collectri&genesymbols=1&organisms={taxid}&fields=sources"
        label = f"OmniPath CollecTRI (taxid={taxid})"
    elif args.collection == "ligrec":
        url = f"https://omnipathdb.org/interactions?datasets=ligrecextra&genesymbols=1&organisms={taxid}"
        label = f"OmniPath ligrecextra (taxid={taxid})"
    elif args.species == "human":
        fname = MSIGDB_HS[args.collection]
        url = f"{MSIGDB_HS_BASE}/{fname}"
        label = f"MSigDB 2024.1.Hs ({fname})"
    else:
        fname = MSIGDB_MM[args.collection]
        url = f"{MSIGDB_MM_BASE}/{fname}"
        label = f"MSigDB 2024.1.Mm ({fname})"

    try:
        raw = _http_get_bytes(url)
    except Exception as exc:
        _fail(f"Failed to download {label} from {url}: {exc}")
    if raw[:2] == b"\x1f\x8b" or url.lower().endswith(".gz"):
        raw = gzip.decompress(raw)
    text = raw.decode("utf-8", errors="replace")

    if args.collection == "collectri":
        out_text, n_sets, n_entries = _convert_collectri(text)
    elif args.collection == "ligrec":
        out_text, n_sets, n_entries = _convert_ligrec(text)
    else:
        out_text, n_sets, n_entries = _clean_gmt(text)
        if n_sets == 0:
            _fail(f"Zero valid GMT gene sets parsed from {url}")

    out_file.write_text(out_text, encoding="utf-8")
    sha256_hex = hashlib.sha256(out_file.read_bytes()).hexdigest()

    payload = {
        "input": url,
        "output": str(out_file.resolve()),
        "collection": args.collection,
        "species": args.species,
        "source_label": label,
        "format": ext,
        "n_sets": n_sets,
        "n_entries": n_entries,
        "sha256": sha256_hex,
        "cached": False,
        "downloaded_at": datetime.now(timezone.utc).isoformat(),
        "artifacts": [],
        "figures": [],
    }
    manifest_file.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    _emit(payload)


if __name__ == "__main__":
    main()
