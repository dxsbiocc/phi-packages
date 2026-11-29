#!/usr/bin/env python3
"""rna_fetch_genesets: Download and cache MSigDB GMTs, Reactome, WikiPathways, or OmniPath CollecTRI regulons."""
from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
import os
import re
import sys
import time
import urllib.error
import urllib.request
import zipfile
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _common import emit, fail, write_artifact

USER_AGENT = "phi-omics-fetch/1.0"

MSIGDB_HS_BASE = "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs"
MSIGDB_MM_BASE = "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Mm"

MSIGDB_HS_FILES = {
    "hallmark": "h.all.v2024.1.Hs.symbols.gmt",
    "reactome": "c2.cp.reactome.v2024.1.Hs.symbols.gmt",
    "kegg_medicus": "c2.cp.kegg_medicus.v2024.1.Hs.symbols.gmt",
    "go_bp": "c5.go.bp.v2024.1.Hs.symbols.gmt",
    "go_mf": "c5.go.mf.v2024.1.Hs.symbols.gmt",
    "go_cc": "c5.go.cc.v2024.1.Hs.symbols.gmt",
    "celltype": "c8.all.v2024.1.Hs.symbols.gmt",
}

MSIGDB_MM_FILES = {
    "hallmark": "mh.all.v2024.1.Mm.symbols.gmt",
    "reactome": "m2.cp.reactome.v2024.1.Mm.symbols.gmt",
    "go_bp": "m5.go.bp.v2024.1.Mm.symbols.gmt",
    "go_mf": "m5.go.mf.v2024.1.Mm.symbols.gmt",
    "go_cc": "m5.go.cc.v2024.1.Mm.symbols.gmt",
    "celltype": "m8.all.v2024.1.Mm.symbols.gmt",
}

WIKIPATHWAYS_ORGANISMS = {
    "human": "Homo_sapiens",
    "mouse": "Mus_musculus",
    "rat": "Rattus_norvegicus",
    "zebrafish": "Danio_rerio",
    "fly": "Drosophila_melanogaster",
    "worm": "Caenorhabditis_elegans",
    "yeast": "Saccharomyces_cerevisiae",
    "arabidopsis": "Arabidopsis_thaliana",
}

OMNIPATH_TAXIDS = {
    "human": 9606,
    "mouse": 10090,
    "rat": 10116,
}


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


def _maybe_decompress(raw: bytes, url: str) -> bytes:
    if raw[:2] == b"\x1f\x8b" or url.lower().endswith(".gz"):
        return gzip.decompress(raw)
    if raw[:4] == b"PK\x03\x04" or url.lower().endswith(".zip"):
        with zipfile.ZipFile(io.BytesIO(raw), "r") as zf:
            names = [n for n in zf.namelist() if not n.endswith("/")]
            gmt_names = [n for n in names if n.lower().endswith(".gmt")]
            pick = gmt_names[0] if gmt_names else names[0]
            return zf.read(pick)
    return raw


def _resolve_url(collection: str, species: str, source_url: str | None) -> tuple[str, str]:
    if source_url:
        return source_url, f"custom ({source_url})"
    if collection == "collectri":
        if species not in OMNIPATH_TAXIDS:
            fail(f"OmniPath CollecTRI supports human/mouse/rat; got species={species!r}")
        taxid = OMNIPATH_TAXIDS[species]
        return (
            f"https://omnipathdb.org/interactions?datasets=collectri&genesymbols=1&organisms={taxid}&fields=sources",
            f"OmniPath CollecTRI (taxid={taxid})",
        )
    if collection == "wikipathways":
        org = WIKIPATHWAYS_ORGANISMS.get(species)
        if not org:
            fail(f"Unsupported species for WikiPathways: {species!r}")
        idx_html = _http_get_bytes("https://data.wikipathways.org/current/gmt/").decode("utf-8", errors="replace")
        matches = re.findall(rf'(wikipathways-\d+-gmt-{re.escape(org)}\.gmt)', idx_html)
        if not matches:
            fail(f"Could not locate current WikiPathways GMT for {org}")
        fname = sorted(matches)[-1]
        return f"https://data.wikipathways.org/current/gmt/{fname}", f"WikiPathways ({org})"

    if species == "human":
        if collection not in MSIGDB_HS_FILES:
            fail(f"Unsupported MSigDB human collection: {collection}")
        fname = MSIGDB_HS_FILES[collection]
        return f"{MSIGDB_HS_BASE}/{fname}", f"MSigDB 2024.1.Hs ({fname})"
    if species == "mouse":
        if collection not in MSIGDB_MM_FILES:
            fail(f"MSigDB mouse release has no '{collection}' collection (use hallmark/reactome/go_bp/go_mf/go_cc/celltype or wikipathways)")
        fname = MSIGDB_MM_FILES[collection]
        return f"{MSIGDB_MM_BASE}/{fname}", f"MSigDB 2024.1.Mm ({fname})"
    fail(f"MSigDB GMTs support human and mouse; for {species!r}, use --collection wikipathways")
    return "", ""


def _parse_gmt_stats(text: str) -> tuple[str, int, int]:
    cleaned_lines: list[str] = []
    unique_genes: set[str] = set()
    for raw_ln in text.splitlines():
        ln = raw_ln.strip()
        if not ln or ln.startswith("#"):
            continue
        parts = [p.strip() for p in ln.split("\t")]
        if len(parts) < 3 or not parts[0]:
            continue
        genes = [g for g in parts[2:] if g]
        if not genes:
            continue
        unique_genes.update(genes)
        cleaned_lines.append("\t".join([parts[0], parts[1] or "na", *genes]))
    return "\n".join(cleaned_lines) + ("\n" if cleaned_lines else ""), len(cleaned_lines), len(unique_genes)


def _convert_omnipath_collectri(text: str) -> tuple[str, int, int]:
    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]
    if len(lines) < 2:
        fail("Downloaded OmniPath CollecTRI table is empty")
    header = lines[0].split("\t")
    idx = {col.strip().lower(): i for i, col in enumerate(header)}
    src_i = idx.get("source_genesymbol", idx.get("source"))
    tgt_i = idx.get("target_genesymbol", idx.get("target"))
    if src_i is None or tgt_i is None:
        fail(f"Unexpected OmniPath CollecTRI columns: {header}")
    stim_i = idx.get("consensus_stimulation")
    inh_i = idx.get("consensus_inhibition")
    wt_i = idx.get("weight", idx.get("mor"))

    edges: dict[tuple[str, str], float] = {}
    tfs: set[str] = set()
    for raw_ln in lines[1:]:
        cols = raw_ln.split("\t")
        if max(src_i, tgt_i) >= len(cols):
            continue
        tf = cols[src_i].strip()
        tgt = cols[tgt_i].strip()
        if not tf or not tgt:
            continue
        weight = 1.0
        if wt_i is not None and wt_i < len(cols):
            try:
                weight = float(cols[wt_i].strip())
            except ValueError:
                weight = 1.0
        elif inh_i is not None and stim_i is not None and max(inh_i, stim_i) < len(cols):
            inh = cols[inh_i].strip() in {"1", "True", "true"}
            stim = cols[stim_i].strip() in {"1", "True", "true"}
            weight = -1.0 if (inh and not stim) else 1.0
        edges[(tf, tgt)] = weight
        tfs.add(tf)

    if not edges:
        fail("Zero TF-target interactions parsed from OmniPath CollecTRI response")
    out_lines = ["source\ttarget\tweight"]
    for (tf, tgt), w in sorted(edges.items()):
        out_lines.append(f"{tf}\t{tgt}\t{w:g}")
    return "\n".join(out_lines) + "\n", len(tfs), len(edges)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--collection",
        default="hallmark",
        choices=["hallmark", "reactome", "kegg_medicus", "go_bp", "go_mf", "go_cc", "celltype", "wikipathways", "collectri"],
    )
    ap.add_argument(
        "--species",
        default="human",
        choices=sorted(WIKIPATHWAYS_ORGANISMS.keys()),
    )
    ap.add_argument("--source_url", default=None, help="Optional override URL (supports file:// for offline testing).")
    ap.add_argument("--force", action="store_true", help="Re-download even if cached output already exists.")
    ap.add_argument("--output_dir", required=True)
    args = ap.parse_args()

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    is_regulon = args.collection == "collectri"
    out_file = out_dir / (f"collectri_{args.species}.tsv" if is_regulon else f"{args.collection}_{args.species}.gmt")
    manifest_file = out_dir / f"{args.collection}_{args.species}_manifest.json"

    if out_file.is_file() and manifest_file.is_file() and not args.force:
        cached = json.loads(manifest_file.read_text(encoding="utf-8"))
        actual_sha = hashlib.sha256(out_file.read_bytes()).hexdigest()
        if actual_sha == cached.get("sha256"):
            cached["cached"] = True
            emit(cached)
            return

    url, source_label = _resolve_url(args.collection, args.species, args.source_url)
    try:
        raw_bytes = _http_get_bytes(url)
    except Exception as exc:
        if args.collection == "reactome" and args.species == "human" and not args.source_url:
            fallback_url = "https://reactome.org/download/current/ReactomePathways.gmt.zip"
            url = fallback_url
            source_label = "Reactome official GMT zip fallback"
            raw_bytes = _http_get_bytes(fallback_url)
        else:
            fail(f"Failed to download {source_label} from {url}: {exc}")

    text = _maybe_decompress(raw_bytes, url).decode("utf-8", errors="replace")
    if is_regulon:
        normalized_text, n_sets, n_entries = _convert_omnipath_collectri(text)
    else:
        normalized_text, n_sets, n_entries = _parse_gmt_stats(text)
        if n_sets == 0:
            fail(f"Zero valid GMT gene sets parsed from {url}")

    out_file.write_text(normalized_text, encoding="utf-8")
    sha256_hex = hashlib.sha256(out_file.read_bytes()).hexdigest()

    artifacts: list[str] = []
    if is_regulon:
        artifacts.append(
            write_artifact(
                out_file,
                tool="rna_fetch_genesets",
                title=f"OmniPath CollecTRI regulon network ({args.species})",
                parameters={"collection": args.collection, "species": args.species},
                shape=(n_entries, 3),
            )
        )

    payload = {
        "tool": "rna_fetch_genesets",
        "collection": args.collection,
        "species": args.species,
        "source_label": source_label,
        "source_url": url,
        "output_path": str(out_file.resolve()),
        "format": "tsv" if is_regulon else "gmt",
        "n_sets": n_sets,
        "n_entries": n_entries,
        "sha256": sha256_hex,
        "cached": False,
        "downloaded_at": datetime.now(timezone.utc).isoformat(),
        "manifest_path": str(manifest_file.resolve()),
        "artifacts": artifacts,
        "notes": [
            (
                f"Pass --network {out_file} to rna_regulon"
                if is_regulon
                else f"Pass --gmt {out_file} to rna_ora, rna_gsea, or rna_pathway_score"
            )
        ],
    }
    manifest_file.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    emit(payload)


if __name__ == "__main__":
    main()
