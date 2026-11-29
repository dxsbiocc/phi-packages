#!/usr/bin/env python3
"""mb_fetch_pathways: Download Reactome ChEBI-to-pathway mappings for mb_pathway."""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import sys
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _common import emit, fail, write_artifact

USER_AGENT = "phi-omics-fetch/1.0"

SPECIES_ALIASES = {
    "human": "Homo sapiens",
    "homo sapiens": "Homo sapiens",
    "mouse": "Mus musculus",
    "mus musculus": "Mus musculus",
    "rat": "Rattus norvegicus",
    "rattus norvegicus": "Rattus norvegicus",
    "zebrafish": "Danio rerio",
    "danio rerio": "Danio rerio",
    "fly": "Drosophila melanogaster",
    "drosophila melanogaster": "Drosophila melanogaster",
    "worm": "Caenorhabditis elegans",
    "caenorhabditis elegans": "Caenorhabditis elegans",
    "yeast": "Saccharomyces cerevisiae",
    "saccharomyces cerevisiae": "Saccharomyces cerevisiae",
    "arabidopsis": "Arabidopsis thaliana",
    "arabidopsis thaliana": "Arabidopsis thaliana",
}

REACTOME_CHEBI_URLS = {
    "lowest": "https://reactome.org/download/current/ChEBI2Reactome.txt",
    "all": "https://reactome.org/download/current/ChEBI2Reactome_All_Levels.txt",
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


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--species", default="Homo sapiens")
    ap.add_argument("--level", default="lowest", choices=["lowest", "all"])
    ap.add_argument("--id_style", default="both", choices=["chebi_prefixed", "bare", "both"])
    ap.add_argument("--source_url", default=None)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--output_dir", required=True)
    args = ap.parse_args()

    species_norm = SPECIES_ALIASES.get(args.species.strip().lower(), args.species.strip())
    slug = species_norm.lower().replace(" ", "_")

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    out_file = out_dir / f"reactome_chebi_pathways_{slug}_{args.level}.tsv"
    manifest_file = out_dir / f"reactome_chebi_pathways_{slug}_{args.level}_manifest.json"

    if out_file.is_file() and manifest_file.is_file() and not args.force:
        cached = json.loads(manifest_file.read_text(encoding="utf-8"))
        if hashlib.sha256(out_file.read_bytes()).hexdigest() == cached.get("sha256"):
            cached["cached"] = True
            emit(cached)
            return

    url = args.source_url or REACTOME_CHEBI_URLS[args.level]
    try:
        raw = _http_get_bytes(url)
    except Exception as exc:
        fail(f"Failed to download Reactome ChEBI mapping from {url}: {exc}")
    if raw[:2] == b"\x1f\x8b" or url.lower().endswith(".gz"):
        raw = gzip.decompress(raw)
    text = raw.decode("utf-8", errors="replace")

    pairs: set[tuple[str, str]] = set()
    pathways_seen: set[str] = set()
    compounds_seen: set[str] = set()
    for raw_ln in text.splitlines():
        ln = raw_ln.strip()
        if not ln or ln.startswith("#"):
            continue
        cols = ln.split("\t")
        if len(cols) < 6:
            continue
        chebi_raw = cols[0].strip()
        reactome_id = cols[1].strip()
        pathway_name = cols[3].strip()
        row_species = cols[5].strip()
        if not chebi_raw or not reactome_id or not pathway_name:
            continue
        if species_norm.lower() != "all" and row_species.lower() != species_norm.lower():
            continue

        bare_id = chebi_raw.split(":", 1)[-1] if chebi_raw.upper().startswith("CHEBI:") else chebi_raw
        prefixed_id = f"CHEBI:{bare_id}"
        pathway_label = f"{reactome_id}: {pathway_name}"
        pathways_seen.add(pathway_label)

        if args.id_style in {"bare", "both"}:
            pairs.add((pathway_label, bare_id))
            compounds_seen.add(bare_id)
        if args.id_style in {"chebi_prefixed", "both"}:
            pairs.add((pathway_label, prefixed_id))
            compounds_seen.add(prefixed_id)

    if not pairs:
        fail(f"Zero ChEBI-pathway entries matched species={species_norm!r} in {url}")

    lines = ["pathway\tcompound"]
    for pname, cid in sorted(pairs):
        lines.append(f"{pname}\t{cid}")
    out_file.write_text("\n".join(lines) + "\n", encoding="utf-8")
    sha256_hex = hashlib.sha256(out_file.read_bytes()).hexdigest()

    art_path = write_artifact(
        out_file,
        tool="mb_fetch_pathways",
        title=f"Reactome ChEBI pathway mapping ({species_norm}, {args.level})",
        skill="lcms-workflow",
        parameters={"species": species_norm, "level": args.level, "id_style": args.id_style},
        shape=(len(pairs), 2),
    )

    payload = {
        "tool": "mb_fetch_pathways",
        "species": species_norm,
        "level": args.level,
        "id_style": args.id_style,
        "source_url": url,
        "output_path": str(out_file.resolve()),
        "n_pathways": len(pathways_seen),
        "n_compounds": len(compounds_seen),
        "n_mappings": len(pairs),
        "sha256": sha256_hex,
        "cached": False,
        "downloaded_at": datetime.now(timezone.utc).isoformat(),
        "manifest_path": str(manifest_file.resolve()),
        "artifacts": [art_path],
        "notes": [f"Pass --mode ids --mapping {out_file} to mb_pathway"],
    }
    manifest_file.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    emit(payload)


if __name__ == "__main__":
    main()
