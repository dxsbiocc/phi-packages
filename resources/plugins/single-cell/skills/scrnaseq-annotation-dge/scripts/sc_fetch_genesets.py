#!/usr/bin/env python3
"""sc_fetch_genesets: On-demand download and SHA-256 caching of MSigDB & OmniPath resources.

Downloads MSigDB GMTs (hallmark, reactome, go_bp, celltype) and OmniPath networks
(collectri TF regulons, ligrecextra ligand-receptor pairs) into a local cache directory
so downstream tools (`sc_geneset`, `sc_communication`, `sc_regulon`) run deterministically.
"""

from __future__ import annotations

import hashlib
import os
import sys
import urllib.request
from pathlib import Path

import click

_SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
_LIB_DIR = os.path.abspath(os.path.join(_SCRIPT_DIR, "..", "..", "..", "lib"))
sys.path.insert(0, _LIB_DIR if os.path.isfile(os.path.join(_LIB_DIR, "_common.py")) else _SCRIPT_DIR)
from _common import emit, handle_errors, info

MSIGDB_VERSION = "2024.1.Hs"
MSIGDB_URLS: dict[str, dict[str, str]] = {
    "human": {
        "hallmark": f"https://data.broadinstitute.org/gsea-msigdb/msigdb/release/{MSIGDB_VERSION}/h.all.v{MSIGDB_VERSION}.symbols.gmt",
        "reactome": f"https://data.broadinstitute.org/gsea-msigdb/msigdb/release/{MSIGDB_VERSION}/c2.cp.reactome.v{MSIGDB_VERSION}.symbols.gmt",
        "go_bp": f"https://data.broadinstitute.org/gsea-msigdb/msigdb/release/{MSIGDB_VERSION}/c5.go.bp.v{MSIGDB_VERSION}.symbols.gmt",
        "celltype": f"https://data.broadinstitute.org/gsea-msigdb/msigdb/release/{MSIGDB_VERSION}/c8.all.v{MSIGDB_VERSION}.symbols.gmt",
    },
    "mouse": {
        "hallmark": "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Mm/mh.all.v2024.1.Mm.symbols.gmt",
        "reactome": "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Mm/m2.cp.reactome.v2024.1.Mm.symbols.gmt",
        "go_bp": "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Mm/m5.go.bp.v2024.1.Mm.symbols.gmt",
        "celltype": "https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Mm/m8.all.v2024.1.Mm.symbols.gmt",
    },
}

OMNIPATH_URLS: dict[str, dict[str, str]] = {
    "human": {
        "collectri": "https://omnipathdb.org/interactions?datasets=collectri&organisms=9606&genesymbols=1&fields=sources,references&format=tsv",
        "ligrecextra": "https://omnipathdb.org/interactions?datasets=ligrecextra&organisms=9606&genesymbols=1&fields=sources&format=tsv",
    },
    "mouse": {
        "collectri": "https://omnipathdb.org/interactions?datasets=collectri&organisms=10090&genesymbols=1&fields=sources,references&format=tsv",
        "ligrecextra": "https://omnipathdb.org/interactions?datasets=ligrecextra&organisms=10090&genesymbols=1&fields=sources&format=tsv",
    },
}


def _download_with_sha256(url: str, dest: Path, force: bool = False) -> tuple[str, bool, int]:
    dest.parent.mkdir(parents=True, exist_ok=True)
    cached = dest.is_file() and not force
    if not cached:
        info(f"Downloading {url} -> {dest}")
        req = urllib.request.Request(url, headers={"User-Agent": "phi-single-cell/2.0"})
        with urllib.request.urlopen(req, timeout=60) as resp:
            data = resp.read()
        if not data or data.lstrip()[:15].lower().startswith((b"<!doctype html", b"<html")):
            raise ValueError(f"Downloaded payload from {url} is empty or HTML error page, not a valid GMT/TSV.")
        tmp_path = dest.with_suffix(dest.suffix + ".tmp")
        tmp_path.write_bytes(data)
        tmp_path.replace(dest)
    h = hashlib.sha256()
    size = 0
    with open(dest, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
            size += len(chunk)
    return h.hexdigest(), cached, size


@click.command()
@click.option(
    "--resource",
    type=click.Choice(["hallmark", "reactome", "go_bp", "celltype", "collectri", "ligrecextra"]),
    required=True,
    help="Gene set or interaction resource to fetch.",
)
@click.option(
    "--species",
    type=click.Choice(["human", "mouse"]),
    default="human",
    show_default=True,
    help="Organism.",
)
@click.option("--output_dir", required=True, help="Cache directory for downloaded resource files.")
@click.option("--force", is_flag=True, default=False, help="Re-download even if cached locally.")
@handle_errors
def main(resource: str, species: str, output_dir: str, force: bool) -> None:
    """Download and cache MSigDB GMT or OmniPath network files."""
    out_dir = Path(output_dir)
    if resource in MSIGDB_URLS[species]:
        url = MSIGDB_URLS[species][resource]
        ext = "gmt"
        source = "MSigDB"
    else:
        url = OMNIPATH_URLS[species][resource]
        ext = "tsv"
        source = "OmniPath"

    dest = out_dir / f"{species}_{resource}.{ext}"
    sha256, cached, size_bytes = _download_with_sha256(url, dest, force=force)
    with open(dest, "r", encoding="utf-8", errors="replace") as fh:
        n_lines = sum(1 for _ in fh)

    result = {
        "resource": resource,
        "species": species,
        "source": source,
        "url": url,
        "output_file": str(dest),
        "cached": cached,
        "size_bytes": size_bytes,
        "sha256": sha256,
        "n_lines": n_lines,
    }
    emit(result, tool="sc_fetch_genesets")


if __name__ == "__main__":
    main()
