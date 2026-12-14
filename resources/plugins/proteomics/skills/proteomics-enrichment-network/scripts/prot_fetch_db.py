#!/usr/bin/env python3
"""prot_fetch_db: Download and cache OmniPath enzyme-substrate KSEA tables and MSigDB GMT gene sets."""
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

_HERE = Path(__file__).resolve()
for _p in (_HERE.parents[3] / "lib", _HERE.parent):
    if _p.is_dir() and str(_p) not in sys.path:
        sys.path.insert(0, str(_p))
from _common import emit, fail, write_artifact

USER_AGENT = "phi-omics-fetch/1.0"

OMNIPATH_TAXIDS = {
    "human": 9606,
    "mouse": 10090,
    "rat": 10116,
}

MSIGDB_HS_FILES = {
    "hallmark": "h.all.v2024.1.Hs.symbols.gmt",
    "reactome": "c2.cp.reactome.v2024.1.Hs.symbols.gmt",
    "go_bp": "c5.go.bp.v2024.1.Hs.symbols.gmt",
}
MSIGDB_MM_FILES = {
    "hallmark": "mh.all.v2024.1.Mm.symbols.gmt",
    "reactome": "m2.cp.reactome.v2024.1.Mm.symbols.gmt",
    "go_bp": "m5.go.bp.v2024.1.Mm.symbols.gmt",
}


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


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


def _convert_omnipath_enz_sub(
    text: str,
    modification: str,
    site_sep: str,
) -> tuple[str, int, int]:
    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]
    if len(lines) < 2:
        fail("Downloaded OmniPath enz_sub response is empty")
    header = lines[0].split("\t")
    idx = {c.strip().lower(): i for i, c in enumerate(header)}
    enz_i = idx.get("enzyme_genesymbol", idx.get("enzyme"))
    sub_i = idx.get("substrate_genesymbol", idx.get("substrate"))
    res_i = idx.get("residue_type")
    off_i = idx.get("residue_offset")
    mod_i = idx.get("modification")
    if enz_i is None or sub_i is None or res_i is None or off_i is None:
        fail(f"Unexpected OmniPath enz_sub columns: {header}")

    mod_filter = modification.lower()
    seen: dict[tuple[str, str], tuple[str, str, str]] = {}
    kinases: set[str] = set()
    for raw_ln in lines[1:]:
        cols = raw_ln.split("\t")
        if max(enz_i, sub_i, res_i, off_i) >= len(cols):
            continue
        enz = cols[enz_i].strip()
        sub = cols[sub_i].strip()
        res = cols[res_i].strip()
        off = cols[off_i].strip()
        mod_val = cols[mod_i].strip().lower() if (mod_i is not None and mod_i < len(cols)) else "phosphorylation"
        if not enz or not sub or not res or not off:
            continue
        if mod_filter != "all" and mod_val != mod_filter:
            continue
        site_id = f"{sub}{site_sep}{res}{off}"
        seen[(enz, site_id)] = (sub, f"{res}{off}", mod_val)
        kinases.add(enz)

    if not seen:
        fail(f"Zero enzyme-substrate pairs matched modification={modification!r}")
    rows = ["kinase\tsite_id\tsubstrate_gene\tresidue\tmodification"]
    for (enz, site_id), (sub, residue, mod_val) in sorted(seen.items()):
        rows.append(f"{enz}\t{site_id}\t{sub}\t{residue}\t{mod_val}")
    return "\n".join(rows) + "\n", len(kinases), len(seen)


def _clean_gmt(text: str) -> tuple[str, int, int]:
    out: list[str] = []
    genes_all: set[str] = set()
    for ln in text.splitlines():
        s = ln.strip()
        if not s or s.startswith("#"):
            continue
        parts = [p.strip() for p in s.split("\t")]
        if len(parts) < 3 or not parts[0]:
            continue
        genes = [g for g in parts[2:] if g]
        if not genes:
            continue
        genes_all.update(genes)
        out.append("\t".join([parts[0], parts[1] or "na", *genes]))
    return "\n".join(out) + ("\n" if out else ""), len(out), len(genes_all)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--resource",
        default="kinase_substrates",
        choices=["kinase_substrates", "hallmark", "reactome", "go_bp"],
    )
    ap.add_argument("--species", default="human", choices=["human", "mouse", "rat"])
    ap.add_argument(
        "--modification",
        default="phosphorylation",
        choices=["phosphorylation", "ubiquitination", "acetylation", "all"],
    )
    ap.add_argument("--site_sep", default="_", choices=["_", ":"])
    ap.add_argument("--source_url", default=None)
    ap.add_argument("--force", action="store_true")
    ap.add_argument("--output_dir", required=True)
    args = ap.parse_args()

    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    is_ksea = args.resource == "kinase_substrates"
    out_file = out_dir / (
        f"omnipath_kinase_substrates_{args.species}.tsv"
        if is_ksea
        else f"{args.resource}_{args.species}.gmt"
    )
    manifest_file = out_dir / f"prot_{args.resource}_{args.species}_manifest.json"

    if out_file.is_file() and manifest_file.is_file() and not args.force:
        cached = json.loads(manifest_file.read_text(encoding="utf-8"))
        params_match = (
            (not args.source_url or cached.get("source_url") == args.source_url)
            and (
                (not is_ksea)
                or (
                    cached.get("modification", args.modification) == args.modification
                    and cached.get("site_sep", args.site_sep) == args.site_sep
                )
            )
        )
        if params_match and _sha256_file(out_file) == cached.get("sha256"):
            cached["cached"] = True
            emit(cached)
            return

    if args.source_url:
        url = args.source_url
        source_label = f"custom ({url})"
    elif is_ksea:
        taxid = OMNIPATH_TAXIDS[args.species]
        url = f"https://omnipathdb.org/enz_sub?genesymbols=1&organisms={taxid}"
        source_label = f"OmniPath enz_sub (taxid={taxid}, {args.modification})"
    elif args.species == "human":
        fname = MSIGDB_HS_FILES[args.resource]
        url = f"https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/{fname}"
        source_label = f"MSigDB 2024.1.Hs ({fname})"
    elif args.species == "mouse":
        fname = MSIGDB_MM_FILES[args.resource]
        url = f"https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Mm/{fname}"
        source_label = f"MSigDB 2024.1.Mm ({fname})"
    else:
        fail("MSigDB GMT resources support human and mouse; use resource=kinase_substrates for rat")
        return

    try:
        raw = _http_get_bytes(url)
    except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError, OSError, RuntimeError) as err:
        fail(f"failed to download {url}: {err}")
        return
    if raw[:2] == b"\x1f\x8b" or url.lower().endswith(".gz"):
        raw = gzip.decompress(raw)
    text = raw.decode("utf-8", errors="replace")

    if is_ksea:
        out_text, n_groups, n_entries = _convert_omnipath_enz_sub(
            text, args.modification, args.site_sep
        )
    else:
        out_text, n_groups, n_entries = _clean_gmt(text)
        if n_groups == 0:
            fail(f"Zero gene sets parsed from {url}")

    out_file.write_text(out_text, encoding="utf-8")
    sha256_hex = _sha256_file(out_file)

    artifacts: list[str] = []
    if is_ksea:
        artifacts.append(
            write_artifact(
                out_file,
                tool="prot_fetch_db",
                title=f"OmniPath {args.modification} kinase-substrate table ({args.species})",
                skill="proteomics-enrichment-network",
                parameters={"resource": args.resource, "species": args.species, "modification": args.modification},
                shape=(n_entries, 5),
            )
        )

    payload = {
        "tool": "prot_fetch_db",
        "resource": args.resource,
        "species": args.species,
        "source_label": source_label,
        "source_url": url,
        "output_path": str(out_file.resolve()),
        "format": "tsv" if is_ksea else "gmt",
        "n_groups": n_groups,
        "n_entries": n_entries,
        "sha256": sha256_hex,
        "cached": False,
        "downloaded_at": datetime.now(timezone.utc).isoformat(),
        "manifest_path": str(manifest_file.resolve()),
        "artifacts": artifacts,
        "notes": [
            (
                f"Pass --kinase_table {out_file} to prot_ptm"
                if is_ksea
                else f"Pass --gmt {out_file} to prot_enrichment"
            )
        ],
    }
    if is_ksea:
        payload["modification"] = args.modification
        payload["site_sep"] = args.site_sep
    manifest_file.write_text(
        json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    emit(payload)


if __name__ == "__main__":
    main()
