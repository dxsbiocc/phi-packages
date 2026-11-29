#!/usr/bin/env python3
"""rna_tximport: aggregate transcript-level Salmon (quant.sf) or kallisto
(abundance.tsv) quantifications to gene-level counts (lengthScaledTPM /
scaledTPM / no), TPM, and abundance-weighted average effective lengths.
"""

from __future__ import annotations

import argparse
import gzip
import re
from pathlib import Path

import numpy as np
import pandas as pd

from _common import emit, fail, write_artifact

SKILL = "rnaseq-workflow"
_VER_RE = re.compile(r"\.\d+$")
_ATTR_TX_RE = re.compile(r'transcript_id(?:\s+"([^"]+)"|=([^;\s]+))')
_ATTR_GENE_ID_RE = re.compile(r'gene_id(?:\s+"([^"]+)"|=([^;\s]+))')
_ATTR_GENE_NAME_RE = re.compile(r'(?:gene_name|Name)(?:\s+"([^"]+)"|=([^;\s]+))')
_ATTR_PARENT_RE = re.compile(r'Parent=([^;\s]+)')


def _strip_ver(ident: str, strip: bool) -> str:
    s = str(ident).strip()
    if "|" in s:
        # Tolerate GENCODE transcript FASTA pipe-delimited headers
        s = s.split("|", 1)[0].strip()
    if strip:
        s = _VER_RE.sub("", s)
    return s


def _parse_tx2gene(path: str, gene_key: str, strip_version: bool) -> dict[str, str]:
    p = Path(path)
    if not p.is_file():
        fail(f"tx2gene/GTF file not found: {path}")
    lower = p.name.lower()
    mapping: dict[str, str] = {}
    if any(ext in lower for ext in (".gtf", ".gff", ".gff3")):
        opener = gzip.open if lower.endswith(".gz") else open
        with opener(p, "rt", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                if not line or line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 9:
                    continue
                attrs = parts[8]
                tx_m = _ATTR_TX_RE.search(attrs)
                tx_id = (tx_m.group(1) or tx_m.group(2)) if tx_m else None
                if not tx_id and parts[2].lower() in {"mrna", "transcript", "lnc_rna", "ncrna"}:
                    id_m = re.search(r'\bID=([^;\s]+)', attrs)
                    if id_m:
                        tx_id = id_m.group(1).split(":", 1)[-1]
                if not tx_id:
                    continue
                g_id = None
                if gene_key == "gene_name":
                    nm = _ATTR_GENE_NAME_RE.search(attrs)
                    g_id = (nm.group(1) or nm.group(2)) if nm else None
                if not g_id:
                    gm = _ATTR_GENE_ID_RE.search(attrs)
                    g_id = (gm.group(1) or gm.group(2)) if gm else None
                if not g_id:
                    pm = _ATTR_PARENT_RE.search(attrs)
                    if pm:
                        g_id = pm.group(1).split(",", 1)[0].split(":", 1)[-1]
                if not g_id:
                    continue
                tx_clean = _strip_ver(tx_id, strip_version)
                g_clean = _strip_ver(g_id, strip_version) if gene_key == "gene_id" else str(g_id).strip()
                mapping.setdefault(tx_clean, g_clean)
    else:
        sep = "," if lower.endswith(".csv") else "\t"
        df = pd.read_csv(p, sep=sep, header=None, dtype=str, comment="#").dropna(how="all")
        if df.shape[1] < 2:
            fail(f"tx2gene table must have >=2 columns (transcript_id, gene_id): {path}")
        first = [str(v).strip().lower() for v in df.iloc[0, :2].tolist()]
        if first[0] in {"tx", "txname", "transcript", "transcript_id", "target_id"}:
            df = df.iloc[1:]
        for tx_raw, g_raw in zip(df.iloc[:, 0], df.iloc[:, 1]):
            if pd.isna(tx_raw) or pd.isna(g_raw):
                continue
            tx_clean = _strip_ver(str(tx_raw), strip_version)
            g_clean = _strip_ver(str(g_raw), strip_version) if gene_key == "gene_id" else str(g_raw).strip()
            if tx_clean and g_clean:
                mapping.setdefault(tx_clean, g_clean)
    if not mapping:
        fail(f"no transcript -> gene pairs parsed from: {path}")
    return mapping


def _discover_quant_files(quant_files_arg: list[str] | None, quant_dir: str | None) -> tuple[list[Path], str]:
    files: list[Path] = []
    if quant_files_arg:
        for item in quant_files_arg:
            for tok in str(item).split(","):
                t = tok.strip()
                if t:
                    files.append(Path(t))
    if quant_dir:
        qdir = Path(quant_dir)
        if not qdir.is_dir():
            fail(f"quant_dir not found: {quant_dir}")
        found = sorted(qdir.rglob("quant.sf"))
        if not found:
            found = sorted(qdir.rglob("abundance.tsv"))
        files.extend(found)
    if not files:
        fail("provide --quant_files or --quant_dir containing quant.sf / abundance.tsv")
    for fp in files:
        if not fp.is_file():
            fail(f"quantification file not found: {fp}")
    first_cols = set(pd.read_csv(files[0], sep="\t", nrows=1).columns.astype(str).str.strip())
    if {"Name", "EffectiveLength", "TPM", "NumReads"} <= first_cols:
        qfmt = "salmon"
    elif {"target_id", "eff_length", "est_counts", "tpm"} <= first_cols:
        qfmt = "kallisto"
    else:
        fail(f"unrecognized quantification header in {files[0]}: {sorted(first_cols)}")
    return files, qfmt


def _infer_sample_names(files: list[Path], sample_names_arg: str | None) -> list[str]:
    if sample_names_arg:
        names = [s.strip() for s in sample_names_arg.split(",") if s.strip()]
        if len(names) != len(files):
            fail(f"--sample_names length ({len(names)}) != quant_files count ({len(files)})")
        return names
    parents = [f.parent.name for f in files]
    if len(set(parents)) == len(files) and all(parents):
        return parents
    stems = [f.stem for f in files]
    if len(set(stems)) == len(files):
        return stems
    return [f"sample_{i + 1}" for i in range(len(files))]


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--quant_files", action="append", default=None,
                    help="Paths to Salmon quant.sf or kallisto abundance.tsv (repeatable or comma-separated).")
    ap.add_argument("--quant_dir", default=None,
                    help="Directory scanned recursively for */quant.sf or */abundance.tsv.")
    ap.add_argument("--sample_names", default=None,
                    help="Optional comma-separated sample names aligned with quant_files.")
    ap.add_argument("--tx2gene", required=True,
                    help="Two-column TSV/CSV (transcript_id, gene_id) or GTF/GFF3 annotation.")
    ap.add_argument("--gene_key", choices=["gene_id", "gene_name"], default="gene_id")
    ap.add_argument("--counts_from_abundance", choices=["lengthScaledTPM", "scaledTPM", "no"],
                    default="lengthScaledTPM")
    ap.add_argument("--keep_version", action="store_true",
                    help="Keep transcript/gene .version suffixes instead of stripping (default false).")
    ap.add_argument("--output_dir", required=True)
    args = ap.parse_args()

    strip_ver = not args.keep_version
    files, qfmt = _discover_quant_files(args.quant_files, args.quant_dir)
    samples = _infer_sample_names(files, args.sample_names)
    tx2gene = _parse_tx2gene(args.tx2gene, args.gene_key, strip_ver)

    tx_counts_cols: dict[str, np.ndarray] = {}
    tx_tpm_cols: dict[str, np.ndarray] = {}
    tx_len_cols: dict[str, np.ndarray] = {}
    ref_tx: list[str] | None = None
    mapped_genes: list[str] | None = None
    keep_idx: np.ndarray | None = None
    n_tx_total = 0

    for sname, fp in zip(samples, files):
        df = pd.read_csv(fp, sep="\t")
        if qfmt == "salmon":
            tx_col, len_col, cnt_col, tpm_col = "Name", "EffectiveLength", "NumReads", "TPM"
        else:
            tx_col, len_col, cnt_col, tpm_col = "target_id", "eff_length", "est_counts", "tpm"
        if not {tx_col, len_col, cnt_col, tpm_col} <= set(df.columns):
            fail(f"mixed or incomplete quantification columns in {fp}")

        tx_ids = [_strip_ver(t, strip_ver) for t in df[tx_col].astype(str)]
        if ref_tx is None:
            ref_tx = tx_ids
            n_tx_total = len(tx_ids)
            keep_idx = np.array([i for i, t in enumerate(tx_ids) if t in tx2gene], dtype=int)
            if len(keep_idx) == 0:
                fail("0 transcripts matched tx2gene; check ID format (--keep_version / GTF attributes)")
            mapped_genes = [tx2gene[tx_ids[i]] for i in keep_idx]
        else:
            if tx_ids != ref_tx:
                # Reindex by transcript ID if ordering differs across samples
                df_idx = pd.DataFrame({
                    "tx": tx_ids,
                    "len": pd.to_numeric(df[len_col], errors="coerce").fillna(1.0).to_numpy(dtype=float),
                    "cnt": pd.to_numeric(df[cnt_col], errors="coerce").fillna(0.0).to_numpy(dtype=float),
                    "tpm": pd.to_numeric(df[tpm_col], errors="coerce").fillna(0.0).to_numpy(dtype=float),
                }).drop_duplicates(subset=["tx"]).set_index("tx")
                sub_tx = [ref_tx[i] for i in keep_idx]
                aligned = df_idx.reindex(sub_tx).fillna({"len": 1.0, "cnt": 0.0, "tpm": 0.0})
                tx_len_cols[sname] = np.clip(aligned["len"].to_numpy(dtype=float), 1.0, None)
                tx_counts_cols[sname] = np.clip(aligned["cnt"].to_numpy(dtype=float), 0.0, None)
                tx_tpm_cols[sname] = np.clip(aligned["tpm"].to_numpy(dtype=float), 0.0, None)
                continue

        tx_len_cols[sname] = np.clip(
            pd.to_numeric(df[len_col], errors="coerce").fillna(1.0).to_numpy(dtype=float)[keep_idx], 1.0, None
        )
        tx_counts_cols[sname] = np.clip(
            pd.to_numeric(df[cnt_col], errors="coerce").fillna(0.0).to_numpy(dtype=float)[keep_idx], 0.0, None
        )
        tx_tpm_cols[sname] = np.clip(
            pd.to_numeric(df[tpm_col], errors="coerce").fillna(0.0).to_numpy(dtype=float)[keep_idx], 0.0, None
        )

    assert mapped_genes is not None and keep_idx is not None
    n_mapped = len(keep_idx)
    tx_cnt_mat = pd.DataFrame(tx_counts_cols)
    tx_tpm_mat = pd.DataFrame(tx_tpm_cols)
    tx_len_mat = pd.DataFrame(tx_len_cols)

    gene_series = pd.Series(mapped_genes, name="gene")
    gene_raw_cnt = tx_cnt_mat.groupby(gene_series, sort=True).sum()
    gene_tpm = tx_tpm_mat.groupby(gene_series, sort=True).sum()
    weighted_len_num = (tx_tpm_mat * tx_len_mat).groupby(gene_series, sort=True).sum()
    mean_len_fallback = tx_len_mat.groupby(gene_series, sort=True).mean()

    avg_eff_len = np.where(
        gene_tpm.to_numpy(dtype=float) > 0,
        weighted_len_num.to_numpy(dtype=float) / np.where(gene_tpm.to_numpy(dtype=float) > 0, gene_tpm.to_numpy(dtype=float), 1.0),
        mean_len_fallback.to_numpy(dtype=float),
    )
    gene_eff_len_df = pd.DataFrame(avg_eff_len, index=gene_raw_cnt.index, columns=samples)
    gene_eff_len_df.index.name = "gene"

    raw_arr = gene_raw_cnt.to_numpy(dtype=float)
    tpm_arr = gene_tpm.to_numpy(dtype=float)
    col_raw_sums = raw_arr.sum(axis=0, keepdims=True)

    if args.counts_from_abundance == "no":
        final_counts = raw_arr
    elif args.counts_from_abundance == "scaledTPM":
        tpm_sums = np.where(tpm_arr.sum(axis=0, keepdims=True) > 0, tpm_arr.sum(axis=0, keepdims=True), 1.0)
        final_counts = tpm_arr * (col_raw_sums / tpm_sums)
    else:  # lengthScaledTPM (Soneson et al. 2015)
        mean_gene_len = np.mean(avg_eff_len, axis=1, keepdims=True)
        unscaled = tpm_arr * np.clip(mean_gene_len, 1.0, None)
        unscaled_sums = unscaled.sum(axis=0, keepdims=True)
        safe_unscaled_sums = np.where(unscaled_sums > 0, unscaled_sums, 1.0)
        final_counts = np.where(unscaled_sums > 0, unscaled * (col_raw_sums / safe_unscaled_sums), raw_arr)

    counts_int_df = pd.DataFrame(
        np.rint(np.clip(final_counts, 0.0, None)).astype(int),
        index=gene_raw_cnt.index,
        columns=samples,
    )
    counts_int_df.index.name = "gene"
    gene_tpm.index.name = "gene"

    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    counts_path = out / "gene_counts.tsv"
    tpm_path = out / "gene_tpm.tsv"
    len_path = out / "gene_effective_lengths.tsv"

    counts_int_df.to_csv(counts_path, sep="\t")
    gene_tpm.round(4).to_csv(tpm_path, sep="\t")
    gene_eff_len_df.round(2).to_csv(len_path, sep="\t")

    params = {
        "quant_format": qfmt,
        "counts_from_abundance": args.counts_from_abundance,
        "gene_key": args.gene_key,
        "keep_version": args.keep_version,
    }
    in_paths = [str(f) for f in files] + [args.tx2gene]
    sc_counts = {"valueSemantics": "raw_counts", "sampleIds": samples}
    sc_tpm = {"valueSemantics": "normalized", "sampleIds": samples}

    artifacts = [
        write_artifact(counts_path, "rna_tximport", "Gene-level aggregated count matrix",
                       skill=SKILL, inputs=in_paths, parameters=params,
                       shape=counts_int_df.shape, scientific_context=sc_counts),
        write_artifact(tpm_path, "rna_tximport", "Gene-level TPM expression matrix",
                       skill=SKILL, inputs=in_paths, parameters=params,
                       shape=gene_tpm.shape, scientific_context=sc_tpm),
        write_artifact(len_path, "rna_tximport", "Gene abundance-weighted effective lengths",
                       skill=SKILL, inputs=in_paths, parameters=params,
                       shape=gene_eff_len_df.shape),
    ]

    emit({
        "tool": "rna_tximport",
        "quant_format": qfmt,
        "n_samples": len(samples),
        "samples": samples,
        "n_transcripts_total": int(n_tx_total),
        "n_transcripts_mapped": int(n_mapped),
        "mapping_rate": round(float(n_mapped / max(n_tx_total, 1)), 4),
        "n_genes": int(counts_int_df.shape[0]),
        "counts_from_abundance": args.counts_from_abundance,
        "gene_key": args.gene_key,
        "outputs": {
            "gene_counts": str(counts_path),
            "gene_tpm": str(tpm_path),
            "gene_effective_lengths": str(len_path),
        },
        "scientificContext": {
            str(counts_path): sc_counts,
            str(tpm_path): sc_tpm,
        },
        "artifacts": artifacts,
    })


if __name__ == "__main__":
    main()
