#!/usr/bin/env python3
"""mb_pathway: pathway enrichment (ID hypergeometric / mummichog m/z / lipid class)."""
import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

from _common import emit, fail, read_tsv, setup_matplotlib, write_artifact

SKILL = "lcms-workflow"
ADDUCTS = {
    "pos": {"[M+H]+": 1.007276, "[M+Na]+": 22.989218,
            "[M+K]+": 38.963158, "[M+NH4]+": 18.033823},
    "neg": {"[M-H]-": -1.007276, "[M+Cl]-": 34.969402,
            "[M+FA-H]-": 44.998201},
}

_LIPID_CLASS_ALIASES = {
    "TAG": "TG",
    "DAG": "DG",
    "MAG": "MG",
    "ACCA": "CAR",
    "CERP": "CerP",
    "HEXCER": "HexCer",
    "LACCER": "LacCer",
    "GLUCER": "HexCer",
}
_TWO_CHAIN_CLASSES = {
    "PC", "PE", "PS", "PI", "PG", "PA", "DG", "SM", "CER", "HEXCER", "LACCER",
    "PC-O", "PC-P", "PE-O", "PE-P", "PIP", "PGP", "BMP",
}
_FOUR_CHAIN_CLASSES = {"CL"}
_LIPID_HEAD_RE = re.compile(
    r"^\s*(?P<cls>(?:HexCer|LacCer|CerP|AcCa|TAG|DAG|MAG|LPC|LPE|LPS|LPI|LPG|LPA|"
    r"PC|PE|PS|PI|PG|PA|CL|CE|TG|DG|MG|SM|Cer|FA|CAR|Sph|ChE|CoQ)"
    r"(?:[-_\s(]*[OP]-?)?)"
    r"(?:[\s(/_-]*(?P<chains>[^)\[\]]+)\)?)?",
    re.IGNORECASE,
)
_CHAIN_TOKEN_RE = re.compile(r"(?:[OPdtm]-?)?(\d{1,2})\s*:\s*(\d{1,2})(?:;O\d*)?", re.IGNORECASE)


def parse_lipid_terms(name: str) -> set[str]:
    """Extract standardized lipid class, unsaturation, and chain-length terms."""
    cleaned = re.sub(r"\[[^\]]*\][+-]?", "", str(name)).strip()
    if not cleaned:
        return set()
    m = _LIPID_HEAD_RE.match(cleaned)
    if not m:
        return set()
    raw_cls = re.sub(r"[\s(_]+", "", m.group("cls") or "")
    ether = ""
    if raw_cls.upper().endswith(("-O", "-P")):
        ether = raw_cls[-2:].upper()
        raw_cls = raw_cls[:-2]
    elif len(raw_cls) > 2 and raw_cls[-1].upper() in {"O", "P"} and raw_cls[:-1].upper() in {"PC", "PE"}:
        ether = "-" + raw_cls[-1].upper()
        raw_cls = raw_cls[:-1]

    cls_upper = raw_cls.upper()
    cls_norm = _LIPID_CLASS_ALIASES.get(cls_upper)
    if cls_norm is None:
        # Preserve canonical casing for mixed-case headgroups
        canon_map = {
            "CER": "Cer", "HEXCER": "HexCer", "LACCER": "LacCer",
            "CERP": "CerP", "SPH": "Sph", "CHE": "CE", "COQ": "CoQ",
        }
        cls_norm = canon_map.get(cls_upper, cls_upper)
    full_cls = f"{cls_norm}{ether}"

    chain_str = m.group("chains") or cleaned[m.end("cls"):]
    # Detect O-/P- prefix at the start of the chain block e.g. PE O-38:5 or PE(P-18:0/20:4)
    if not ether and re.match(r"^[\s(/]*([OP])-", chain_str, re.IGNORECASE):
        ether_letter = re.match(r"^[\s(/]*([OP])-", chain_str, re.IGNORECASE).group(1).upper()
        ether = f"-{ether_letter}"
        full_cls = f"{cls_norm}{ether}"

    terms = {f"Class:{full_cls}"}
    if ether:
        terms.add(f"Class:{cls_norm}")

    tokens = [(int(c), int(db)) for c, db in _CHAIN_TOKEN_RE.findall(chain_str)]
    if not tokens:
        return terms

    total_db = sum(db for _, db in tokens)
    if total_db == 0:
        terms.add("Unsat:SFA")
    elif total_db == 1:
        terms.add("Unsat:MUFA")
    else:
        terms.add("Unsat:PUFA")

    if len(tokens) > 1 or "/" in chain_str or "_" in chain_str:
        max_c = max(c for c, _ in tokens)
        if any(db >= 4 and c >= 20 for c, db in tokens):
            terms.add("Chain:LC-PUFA")
    else:
        total_c = tokens[0][0]
        base = full_cls.upper()
        if base in _FOUR_CHAIN_CLASSES:
            n_chains = 4
        elif base in _TWO_CHAIN_CLASSES or cls_norm.upper() in _TWO_CHAIN_CLASSES:
            n_chains = 2
        elif base == "TG":
            n_chains = 3
        else:
            n_chains = 1
        max_c = total_c / n_chains

    if max_c >= 22:
        terms.add("Chain:VLCFA (>=22)")
    elif max_c >= 16:
        terms.add("Chain:LCFA (16-21)")
    else:
        terms.add("Chain:SC/MCFA (<16)")
    return terms


def bh_fdr(pvals):
    p = np.asarray(pvals, dtype=float)
    n = len(p)
    if n == 0:
        return p
    order = np.argsort(p)
    ranked = p[order] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(ranked, 0, 1)
    return out


def read_list(path):
    ext = Path(path).suffix.lower()
    if ext in {".tsv", ".csv"}:
        df = read_tsv(path)
        return [str(v).strip() for v in df.iloc[:, 0].dropna()]
    return [l.strip() for l in Path(path).read_text(encoding="utf-8").splitlines() if l.strip()]


def read_mapping(path):
    mp = pd.read_csv(path, sep="\t", header=None, names=["pathway", "compound"],
                     dtype=str)
    mp = mp.apply(lambda s: s.str.strip())
    first = mp.iloc[0].str.lower()
    if first["pathway"] in {"pathway", "pathway_id"} and first["compound"] in {
            "compound", "compound_id"}:
        mp = mp.iloc[1:]
    return mp.dropna()


def _load_lipid_lists(input_path: str, background_path: str | None, fdr_cutoff: float):
    """Load foreground significant lipids and background lipid names."""
    p = Path(input_path)
    ext = p.suffix.lower()
    if ext in {".tsv", ".csv"}:
        df = read_tsv(input_path)
        cols = {str(c).strip().lower(): c for c in df.columns}
        if "feature" in cols and any(k in cols for k in ("fdr", "padj", "significant", "pvalue")):
            feat_col = cols["feature"]
            bg_all = [str(v).strip() for v in df[feat_col].dropna() if str(v).strip()]
            if "fdr" in cols or "padj" in cols:
                fdr_col = cols.get("fdr") or cols["padj"]
                sig_mask = pd.to_numeric(df[fdr_col], errors="coerce") <= fdr_cutoff
                fg = [str(v).strip() for v in df.loc[sig_mask, feat_col].dropna() if str(v).strip()]
            elif "significant" in cols:
                sig_col = cols["significant"]
                sig_mask = df[sig_col].astype(str).str.lower().isin({"true", "1", "yes"})
                fg = [str(v).strip() for v in df.loc[sig_mask, feat_col].dropna() if str(v).strip()]
            else:
                p_col = cols["pvalue"]
                sig_mask = pd.to_numeric(df[p_col], errors="coerce") <= fdr_cutoff
                fg = [str(v).strip() for v in df.loc[sig_mask, feat_col].dropna() if str(v).strip()]
            if background_path:
                bg = read_list(background_path)
            else:
                bg = bg_all
            return fg, bg
    fg = read_list(input_path)
    if not background_path:
        fail("mode=lipid_class with a plain feature list requires --background (or pass univariate-table.tsv)")
    bg = read_list(background_path)
    return fg, bg


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", required=True, choices=["ids", "masses", "lipid_class"])
    ap.add_argument("--input", required=True)
    ap.add_argument("--output_dir", required=True)
    ap.add_argument("--mapping")
    ap.add_argument("--compound_db")
    ap.add_argument("--background")
    ap.add_argument("--ion_mode", choices=["pos", "neg"], default="pos")
    ap.add_argument("--ppm", type=float, default=10.0)
    ap.add_argument("--n_perm", type=int, default=100)
    ap.add_argument("--fdr_cutoff", type=float, default=0.05)
    ap.add_argument("--seed", type=int, default=12345)
    args = ap.parse_args()

    if args.mode in {"ids", "masses"}:
        if not args.mapping:
            fail("--mapping (pathway -> compound TSV) is required for ids and masses modes")
        mp = read_mapping(args.mapping)
        if mp.empty:
            fail("pathway mapping is empty")
        pathways = {p: set(g["compound"]) for p, g in mp.groupby("pathway")}
    else:
        pathways = {}

    if args.mode == "ids":
        ids = read_list(args.input)
        bg = set(mp["compound"])
        hits = set(ids) & bg
        n_unmatched = len(set(ids) - bg)
        N, n = len(bg), len(hits)
        rows = []
        for pname, members in sorted(pathways.items()):
            K = len(members)
            k = len(hits & members)
            p = float(hypergeom.sf(k - 1, N, K, n)) if n and K else 1.0
            rows.append({"pathway": pname, "pathway_size": K, "overlap": k,
                         "overlap_compounds": ";".join(sorted(hits & members)),
                         "pvalue": p})
        n_input = len(ids)
        n_matched = len(hits)
        background_desc = {"kind": "compounds", "n": N}
        extra = {"n_unmatched_ids": n_unmatched}
    elif args.mode == "lipid_class":
        fg_list, bg_list = _load_lipid_lists(args.input, args.background, args.fdr_cutoff)
        bg_unique = list(dict.fromkeys(bg_list))
        fg_unique = [x for x in dict.fromkeys(fg_list) if x in set(bg_unique)]
        if not bg_unique:
            fail("lipid_class background feature list is empty")
        feat_terms = {feat: parse_lipid_terms(feat) for feat in bg_unique}
        if args.mapping:
            mp = read_mapping(args.mapping)
            for term, comp in zip(mp["pathway"], mp["compound"]):
                if comp in feat_terms:
                    feat_terms[comp].add(str(term))
        term_to_feats: dict[str, set[str]] = {}
        for feat, terms in feat_terms.items():
            for t in terms:
                term_to_feats.setdefault(t, set()).add(feat)
        pathways = {t: members for t, members in term_to_feats.items() if len(members) >= 2}
        if not pathways:
            fail("no lipid class/chain terms with >=2 background lipids could be parsed")
        parsed_bg = {f for f, terms in feat_terms.items() if terms}
        hits = set(fg_unique) & parsed_bg
        N, n = len(parsed_bg), len(hits)
        rows = []
        for pname, members in sorted(pathways.items()):
            K = len(members & parsed_bg)
            k = len(hits & members)
            p = float(hypergeom.sf(k - 1, N, K, n)) if n and K else 1.0
            rows.append({
                "pathway": pname,
                "pathway_size": K,
                "overlap": k,
                "overlap_compounds": ";".join(sorted(hits & members)),
                "pvalue": p,
            })
        n_input = len(fg_unique)
        n_matched = len(hits)
        background_desc = {"kind": "lipids", "n": N}
        extra = {
            "fdr_cutoff": args.fdr_cutoff,
            "n_lipids_parsed": N,
            "n_unparsed_background": len(bg_unique) - N,
        }
    else:
        if not args.compound_db or not args.background:
            fail("mode=masses requires --compound_db and --background")
        db = read_tsv(args.compound_db)
        cols = {str(c).strip().lower(): c for c in db.columns}
        if "compound_id" not in cols or "mass" not in cols:
            fail("compound_db needs compound_id and mass columns")
        db_id = db[cols["compound_id"]].astype(str).to_numpy()
        db_mass = pd.to_numeric(db[cols["mass"]], errors="coerce").to_numpy()
        ok = np.isfinite(db_mass)
        db_id, db_mass = db_id[ok], db_mass[ok]
        order = np.argsort(db_mass)
        db_id, db_mass = db_id[order], db_mass[order]
        sig = np.array([float(v) for v in read_list(args.input)])
        bgm = np.array([float(v) for v in read_list(args.background)])
        if len(sig) > len(bgm):
            fail("significant m/z list is larger than the background list")
        deltas = list(ADDUCTS[args.ion_mode].values())

        def candidates(mz):
            found = set()
            for d in deltas:
                target = mz - d
                tol = args.ppm * mz / 1e6
                lo = np.searchsorted(db_mass, target - tol)
                hi = np.searchsorted(db_mass, target + tol)
                found.update(db_id[lo:hi])
            return found

        bg_sets = [candidates(m) for m in bgm]
        sig_sets = [candidates(m) for m in sig]
        hits = set().union(*sig_sets) if sig_sets else set()
        n_matched = sum(1 for s in sig_sets if s)
        k_obs = {p: len(hits & members) for p, members in pathways.items()}
        rng = np.random.default_rng(args.seed)
        counts = {p: 0 for p in pathways}
        for _ in range(args.n_perm):
            idx = rng.choice(len(bgm), size=len(sig), replace=False)
            perm_hits = set()
            for i in idx:
                perm_hits |= bg_sets[i]
            for p, members in pathways.items():
                if len(perm_hits & members) >= k_obs[p]:
                    counts[p] += 1
        rows = []
        for pname, members in sorted(pathways.items()):
            p = (1 + counts[pname]) / (1 + args.n_perm)
            rows.append({"pathway": pname, "pathway_size": len(members),
                         "overlap": k_obs[pname],
                         "overlap_compounds": ";".join(sorted(hits & members)),
                         "pvalue": float(p)})
        n_input = len(sig)
        background_desc = {"kind": "mz_values", "n": len(bgm)}
        extra = {"n_perm": args.n_perm, "seed": args.seed,
                 "ion_mode": args.ion_mode, "ppm": args.ppm,
                 "n_compound_db": len(db_id)}

    table = pd.DataFrame(rows)
    table["fdr"] = bh_fdr(table["pvalue"].to_numpy())
    table["significant"] = table["fdr"] < 0.05
    table = table.sort_values(["pvalue", "pathway"]).reset_index(drop=True)

    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    table_path = out / "pathway-enrichment.tsv"
    table.to_csv(table_path, sep="\t", index=False)

    plt = setup_matplotlib()
    top = table.head(15).iloc[::-1]
    fig, ax = plt.subplots(figsize=(7, max(3, 0.3 * len(top))))
    colors = ["#d62728" if s else "#9aa0a6" for s in top["significant"]]
    with np.errstate(divide="ignore"):
        vals = -np.log10(top["pvalue"].clip(lower=1e-300))
    ax.barh(top["pathway"], vals, color=colors)
    ax.set_xlabel("-log10 p")
    ax.set_title(f"Pathway enrichment ({args.mode})")
    fig.tight_layout()
    fig_path = out / "pathway-barplot.png"
    fig.savefig(fig_path, dpi=150)
    plt.close(fig)

    params = {"mode": args.mode}
    params.update(extra)
    input_files = [args.input]
    if args.mapping:
        input_files.append(args.mapping)
    if args.mode == "masses":
        input_files.extend([args.compound_db, args.background])
    elif args.mode == "lipid_class" and args.background:
        input_files.append(args.background)
    artifacts = [
        write_artifact(table_path, "mb_pathway", "Pathway enrichment table",
                       skill=SKILL,
                       inputs=input_files,
                       parameters=params, shape=table.shape),
        write_artifact(fig_path, "mb_pathway", "Top pathways barplot",
                       skill=SKILL,
                       inputs=input_files,
                       parameters=params),
    ]
    emit({
        "mode": args.mode,
        "input": args.input,
        "n_input": n_input,
        "n_matched_input": n_matched,
        "background": background_desc,
        "n_pathways": len(pathways),
        "n_significant": int(table["significant"].sum()),
        "fdr_threshold": 0.05,
        "top": [{"pathway": r["pathway"], "overlap": int(r["overlap"]),
                 "pvalue": float(r["pvalue"]), "fdr": float(r["fdr"])}
                for _, r in table.head(10).iterrows()],
        **extra,
        "output_dir": str(out),
        "artifacts": artifacts,
    })


if __name__ == "__main__":
    main()