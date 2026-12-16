#!/usr/bin/env python3
"""Deterministic fixture generator for bulk-rna-seq plugin tests (pure stdlib)."""
from __future__ import annotations
import math, random
from pathlib import Path

OUT = Path(__file__).resolve().parent / "fixtures"

def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rng = random.Random(42)

    genes = [f"GENE{i:03d}" for i in range(1, 61)]
    samples = [
        (f"CTRL_{i}", "Control", "B1" if i <= 3 else "B2", (i - 1) % 3 * 6, 40 + i)
        for i in range(1, 7)
    ] + [
        (f"CASE_{i}", "Case", "B1" if i <= 3 else "B2", (i - 1) % 3 * 6, 42 + i)
        for i in range(1, 7)
    ]
    sids = [s[0] for s in samples]

    m_rows = ["sample_id\tgroup\tbatch\ttime\tage"]
    for sid, grp, b, t, age in samples:
        m_rows.append(f"{sid}\t{grp}\t{b}\t{t}\t{age}")
    (OUT / "sample_metadata.tsv").write_text("\n".join(m_rows) + "\n")

    # Raw count matrix (60 genes x 12 samples) + log2 expression matrix
    c_rows = ["gene\t" + "\t".join(sids)]
    e_rows = ["gene\t" + "\t".join(sids)]
    de_rows = ["gene\tlog2FoldChange\tpvalue\tpadj\tstat"]
    de2_rows = ["gene\tlog2FoldChange\tpvalue\tpadj\tstat"]
    for gi, g in enumerate(genes):
        c_vals, e_vals = [], []
        for sid, grp, b, t, age in samples:
            base = 200 if gi < 15 else (150 if gi < 30 else 100)
            b_eff = 1.25 if b == "B2" else 1.0
            if grp == "Case":
                fc = 3.2 if gi < 10 else (0.35 if gi < 20 else 1.0)
            else:
                fc = 1.0
            cnt = max(5, int(rng.gauss(base * fc * b_eff, base * 0.15)))
            c_vals.append(str(cnt))
            e_vals.append(f"{math.log2(cnt + 1.0):.3f}")
        c_rows.append(g + "\t" + "\t".join(c_vals))
        e_rows.append(g + "\t" + "\t".join(e_vals))
        lfc = 1.7 if gi < 10 else (-1.5 if gi < 20 else round(rng.gauss(0, 0.2), 3))
        pv = 1e-5 * (gi + 1) if gi < 20 else round(rng.uniform(0.1, 0.9), 4)
        padj = min(1.0, pv * 3.0)
        stat = round(lfc * (4.0 if gi < 20 else 0.6), 3)
        de_rows.append(f"{g}\t{lfc:.3f}\t{pv:.6g}\t{padj:.6g}\t{stat}")
        de2_rows.append(f"{g}\t{lfc * 0.85:.3f}\t{pv:.6g}\t{padj:.6g}\t{stat * 0.9:.3f}")
    (OUT / "counts_matrix.tsv").write_text("\n".join(c_rows) + "\n")
    (OUT / "expr_matrix.tsv").write_text("\n".join(e_rows) + "\n")
    (OUT / "de_table.tsv").write_text("\n".join(de_rows) + "\n")
    (OUT / "de_table_other.tsv").write_text("\n".join(de2_rows) + "\n")

    # GMT pathways
    gmt = [
        "PATHWAY_UP\tUp-regulated set\t" + "\t".join(genes[:15]),
        "PATHWAY_DOWN\tDown-regulated set\t" + "\t".join(genes[15:30]),
        "PATHWAY_IMMUNE\tImmune response\t" + "\t".join(genes[5:20]),
        "PATHWAY_METAB\tMetabolism\t" + "\t".join(genes[30:45]),
    ]
    (OUT / "pathways.gmt").write_text("\n".join(gmt) + "\n")

    # TF regulon network
    tf_rows = ["source\ttarget\tmor"]
    for tf, start in [("TF_ALPHA", 0), ("TF_BETA", 10), ("TF_GAMMA", 20)]:
        for g in genes[start:start + 12]:
            tf_rows.append(f"{tf}\t{g}\t{1 if start == 0 else -1}")
    (OUT / "tf_network.tsv").write_text("\n".join(tf_rows) + "\n")

    # rMATS-style splicing table
    sp_rows = ["ID\tGeneID\tgeneSymbol\tIncLevelDifference\tPValue\tFDR"]
    for i in range(12):
        dpsi = round(0.25 if i < 4 else (-0.22 if i < 7 else 0.02), 3)
        fdr = 0.005 if i < 7 else 0.45
        sp_rows.append(f"{i+1}\tENSG000{i+1:04d}\t{genes[i]}\t{dpsi}\t{fdr/2:.4f}\t{fdr}")
    (OUT / "rmats_se.tsv").write_text("\n".join(sp_rows) + "\n")

    # Stemness weights
    st_rows = ["gene\tweight"]
    for i, g in enumerate(genes[:20]):
        st_rows.append(f"{g}\t{round(rng.uniform(-0.5, 0.8), 4)}")
    (OUT / "stemness_weights.tsv").write_text("\n".join(st_rows) + "\n")

    # TME signature matrix
    tme_rows = ["gene\tT_cell\tMacrophage\tB_cell"]
    for i, g in enumerate(genes[:24]):
        tme_rows.append(
            f"{g}\t{50.0 if i < 8 else 5.0}\t{50.0 if 8 <= i < 16 else 5.0}\t{50.0 if 16 <= i < 24 else 5.0}"
        )
    (OUT / "tme_signatures.tsv").write_text("\n".join(tme_rows) + "\n")

    # ID mapping table
    id_rows = ["ensembl_id\tsymbol"]
    for i, g in enumerate(genes):
        id_rows.append(f"ENSG{i+1:011d}\t{g}")
    (OUT / "id_mapping.tsv").write_text("\n".join(id_rows) + "\n")
    ens_rows = ["gene\t" + "\t".join(sids)]
    for i in range(len(genes)):
        vals = [str(rng.randint(20, 400)) for _ in sids]
        ens_rows.append(f"ENSG{i+1:011d}\t" + "\t".join(vals))
    (OUT / "ensembl_counts.tsv").write_text("\n".join(ens_rows) + "\n")

    # Salmon quant_dir + tx2gene.tsv
    qdir = OUT / "quant_dir"
    tx2g = ["TXNAME\tGENEID"]
    for i, g in enumerate(genes[:15]):
        tx2g.append(f"ENST{i+1:011d}\t{g}")
    (OUT / "tx2gene.tsv").write_text("\n".join(tx2g) + "\n")
    for sid in ["CTRL_1", "CASE_1"]:
        sdir = qdir / sid
        sdir.mkdir(parents=True, exist_ok=True)
        qrows = ["Name\tLength\tEffectiveLength\tTPM\tNumReads"]
        for i in range(15):
            reads = rng.randint(50, 500)
            qrows.append(f"ENST{i+1:011d}\t1500\t1300\t{reads/10:.2f}\t{reads:.1f}")
        (sdir / "quant.sf").write_text("\n".join(qrows) + "\n")

    # Minimal GEO series matrix + platform table
    geo_mat = [
        "!Series_title\t\"Test GEO Series\"",
        "!Series_geo_accession\t\"GSE99999\"",
        "!Series_summary\t\"Synthetic GEO series matrix for testing\"",
        "!Series_contact_name\t\"Test,,Author\"",
        "!Series_platform_id\t\"GPL999\"",
        "!Sample_geo_accession\t\"GSM1\"\t\"GSM2\"\t\"GSM3\"\t\"GSM4\"",
        "!Sample_title\t\"Ctrl_1\"\t\"Ctrl_2\"\t\"Case_1\"\t\"Case_2\"",
        "!series_matrix_table_begin",
        "\"ID_REF\"\t\"GSM1\"\t\"GSM2\"\t\"GSM3\"\t\"GSM4\"",
    ]
    plat_rows = ["ID\tGene Symbol"]
    for i in range(10):
        pid = f"PROBE_{i+1:03d}"
        geo_mat.append(f"\"{pid}\"\t{rng.uniform(5,10):.2f}\t{rng.uniform(5,10):.2f}\t{rng.uniform(6,11):.2f}\t{rng.uniform(6,11):.2f}")
        plat_rows.append(f"{pid}\t{genes[i]}")
    geo_mat.append("!series_matrix_table_end")
    (OUT / "geo_series_matrix.txt").write_text("\n".join(geo_mat) + "\n")
    (OUT / "geo_platform.tsv").write_text("\n".join(plat_rows) + "\n")

if __name__ == "__main__":
    main()
