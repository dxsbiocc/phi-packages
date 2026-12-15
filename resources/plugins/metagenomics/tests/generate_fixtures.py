#!/usr/bin/env python3
"""Deterministic fixture generator for metagenomics plugin tests (pure stdlib)."""
from __future__ import annotations
import random
from pathlib import Path

OUT = Path(__file__).resolve().parent / "fixtures"

def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    rng = random.Random(42)

    taxa = [f"Taxon_{i:02d}" for i in range(1, 25)]
    samples = (
        [(f"NEG_{i}", "NegCtrl", "B1", 0.2, True, 0) for i in range(1, 5)]
        + [(f"CTRL_{i}", "Control", "B1" if i <= 4 else "B2", 18.0 + i, False, 40 + i) for i in range(1, 9)]
        + [(f"CASE_{i}", "Case", "B1" if i <= 4 else "B2", 19.0 + i, False, 42 + i) for i in range(1, 9)]
    )
    sids = [s[0] for s in samples]

    m_rows = ["sample_id\tgroup\tbatch\tdna_conc\tis_neg\tage"]
    for sid, grp, b, conc, is_neg, age in samples:
        m_rows.append(f"{sid}\t{grp}\t{b}\t{conc:.1f}\t{'TRUE' if is_neg else 'FALSE'}\t{age}")
    (OUT / "sample_metadata.tsv").write_text("\n".join(m_rows) + "\n")

    t_rows = ["taxon\t" + "\t".join(sids)]
    for ti, tx in enumerate(taxa):
        vals = []
        for sid, grp, b, conc, is_neg, age in samples:
            if is_neg:
                v = rng.randint(50, 180) if ti < 3 else rng.randint(0, 3)
            elif grp == "Case":
                lam = 600 if ti < 6 else (80 if ti < 12 else 220)
                v = max(0, int(rng.gauss(lam, lam * 0.25)))
            else:
                lam = 150 if ti < 6 else (420 if ti < 12 else 220)
                v = max(0, int(rng.gauss(lam, lam * 0.25)))
            vals.append(str(v))
        t_rows.append(tx + "\t" + "\t".join(vals))
    (OUT / "taxa_counts.tsv").write_text("\n".join(t_rows) + "\n")

    # Balanced Newick tree over all 24 taxa
    def build_nwk(names: list[str]) -> str:
        if len(names) == 1:
            return f"{names[0]}:0.15"
        mid = len(names) // 2
        return f"({build_nwk(names[:mid])},{build_nwk(names[mid:])}):0.10"
    (OUT / "asv_tree.nwk").write_text(build_nwk(taxa) + ";\n")

    # HUMAnN3-style pathway table
    bio_sids = [s[0] for s in samples if not s[4]]
    h_rows = ["# Pathway\t" + "\t".join(bio_sids)]
    for p in ["UNMAPPED", "UNINTEGRATED", "PWY-1042: glycolysis", "TCA: TCA cycle", "PWY-5100: pyruvate fermentation"]:
        vals = [f"{rng.uniform(10.0, 200.0):.2f}" for _ in bio_sids]
        h_rows.append(p + "\t" + "\t".join(vals))
    (OUT / "humann_pathways.tsv").write_text("\n".join(h_rows) + "\n")

    # Bracken-style sample reports for mg_merge / mg_inspect
    rep_dir = OUT / "bracken_reports"
    rep_dir.mkdir(exist_ok=True)
    for sid in bio_sids[:4]:
        r_rows = ["name\ttaxonomy_id\ttaxonomy_lvl\tkraken_assigned_reads\tadded_reads\tnew_est_reads\tfraction_total_reads"]
        for ti, tx in enumerate(taxa[:8]):
            cnt = rng.randint(50, 500)
            r_rows.append(f"{tx}\t{1000+ti}\tS\t{cnt}\t10\t{cnt+10}\t{cnt/2000:.4f}")
        (rep_dir / f"{sid}.bracken.tsv").write_text("\n".join(r_rows) + "\n")

    # MAG fixtures (6 bins)
    mags = [f"MAG_{i:02d}" for i in range(1, 7)]
    ck_rows = ["Name\tCompleteness\tContamination\tGenome_Size\tGC_Content"]
    q_rows = ["Assembly\tTotal length\tN50\t# contigs"]
    gt_rows = ["user_genome\tclassification"]
    cov_rows = ["Genome\t" + "\t".join(bio_sids[:4])]
    drep_rows = ["genome,secondary_cluster"]
    qc_rows = ["mag_id\tcompleteness\tcontamination\tquality_tier\tgenome_size\tn50"]
    for idx, m in enumerate(mags):
        comp = round(92.0 - idx * 6.0, 1)
        cont = round(1.2 + idx * 0.8, 1)
        gsize = 2400000 + idx * 250000
        n50 = 45000 + idx * 8000
        tier = "HQ" if comp >= 90 and cont < 5 else "MQ"
        ck_rows.append(f"{m}\t{comp}\t{cont}\t{gsize}\t0.52")
        q_rows.append(f"{m}\t{gsize}\t{n50}\t{40 + idx * 5}")
        gt_rows.append(f"{m}\td__Bacteria;p__Bacillota;c__Clostridia;o__Oscillospirales;f__Ruminococcaceae;g__Genus{idx+1};s__Species{idx+1}")
        cov_rows.append(m + "\t" + "\t".join(f"{rng.uniform(0.5, 25.0):.2f}" for _ in range(4)))
        drep_rows.append(f"{m}.fa,1_{idx+1}")
        qc_rows.append(f"{m}\t{comp}\t{cont}\t{tier}\t{gsize}\t{n50}")
    (OUT / "checkm_summary.tsv").write_text("\n".join(ck_rows) + "\n")
    (OUT / "quast_summary.tsv").write_text("\n".join(q_rows) + "\n")
    (OUT / "gtdbtk_summary.tsv").write_text("\n".join(gt_rows) + "\n")
    (OUT / "coverm_abundance.tsv").write_text("\n".join(cov_rows) + "\n")
    (OUT / "drep_cdb.csv").write_text("\n".join(drep_rows) + "\n")
    (OUT / "mag_qc_table.tsv").write_text("\n".join(qc_rows) + "\n")
    (OUT / "mag_tree.nwk").write_text(build_nwk(mags) + ";\n")

    # eggNOG dir + KO matrix + AMR table
    egg_dir = OUT / "eggnog_dir"
    egg_dir.mkdir(exist_ok=True)
    kos = ["K00001", "K00002", "K00010", "K00134", "K00844", "K01623"]
    for m in mags[:3]:
        er = ["#query\tseed_ortholog\tevalue\tscore\teggNOG_OGs\tmax_annot_lvl\tCOG_category\tDescription\tPreferred_name\tGOs\tEC\tKEGG_ko\tKEGG_Pathway"]
        for k_idx, ko in enumerate(kos):
            er.append(f"{m}_gene{k_idx}\torth{k_idx}\t1e-50\t200\tOG1\tBacteria\tC\tEnzyme\tgene{k_idx}\t-\t1.1.1.1\tko:{ko}\tko00010")
        (egg_dir / f"{m}.emapper.annotations").write_text("\n".join(er) + "\n")

    ko_rows = ["KO\t" + "\t".join(mags)]
    for ko in kos:
        ko_rows.append(ko + "\t" + "\t".join(str(rng.randint(0, 2)) for _ in mags))
    (OUT / "ko_matrix.tsv").write_text("\n".join(ko_rows) + "\n")

    amr_rows = ["mag_id\tgene_symbol\tclass\tsubclass"]
    amr_rows.append("MAG_01\ttetW\tTETRACYCLINE\tTETRACYCLINE")
    amr_rows.append("MAG_02\termB\tMACROLIDE\tMACROLIDE")
    (OUT / "amr_table.tsv").write_text("\n".join(amr_rows) + "\n")

if __name__ == "__main__":
    main()
