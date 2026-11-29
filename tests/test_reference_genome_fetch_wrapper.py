import csv
import gzip
import hashlib
import importlib.util
import json
import subprocess
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path


REPO_ROOT = Path(__file__).resolve().parents[1]
SCRIPT_PATH = (
    REPO_ROOT
    / "resources/wrappers/modules/local/reference_genome_fetch/bin/prepare_reference_genome.py"
)


def _load_script_module():
    spec = importlib.util.spec_from_file_location("prepare_reference_genome", SCRIPT_PATH)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod


def _md5_bytes(data: bytes) -> str:
    return hashlib.md5(data).hexdigest()


class TestReferenceGenomeFetchWrapper(unittest.TestCase):
    def test_01_hg38_gencode_preset_via_file_url_fai_offsets_and_tx2gene(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            mirror_dir = tmp_path / "gencode_mirror"
            mirror_dir.mkdir()
            outdir = tmp_path / "out_hg38"

            seq_chr1 = ("ACTG" * 20) + "GGG"  # 83 bp (spans 2 lines at wrap=60)
            seq_chrM = "GATTACA" * 5         # 35 bp (single line)
            seq_patch = "NNNN" * 5

            fasta_text = (
                f">chr1 primary chromosome 1\n{seq_chr1[:40]}\n{seq_chr1[40:]}\n"
                f">chrM mitochondrion\n{seq_chrM}\n"
                f">HG1234_PATCH alternate locus PATCH\n{seq_patch}\n"
            )
            gtf_text = (
                "##description: test hg38\n"
                'chr1\tHAVANA\tgene\t1\t80\t.\t+\t.\tgene_id "ENSG000001.1"; gene_name "TP53"; gene_type "protein_coding";\n'
                'chr1\tHAVANA\texon\t1\t40\t.\t+\t.\tgene_id "ENSG000001.1"; transcript_id "ENST000001.1"; gene_name "TP53"; gene_type "protein_coding";\n'
                'chrM\tHAVANA\tgene\t1\t35\t.\t+\t.\tgene_id "ENSG000002.1"; gene_name "MT-CO1"; gene_type "protein_coding";\n'
                'chrM\tHAVANA\texon\t1\t35\t.\t+\t.\tgene_id "ENSG000002.1"; transcript_id ""; gene_name "MT-CO1"; gene_type "protein_coding";\n'
                'HG1234_PATCH\tHAVANA\texon\t1\t20\t.\t+\t.\tgene_id "ENSG999999.1"; transcript_id "ENST999999.1";\n'
            )

            fa_gz_bytes = gzip.compress(fasta_text.encode("utf-8"))
            gtf_gz_bytes = gzip.compress(gtf_text.encode("utf-8"))

            fa_name = "GRCh38.primary_assembly.genome.fa.gz"
            gtf_name = "gencode.v47.primary_assembly.annotation.gtf.gz"
            (mirror_dir / fa_name).write_bytes(fa_gz_bytes)
            (mirror_dir / gtf_name).write_bytes(gtf_gz_bytes)
            (mirror_dir / "MD5SUMS").write_text(
                f"{_md5_bytes(fa_gz_bytes)}  {fa_name}\n"
                f"{_md5_bytes(gtf_gz_bytes)}  {gtf_name}\n",
                encoding="utf-8",
            )

            subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(SCRIPT_PATH),
                    "--outdir",
                    str(outdir),
                    "--preset",
                    "hg38",
                    "--chr_style",
                    "auto",
                    "--gencode_base_url",
                    mirror_dir.as_uri(),
                ],
                check=True,
            )

            fa_bytes = (outdir / "genome.fa").read_bytes()
            fai_rows = [
                ln.split("\t")
                for ln in (outdir / "genome.fa.fai").read_text(encoding="utf-8").splitlines()
                if ln.strip()
            ]
            self.assertEqual([r[0] for r in fai_rows], ["chr1", "chrM"])
            # Exact samtools .fai byte-offset verification by seeking into genome.fa
            expected_seqs = {"chr1": seq_chr1, "chrM": seq_chrM}
            for name, length_s, offset_s, linebases_s, linewidth_s in fai_rows:
                length = int(length_s)
                offset = int(offset_s)
                linebases = int(linebases_s)
                linewidth = int(linewidth_s)
                seq_raw = fa_bytes[offset:]
                collected = bytearray()
                pos = 0
                while len(collected) < length:
                    take = min(linebases, length - len(collected))
                    collected.extend(seq_raw[pos : pos + take])
                    pos += linewidth
                self.assertEqual(collected.decode("ascii"), expected_seqs[name])

            sizes = dict(
                ln.split("\t")
                for ln in (outdir / "chrom.sizes").read_text(encoding="utf-8").splitlines()
            )
            self.assertEqual(sizes, {"chr1": "83", "chrM": "35"})

            gtf_lines = [
                ln
                for ln in (outdir / "genes.gtf").read_text(encoding="utf-8").splitlines()
                if ln and not ln.startswith("#")
            ]
            self.assertEqual(len(gtf_lines), 4)
            self.assertTrue(any('transcript_id "ENSG000002.1.tx"' in ln for ln in gtf_lines))

            with (outdir / "tx2gene.tsv").open("r", encoding="utf-8") as fh:
                tx_rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(
                {r["transcript_id"]: r["gene_id"] for r in tx_rows},
                {"ENST000001.1": "ENSG000001.1", "ENSG000002.1.tx": "ENSG000002.1"},
            )

            manifest = json.loads((outdir / "reference_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(manifest["source"], "gencode")
            self.assertEqual(manifest["preset"], "hg38")
            self.assertEqual(manifest["phi_bundled_blacklist"], "hg38")
            self.assertEqual(manifest["mito_chrom"], "chrM")
            self.assertEqual(manifest["mito_gene_prefix"], "MT-")
            self.assertEqual(manifest["n_dropped_orphan_features"], 1)
            self.assertEqual(manifest["n_repaired_empty_transcript_ids"], 1)

    def test_02_mm10_ensembl_style_renaming(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            mirror_dir = tmp_path / "mm10_mirror"
            mirror_dir.mkdir()
            outdir = tmp_path / "out_mm10"

            fasta_text = ">chr1 chromosome 1\nACGTACGT\n>chrM mitochondrion\nTTTTAAAA\n"
            gtf_text = (
                'chr1\tHAVANA\texon\t1\t8\t.\t+\t.\tgene_id "ENSMUSG0001"; transcript_id "ENSMUST0001"; gene_name "Gnai3";\n'
                'chrM\tHAVANA\tgene\t1\t8\t.\t+\t.\tgene_id "ENSMUSG0002"; gene_name "mt-Co1";\n'
            )
            fa_gz = gzip.compress(fasta_text.encode("utf-8"))
            gtf_gz = gzip.compress(gtf_text.encode("utf-8"))
            fa_name = "GRCm38.primary_assembly.genome.fa.gz"
            gtf_name = "gencode.vM25.primary_assembly.annotation.gtf.gz"
            (mirror_dir / fa_name).write_bytes(fa_gz)
            (mirror_dir / gtf_name).write_bytes(gtf_gz)
            (mirror_dir / "MD5SUMS").write_text(
                f"{_md5_bytes(fa_gz)}  {fa_name}\n{_md5_bytes(gtf_gz)}  {gtf_name}\n",
                encoding="utf-8",
            )

            subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(SCRIPT_PATH),
                    "--outdir",
                    str(outdir),
                    "--preset",
                    "mm10",
                    "--chr_style",
                    "ensembl",
                    "--gencode_base_url",
                    mirror_dir.as_uri(),
                ],
                check=True,
            )

            sizes = dict(
                ln.split("\t")
                for ln in (outdir / "chrom.sizes").read_text(encoding="utf-8").splitlines()
            )
            self.assertEqual(sizes, {"1": "8", "MT": "8"})
            gtf_seqs = [
                ln.split("\t")[0]
                for ln in (outdir / "genes.gtf").read_text(encoding="utf-8").splitlines()
                if ln and not ln.startswith("#")
            ]
            self.assertEqual(gtf_seqs, ["1", "MT"])
            manifest = json.loads((outdir / "reference_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(manifest["phi_bundled_blacklist"], "mm10")
            self.assertEqual(manifest["mito_chrom"], "MT")
            self.assertEqual(manifest["mito_gene_prefix"], "mt-")

    def test_03_ncbi_zip_refseq_and_ucsc_modes_plus_md5_guard(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            acc = "GCF_000002035.6"
            zip_path = tmp_path / "zebrafish.zip"
            prefix = f"ncbi_dataset/data/{acc}"

            fna_bytes = (
                ">NC_007112.7 Danio rerio chromosome 1\nACGTACGTACGT\n"
                ">NC_002333.2 Danio rerio mitochondrion\nGGGGCCCC\n"
                ">NW_018394918.1 alt scaffold\nAAAA\n"
            ).encode("utf-8")
            gtf_bytes = (
                'NC_007112.7\tGnomon\texon\t1\t12\t.\t+\t.\tgene_id "tp53"; transcript_id "NM_131327.2"; gene "tp53"; gene_biotype "protein_coding";\n'
                'NC_002333.2\tRefSeq\texon\t1\t8\t.\t+\t.\tgene_id "trna1"; transcript_id ""; gene "mt-TrnF"; gene_biotype "tRNA";\n'
                'NW_018394918.1\tGnomon\texon\t1\t4\t.\t+\t.\tgene_id "altg"; transcript_id "XM_999";\n'
            ).encode("utf-8")
            seq_rep_bytes = "\n".join(
                [
                    json.dumps(
                        {
                            "refseqAccession": "NC_007112.7",
                            "genbankAccession": "CM002885.2",
                            "chrName": "1",
                            "ucscStyleName": "chr1",
                            "role": "assembled-molecule",
                            "assignedMoleculeLocationType": "Chromosome",
                        }
                    ),
                    json.dumps(
                        {
                            "refseqAccession": "NC_002333.2",
                            "genbankAccession": "AC024175.3",
                            "chrName": "MT",
                            "ucscStyleName": "chrM",
                            "role": "assembled-molecule",
                            "assignedMoleculeLocationType": "Mitochondrion",
                        }
                    ),
                    json.dumps(
                        {
                            "refseqAccession": "NW_018394918.1",
                            "chrName": "1",
                            "role": "alt-scaffold",
                            "assignedMoleculeLocationType": "Chromosome",
                        }
                    ),
                ]
            ).encode("utf-8")
            asm_rep_bytes = (
                json.dumps(
                    {
                        "accession": acc,
                        "organism": {"organism_name": "Danio rerio", "tax_id": 7955},
                        "assembly_info": {
                            "assembly_name": "GRCz11",
                            "refseq_category": "reference genome",
                            "assembly_level": "Chromosome",
                        },
                        "annotation_info": {"name": "GCF_000002035.6-RS_2024_08"},
                    }
                )
                + "\n"
            ).encode("utf-8")

            md5_lines = (
                f"{_md5_bytes(fna_bytes)}  {prefix}/{acc}_GRCz11_genomic.fna\n"
                f"{_md5_bytes(gtf_bytes)}  {prefix}/genomic.gtf\n"
                f"{_md5_bytes(seq_rep_bytes)}  {prefix}/sequence_report.jsonl\n"
                f"{_md5_bytes(asm_rep_bytes)}  ncbi_dataset/data/assembly_data_report.jsonl\n"
            ).encode("utf-8")

            with zipfile.ZipFile(zip_path, "w") as zf:
                zf.writestr(f"{prefix}/{acc}_GRCz11_genomic.fna", fna_bytes)
                zf.writestr(f"{prefix}/genomic.gtf", gtf_bytes)
                zf.writestr(f"{prefix}/sequence_report.jsonl", seq_rep_bytes)
                zf.writestr("ncbi_dataset/data/assembly_data_report.jsonl", asm_rep_bytes)
                zf.writestr("md5sum.txt", md5_lines)

            # 1) auto -> refseq names kept, alt-scaffold dropped, empty tx_id repaired
            out_refseq = tmp_path / "out_refseq"
            subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(SCRIPT_PATH),
                    "--outdir",
                    str(out_refseq),
                    "--preset",
                    "none",
                    "--ncbi_query",
                    "Danio rerio",
                    "--chr_style",
                    "auto",
                    "--local_archive",
                    str(zip_path),
                ],
                check=True,
            )
            ref_sizes = dict(
                ln.split("\t")
                for ln in (out_refseq / "chrom.sizes").read_text(encoding="utf-8").splitlines()
            )
            self.assertEqual(ref_sizes, {"NC_007112.7": "12", "NC_002333.2": "8"})
            gtf_rows = (out_refseq / "genes.gtf").read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(gtf_rows), 2)
            self.assertIn('transcript_id "trna1.tx"', gtf_rows[1])

            # 2) ucsc -> sequence_report.jsonl renames NC_* -> chr1 / chrM consistently
            out_ucsc = tmp_path / "out_ucsc"
            subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(SCRIPT_PATH),
                    "--outdir",
                    str(out_ucsc),
                    "--preset",
                    "none",
                    "--ncbi_query",
                    "Danio rerio",
                    "--chr_style",
                    "ucsc",
                    "--local_archive",
                    str(zip_path),
                ],
                check=True,
            )
            ucsc_sizes = dict(
                ln.split("\t")
                for ln in (out_ucsc / "chrom.sizes").read_text(encoding="utf-8").splitlines()
            )
            self.assertEqual(ucsc_sizes, {"chr1": "12", "chrM": "8"})
            ucsc_gtf_seqs = [
                ln.split("\t")[0]
                for ln in (out_ucsc / "genes.gtf").read_text(encoding="utf-8").splitlines()
            ]
            self.assertEqual(ucsc_gtf_seqs, ["chr1", "chrM"])
            manifest = json.loads((out_ucsc / "reference_manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(manifest["species"], "Danio rerio")
            self.assertEqual(manifest["mito_chrom"], "chrM")

            # 3) Tampered MD5 inside md5sum.txt must abort cleanly
            bad_zip = tmp_path / "bad_md5.zip"
            with zipfile.ZipFile(bad_zip, "w") as zf:
                zf.writestr(f"{prefix}/{acc}_GRCz11_genomic.fna", fna_bytes)
                zf.writestr("ncbi_dataset/data/assembly_data_report.jsonl", asm_rep_bytes)
                zf.writestr("md5sum.txt", f"00000000000000000000000000000000  {prefix}/{acc}_GRCz11_genomic.fna\n")
            bad_res = subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(SCRIPT_PATH),
                    "--outdir",
                    str(tmp_path / "out_bad"),
                    "--preset",
                    "none",
                    "--ncbi_query",
                    acc,
                    "--local_archive",
                    str(bad_zip),
                ],
                capture_output=True,
                text=True,
            )
            self.assertNotEqual(bad_res.returncode, 0)
            self.assertIn("MD5 mismatch", bad_res.stderr)

    def test_04_gff3_only_conversion_and_unannotated_gca_fallback(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)

            # GFF3-only NCBI archive -> must synthesize genes.gtf & tx2gene.tsv + keep genes.gff3
            gff_zip = tmp_path / "gff_only.zip"
            acc = "GCF_000001735.4"
            pref = f"ncbi_dataset/data/{acc}"
            fna = b">NC_003070.9 chromosome 1\nATGCATGCATGC\n"
            gff = (
                "##gff-version 3\n"
                "NC_003070.9\tRefSeq\tgene\t1\t12\t.\t+\t.\tID=gene-AT1G01010;Name=NAC001;gene=AT1G01010;gene_biotype=protein_coding\n"
                "NC_003070.9\tRefSeq\tmRNA\t1\t12\t.\t+\t.\tID=rna-NM_100001.1;Parent=gene-AT1G01010;transcript_id=NM_100001.1\n"
                "NC_003070.9\tRefSeq\texon\t1\t12\t.\t+\t.\tID=exon-1;Parent=rna-NM_100001.1\n"
            ).encode("utf-8")
            seq_rep = json.dumps(
                {
                    "refseqAccession": "NC_003070.9",
                    "chrName": "1",
                    "ucscStyleName": "chr1",
                    "role": "assembled-molecule",
                    "assignedMoleculeLocationType": "Chromosome",
                }
            ).encode("utf-8")
            asm_rep = json.dumps(
                {
                    "accession": acc,
                    "organism": {"organism_name": "Arabidopsis thaliana", "tax_id": 3702},
                    "assembly_info": {"assembly_name": "TAIR10.1"},
                    "annotation_info": {"name": "Araport11"},
                }
            ).encode("utf-8")
            with zipfile.ZipFile(gff_zip, "w") as zf:
                zf.writestr(f"{pref}/{acc}_genomic.fna", fna)
                zf.writestr(f"{pref}/genomic.gff", gff)
                zf.writestr(f"{pref}/sequence_report.jsonl", seq_rep)
                zf.writestr("ncbi_dataset/data/assembly_data_report.jsonl", asm_rep)

            out_gff = tmp_path / "out_gff"
            subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(SCRIPT_PATH),
                    "--outdir",
                    str(out_gff),
                    "--preset",
                    "none",
                    "--ncbi_query",
                    "3702",
                    "--chr_style",
                    "ensembl",
                    "--local_archive",
                    str(gff_zip),
                ],
                check=True,
            )
            self.assertTrue((out_gff / "genes.gff3").is_file())
            self.assertTrue((out_gff / "genes.gtf").is_file())
            with (out_gff / "tx2gene.tsv").open("r", encoding="utf-8") as fh:
                tx_rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(len(tx_rows), 1)
            self.assertEqual(tx_rows[0]["transcript_id"], "NM_100001.1")
            self.assertEqual(tx_rows[0]["gene_id"], "AT1G01010")

            # Unannotated GCA archive -> FASTA + FAI + chrom.sizes present, has_annotation=false
            unannot_zip = tmp_path / "unannotated.zip"
            acc_u = "GCA_999999999.1"
            pref_u = f"ncbi_dataset/data/{acc_u}"
            with zipfile.ZipFile(unannot_zip, "w") as zf:
                zf.writestr(f"{pref_u}/{acc_u}_genomic.fna", b">JAA001.1 contig1\nACGTACGT\n")
                zf.writestr(
                    "ncbi_dataset/data/assembly_data_report.jsonl",
                    json.dumps({"accession": acc_u, "organism": {"organism_name": "NonModel sp."}}),
                )

            out_unannot = tmp_path / "out_unannot"
            subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(SCRIPT_PATH),
                    "--outdir",
                    str(out_unannot),
                    "--preset",
                    "none",
                    "--ncbi_query",
                    acc_u,
                    "--local_archive",
                    str(unannot_zip),
                ],
                check=True,
            )
            self.assertTrue((out_unannot / "genome.fa.fai").is_file())
            self.assertFalse((out_unannot / "genes.gtf").exists())
            manifest_u = json.loads((out_unannot / "reference_manifest.json").read_text(encoding="utf-8"))
            self.assertFalse(manifest_u["has_annotation"])

    def test_05_select_best_ncbi_assembly_ranking(self):
        mod = _load_script_module()
        reports = [
            {
                "accession": "GCA_000001.1",
                "assembly_info": {"refseq_category": "reference genome", "assembly_level": "Chromosome"},
                "annotation_info": {"name": "GenBank"},
                "assembly_stats": {"contig_n50": 5000000},
            },
            {
                "accession": "GCF_000002.1",
                "assembly_info": {"refseq_category": "representative genome", "assembly_level": "Scaffold"},
                "annotation_info": {},
                "assembly_stats": {"contig_n50": 100000},
            },
            {
                "accession": "GCF_000003.2",
                "assembly_info": {"refseq_category": "reference genome", "assembly_level": "Chromosome"},
                "annotation_info": {"name": "RefSeq"},
                "assembly_stats": {"contig_n50": 2000000},
            },
        ]
        best = mod.select_best_ncbi_assembly(reports, assembly_source="refseq_preferred")
        self.assertEqual(best["accession"], "GCF_000003.2")
        gb_best = mod.select_best_ncbi_assembly(reports, assembly_source="genbank")
        self.assertEqual(gb_best["accession"], "GCA_000001.1")


if __name__ == "__main__":
    unittest.main()
