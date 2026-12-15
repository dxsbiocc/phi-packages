#!/usr/bin/env python3
"""Generate realistic sample fixtures for molecular-cloning plugin tests."""
from __future__ import annotations
from pathlib import Path

FX = Path(__file__).resolve().parent / "fixtures"

def main() -> None:
    FX.mkdir(parents=True, exist_ok=True)
    gfp = "ATGGTGAGCAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAAACGGCCACAAGTTCAGCGTGTCCGGCGAGGGCGAGGGCGATGCCACCTACGGCAAGCTGACCCTGAAGTTCATCTGCACCACCGGCAAGCTGCCCGTGCCCTGGCCCACCCTCGTGACCACCCTGACCTACGGCGTGCAGTGCTTCAGCCGCTACCCCGACCACATGAAGCAGCACGACTTCTTCAAGTCCGCCATGCCCGAAGGCTACGTCCAGGAGCGCACCATCTTCTTCAAGGACGACGGCAACTACAAGACCCGCGCCGAGGTGAAGTTCGAGGGCGACACCCTGGTGAACCGCATCGAGCTGAAGGGCATCGACTTCAAGGAGGACGGCAACATCCTGGGGCACAAGCTGGAGTACAACTACAACAGCCACAACGTCTATATCATGGCCGACAAGCAGAAGAACGGCATCAAGGTGAACTTCAAGATCCGCCACAACATCGAGGACGGCAGCGTGCAGCTCGCCGACCACTACCAGCAGAACACCCCCATCGGCGACGGCCCCGTGCTGCTGCCCGACAACCACTACCTGAGCACCCAGTCCGCCCTGAGCAAAGACCCCAACGAGAAGCGCGATCACATGGTCCTGCTGGAGTTCGTGACCGCCGCCGGGATCACTCTCGGCATGGACGAGCTGTACAAGTAA"
    (FX / "template_gfp.fa").write_text(f">EGFP_CDS\n{gfp}\n", encoding="utf-8")
    (FX / "protein_egfp.fa").write_text(">EGFP\nMVSKGEELFTGVVPILVELDGDVNGHKFSVSGEGEGDATYGKLTLKFICTTGKLPVPWPTLVTTLTYGVQCFSRYPDHMKQHDFFKSAMPEGYVQERTIFFKDDGNYKTRAEVKFEGDTLVNRIELKGIDFKEDGNILGHKLEYNYNSHNVYIMADKQKNGIKVNFKIRHNIEDGSVQLADHYQQNTPIGDGPVLLPDNHYLSTQSALSKDPNEKRDHMVLLEFVTAAGITLGMDELYK*\n", encoding="utf-8")
    (FX / "gibson_fragments.fa").write_text(f">frag1\n{gfp[:260]}\n>frag2\n{gfp[235:500]}\n>frag3\n{gfp[475:]}\n", encoding="utf-8")
    plasmid = "GAATTC" + gfp[:350] + "GGATCC" + gfp[350:] + "AAGCTTAAGCTTCTCGAG" + "ATGCGTACGTAGCTAGCTAG" * 20
    (FX / "construct_plasmid.fa").write_text(f">pEGFP_Test\n{plasmid}\n", encoding="utf-8")
    amp = gfp[:120]
    (FX / "amplicon.fa").write_text(f">EGFP_amp\n{amp}\n", encoding="utf-8")
    del_read = amp[:55] + amp[59:]
    reads_fq = [f"@read_{i:02d}\n{amp if i < 10 else del_read}\n+\n{'I'*(len(amp) if i < 10 else len(del_read))}\n" for i in range(15)]
    (FX / "amplicon_reads.fq").write_text("".join(reads_fq), encoding="utf-8")
    (FX / "sanger_trace.fq").write_text(f"@sanger_fwd\n{gfp[:300]}\n+\n{'I'*300}\n", encoding="utf-8")

if __name__ == "__main__":
    main()
