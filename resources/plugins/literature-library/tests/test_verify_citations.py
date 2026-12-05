#!/usr/bin/env python3
"""Offline unit tests for lit_verify_citations (four-source verification + SQLite cache)."""
from __future__ import annotations

import json
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPTS_DIR = Path(__file__).resolve().parents[1] / "skills/manage-library/scripts"
if str(SCRIPTS_DIR) not in sys.path:
    sys.path.insert(0, str(SCRIPTS_DIR))

import verify_citations as vc  # noqa: E402


class TestVerifyCitations(unittest.TestCase):
    def test_all_five_statuses_cache_hit_and_non_mutation(self) -> None:
        bib_content = (
            "@article{smith2024valid,\n"
            "  author = {Smith, Jane and Doe, John},\n"
            "  title = {Single-Cell Atlas of Human Immune Memory},\n"
            "  year = {2024},\n"
            "  doi = {10.1038/s41586-024-00001-1}\n"
            "}\n\n"
            "@article{jones2024mismatch,\n"
            "  author = {Jones, Bob},\n"
            "  title = {Completely Unrelated Fabricated Title About Mars},\n"
            "  year = {2024},\n"
            "  doi = {10.1038/s41586-024-00002-2}\n"
            "}\n\n"
            "@misc{lee2024preprint,\n"
            "  author = {Lee, Alice},\n"
            "  title = {Spatial Transcriptomics Benchmark Suite},\n"
            "  year = {2024},\n"
            "  doi = {10.1101/2024.01.01.573001}\n"
            "}\n\n"
            "@article{ghost2025fake,\n"
            "  author = {Ghost, Zero},\n"
            "  title = {Nonexistent Phantom Paper},\n"
            "  year = {2025},\n"
            "  doi = {10.9999/fake.2025.99999}\n"
            "}\n"
        )

        calls: list[tuple[str, str]] = []

        def mock_fetcher(source: str, ref: dict) -> dict:
            doi = ref.get("doi", "")
            calls.append((source, doi))
            if doi == "10.1038/s41586-024-00001-1" and source == "crossref":
                return {
                    "ok": True,
                    "found": True,
                    "not_found": False,
                    "title": "Single-cell atlas of human immune memory",
                    "first_author": "smith",
                    "doi": doi,
                    "venue": "Nature",
                    "is_preprint": False,
                }
            if doi == "10.1038/s41586-024-00002-2" and source == "crossref":
                return {
                    "ok": True,
                    "found": True,
                    "not_found": False,
                    "title": "Deep Sea Hydrothermal Vent Microbiology",
                    "first_author": "jones",
                    "doi": doi,
                    "venue": "Nature",
                    "is_preprint": False,
                }
            if doi == "10.1101/2024.01.01.573001" and source == "crossref":
                return {
                    "ok": True,
                    "found": True,
                    "not_found": False,
                    "title": "Spatial Transcriptomics Benchmark Suite",
                    "first_author": "lee",
                    "doi": doi,
                    "venue": "bioRxiv",
                    "is_preprint": True,
                    "published_doi": "10.1038/s41592-025-01234-5",
                    "published_venue": "Nature Methods",
                }
            if doi == "10.9999/fake.2025.99999":
                return {"ok": True, "found": False, "not_found": True}
            return {"ok": True, "found": False, "not_found": False}

        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            bib_path = tdir / "refs.bib"
            bib_path.write_text(bib_content, encoding="utf-8")
            original_bytes = bib_path.read_bytes()
            audit_json = tdir / "qc" / "citation_audit.json"

            # First run: hits mock_fetcher and populates SQLite cache
            report1 = vc.run_verification(
                project_root=tdir,
                input_path=bib_path,
                sources=["crossref", "openalex"],
                offline=False,
                audit_output=audit_json,
                fetcher=mock_fetcher,
            )
            self.assertTrue(report1["ok"])
            self.assertEqual(report1["total_references"], 4)
            by_key = {r["cite_key"]: r for r in report1["results"]}
            self.assertEqual(by_key["smith2024valid"]["status"], "VERIFIED")
            self.assertEqual(by_key["jones2024mismatch"]["status"], "DOI_MISMATCH")
            self.assertEqual(by_key["lee2024preprint"]["status"], "PREPRINT_UPGRADED")
            self.assertEqual(by_key["lee2024preprint"]["published_doi"], "10.1038/s41592-025-01234-5")
            self.assertEqual(by_key["ghost2025fake"]["status"], "FABRICATED")
            self.assertTrue(audit_json.is_file())
            self.assertEqual(bib_path.read_bytes(), original_bytes)

            # Second run: must serve 100% from SQLite cache with ZERO fetcher calls
            calls.clear()
            report2 = vc.run_verification(
                project_root=tdir,
                input_path=bib_path,
                sources=["crossref", "openalex"],
                offline=False,
                fetcher=mock_fetcher,
            )
            self.assertEqual(len(calls), 0)
            self.assertTrue(all(r["cache_hit"] for r in report2["results"]))

    def test_offline_unverified_and_three_layer_anchors(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            tdir = Path(tmp)
            md = tdir / "draft.md"
            md.write_text(
                "Claim A (DOI: 10.1000/abc.1) <!--ref:refA--> <!--anchor:quote:exact finding-->\n"
                "Claim B (arXiv:2501.01234) <!--ref:refB-->\n",
                encoding="utf-8",
            )
            report = vc.run_verification(
                project_root=tdir,
                input_path=md,
                sources=["crossref", "arxiv"],
                offline=True,
            )
            self.assertEqual(report["total_references"], 2)
            self.assertEqual(report["counts"]["UNVERIFIED"], 2)
            by_key = {r["cite_key"]: r for r in report["results"]}
            self.assertEqual(by_key["refA"]["anchor_status"], "ANCHORED")
            self.assertEqual(by_key["refB"]["anchor_status"], "NO_LOCATOR")


if __name__ == "__main__":
    unittest.main()
