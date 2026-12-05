#!/usr/bin/env python3
"""One-click FAIR reproducibility bundle & Material Passport exporter (prov_export_bundle).

Pure Python 3 standard library. Aggregates project *.phi-artifact.json sidecars,
research_ledger.json, checksums.sha256, replay.sh, environment_locks.json,
EQUATOR reporting checklist, and CITATION.cff into a self-contained bundle
(and optional .zip archive) for journal submission and fresh-session resume.
"""
from __future__ import annotations

import argparse
import datetime
import hashlib
import json
import os
import shutil
import sys
import zipfile
from pathlib import Path
from typing import Any

EQUATOR_TEMPLATES: dict[str, list[str]] = {
    "STROBE": [
        "Title & Abstract: indicate study design and balanced summary",
        "Participants: eligibility criteria, sources, follow-up methods",
        "Variables & Bias: clear outcome/exposure/confounder definitions and bias control",
        "Statistical Methods: confounding control, missing data, sensitivity analyses",
        "Results: participant flow, descriptive Table 1, unadjusted & adjusted estimates with 95% CI",
    ],
    "CONSORT": [
        "Trial Design & Registration: registry ID, allocation ratio, protocol changes",
        "Randomization & Blinding: sequence generation, allocation concealment, masking",
        "Sample Size & ITT: power calculation and intention-to-treat primary analysis",
        "Participant Flow: CONSORT flow diagram with losses and exclusions",
        "Outcomes & Harms: primary/secondary effect sizes with 95% CI and adverse events",
    ],
    "TRIPOD+AI": [
        "Data Sources & Eligibility: development vs external validation cohorts",
        "Leakage Prevention: strict train/test isolation of scaling, imputation, and feature selection",
        "Sample Size / EPV: events-per-variable and shrinkage/regularization justification",
        "Model Performance: discrimination (AUC/C-index), calibration (slope/Brier), clinical net benefit (DCA)",
        "Fairness & Code Availability: subgroup performance and reproducible pipeline release",
    ],
    "PRISMA": [
        "Protocol & Registration: prespecified eligibility criteria and PROSPERO/OSF ID",
        "Information Sources & Search: full database list, dates, and exact reproducible queries",
        "Selection & Data Extraction: PRISMA 2020 flow counts and duplicate screening",
        "Risk of Bias & Synthesis: RoB tool, heterogeneity (I2/tau2), prediction intervals, Egger/funnel",
        "Certainty of Evidence: GRADE assessment and transparent funding/COI disclosure",
    ],
    "ARRIVE": [
        "Study Design & Experimental Units: animal/cage unit vs technical replicate distinction",
        "Sample Size & Inclusion: a priori power calculation and explicit exclusion criteria",
        "Randomization & Blinding: allocation and outcome assessment blinding",
        "Statistical Methods: assumption checks, exact tests, and multiple-testing control",
        "Welfare & Reproducibility: species, strain, sex (SAGER), housing, and ethics approval",
    ],
    "STARD": [
        "Recruitment & Spectrum: consecutive/random enrollment vs case-control disclosure",
        "Index Test & Reference Standard: blinded independent assessment and prespecified cutoffs",
        "Cross-Tabulation: full 2x2 counts including indeterminate and missing index/reference results",
        "Diagnostic Accuracy: sensitivity, specificity, LR+/LR-, AUC with 95% CIs",
    ],
    "STROBE-MR": [
        "Core IV Assumptions: relevance (F >= 10), independence, and exclusion restriction",
        "GWAS Sources & Overlap: ancestry match, sample sizes, and overlap mitigation",
        "Harmonization & Clumping: allele alignment, palindromic SNP handling, LD r2/kb thresholds",
        "Sensitivity Suite: IVW, weighted median, MR-Egger intercept, MR-PRESSO, Steiger directionality, LOO",
    ],
}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def canonical_hash(obj: Any) -> str:
    raw = json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode("utf-8")
    return hashlib.sha256(raw).hexdigest()


def build_equator_markdown(guideline: str, title: str) -> str:
    key = guideline.upper()
    items = EQUATOR_TEMPLATES.get(key, EQUATOR_TEMPLATES["STROBE"])
    lines = [
        f"# {key} Reporting Checklist ({title})",
        "",
        "Verify each item before submission. Never silently mark `NOT_ASSESSED` as `PASS`.",
        "",
        "| # | Reporting Requirement | Status (`PASS` / `PARTIAL` / `FAIL` / `NOT_ASSESSED` / `N/A`) | Manuscript Location |",
        "| ---: | --- | --- | --- |",
    ]
    for idx, item in enumerate(items, start=1):
        lines.append(f"| {idx} | {item} | `NOT_ASSESSED` | _TBD_ |")
    lines.append("")
    return "\n".join(lines)


def build_citation_cff(title: str, tools_used: list[str]) -> str:
    today = datetime.date.today().isoformat()
    tools_str = ", ".join(sorted(set(tools_used))) if tools_used else "phi-packages"
    return (
        "cff-version: 1.2.0\n"
        f"title: \"{title} — Reproducibility Bundle\"\n"
        "message: \"If you reuse this analysis bundle or workflow, please cite both the manuscript and Phi Packages.\"\n"
        "type: software\n"
        f"date-released: {today}\n"
        "authors:\n"
        "  - name: \"Project Authors\"\n"
        "keywords:\n"
        "  - bioinformatics\n"
        "  - reproducibility\n"
        "  - phi-packages\n"
        f"abstract: \"FAIR reproducibility archive generated by prov_export_bundle covering tools: {tools_str}.\"\n"
    )


def export_bundle(
    project_root: Path,
    output_dir: Path,
    *,
    title: str,
    guideline: str,
    create_zip: bool,
) -> dict[str, Any]:
    output_dir.mkdir(parents=True, exist_ok=True)
    artifacts_dir = output_dir / "sidecars"
    artifacts_dir.mkdir(parents=True, exist_ok=True)

    sidecars_meta: list[dict[str, Any]] = []
    checksum_lines: list[str] = []
    replay_lines: list[str] = [
        "#!/usr/bin/env bash",
        "set -euo pipefail",
        f"# Auto-generated replay log for {title}",
        f"# Exported at {datetime.datetime.now(datetime.timezone.utc).isoformat()}",
        "",
    ]
    tools_used: set[str] = set()
    skills_used: set[str] = set()
    env_ids: set[str] = set()

    # Exclude output_dir itself from scanning
    out_resolved = output_dir.resolve()
    for sc in sorted(project_root.rglob("*.phi-artifact.json")):
        if out_resolved in sc.resolve().parents or sc.resolve() == out_resolved:
            continue
        rel_sc = str(sc.relative_to(project_root))
        try:
            data = json.loads(sc.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            continue

        # Copy sidecar into bundle/sidecars
        dest_sc = artifacts_dir / rel_sc
        dest_sc.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(sc, dest_sc)
        checksum_lines.append(f"{sha256_file(sc)}  {rel_sc}")

        target_file = data.get("file")
        target_sha = None
        if isinstance(target_file, str):
            target_path = sc.parent / target_file
            if target_path.is_file():
                rel_target = str(target_path.relative_to(project_root))
                target_sha = sha256_file(target_path)
                checksum_lines.append(f"{target_sha}  {rel_target}")

        prov = data.get("provenance") if isinstance(data.get("provenance"), dict) else {}
        tool = prov.get("tool")
        skill = prov.get("skill")
        env_id = prov.get("envId") or data.get("envId")
        if isinstance(tool, str) and tool:
            tools_used.add(tool)
        if isinstance(skill, str) and skill:
            skills_used.add(skill)
        if isinstance(env_id, str) and env_id:
            env_ids.add(env_id)

        params = prov.get("parameters")
        param_str = json.dumps(params, sort_keys=True, ensure_ascii=False) if isinstance(params, dict) else "{}"
        replay_lines.append(f"# artifact: {rel_sc} | tool: {tool or 'unknown'} | params: {param_str}")
        if isinstance(prov.get("script"), str) and prov["script"]:
            replay_lines.append(f"# script: {prov['script']}")

        sidecars_meta.append(
            {
                "sidecar": rel_sc,
                "kind": data.get("kind"),
                "title": data.get("title"),
                "file": target_file,
                "file_sha256": target_sha,
                "tool": tool,
                "skill": skill,
            }
        )

    # Copy research_ledger.json if present
    ledger_src = project_root / "research_ledger.json"
    ledger_sha = None
    if ledger_src.is_file():
        shutil.copy2(ledger_src, output_dir / "research_ledger.json")
        ledger_sha = sha256_file(ledger_src)
        checksum_lines.append(f"{ledger_sha}  research_ledger.json")

    # Collect local ~/.phi/runtime/envs/<envId>/.phi/env.json metadata when present
    env_locks: list[dict[str, Any]] = []
    phi_envs_root = Path.home() / ".phi" / "runtime" / "envs"
    for eid in sorted(env_ids):
        env_json = phi_envs_root / eid / ".phi" / "env.json"
        if env_json.is_file():
            try:
                env_locks.append(json.loads(env_json.read_text(encoding="utf-8")))
            except (OSError, json.JSONDecodeError):
                env_locks.append({"envId": eid, "status": "unreadable"})
        else:
            env_locks.append({"envId": eid, "status": "external_or_unbuilt"})

    # Write bundle files
    (output_dir / "checksums.sha256").write_text(
        "\n".join(sorted(set(checksum_lines))) + ("\n" if checksum_lines else ""),
        encoding="utf-8",
    )
    replay_path = output_dir / "replay.sh"
    replay_path.write_text("\n".join(replay_lines) + "\n", encoding="utf-8")
    os.chmod(replay_path, 0o755)
    (output_dir / "environment_locks.json").write_text(
        json.dumps({"environments": env_locks}, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    (output_dir / "EQUATOR_CHECKLIST.md").write_text(
        build_equator_markdown(guideline, title), encoding="utf-8"
    )
    (output_dir / "CITATION.cff").write_text(
        build_citation_cff(title, sorted(tools_used)), encoding="utf-8"
    )

    passport_payload = {
        "schemaVersion": "1.0.0",
        "title": title,
        "guideline": guideline.upper(),
        "ledger_sha256": ledger_sha,
        "tools_used": sorted(tools_used),
        "skills_used": sorted(skills_used),
        "artifacts": sidecars_meta,
    }
    passport_hash = canonical_hash(passport_payload)
    manifest = {
        **passport_payload,
        "passport_hash": passport_hash,
        "exported_at": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "resume_mode": f"resume_from_passport={passport_hash[:16]}",
    }
    (output_dir / "manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )

    zip_path = None
    if create_zip:
        zip_path = output_dir.parent / f"{output_dir.name}.zip"
        with zipfile.ZipFile(zip_path, "w", compression=zipfile.ZIP_DEFLATED) as zf:
            for item in sorted(output_dir.rglob("*")):
                if item.is_file():
                    zf.write(item, arcname=str(item.relative_to(output_dir)))

    return {
        "status": "EXPORTED",
        "bundle_dir": str(output_dir),
        "zip_archive": str(zip_path) if zip_path else None,
        "passport_hash": passport_hash,
        "artifacts_bundled": len(sidecars_meta),
        "checksums_recorded": len(set(checksum_lines)),
        "ledger_included": ledger_sha is not None,
        "guideline": guideline.upper(),
        "files": [
            "manifest.json",
            "checksums.sha256",
            "environment_locks.json",
            "replay.sh",
            "EQUATOR_CHECKLIST.md",
            "CITATION.cff",
        ],
        "summary": (
            f"Exported FAIR reproducibility bundle ({len(sidecars_meta)} artifacts, "
            f"{len(set(checksum_lines))} SHA-256 checksums, passport={passport_hash[:12]})."
        ),
    }


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Export a self-contained FAIR reproducibility bundle and Material Passport."
    )
    parser.add_argument("--project_root", required=True, help="Project directory to aggregate artifacts from.")
    parser.add_argument("--output_dir", required=True, help="Destination directory for the reproducibility bundle.")
    parser.add_argument("--title", default="Phi Research Study", help="Manuscript or project title.")
    parser.add_argument(
        "--guideline",
        default="STROBE",
        help="EQUATOR reporting guideline template (STROBE, CONSORT, TRIPOD+AI, PRISMA, ARRIVE, STARD, STROBE-MR).",
    )
    parser.add_argument("--zip", action="store_true", dest="create_zip", help="Also package bundle into a .zip archive.")
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    proj = Path(args.project_root).resolve()
    if not proj.is_dir():
        print(json.dumps({"error": f"project_root not found: {args.project_root}"}))
        return 1
    out = Path(args.output_dir).resolve()
    res = export_bundle(
        proj,
        out,
        title=args.title,
        guideline=args.guideline,
        create_zip=args.create_zip,
    )
    print(json.dumps(res, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
