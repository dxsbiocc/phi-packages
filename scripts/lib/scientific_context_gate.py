#!/usr/bin/env python3
"""Cross-plugin scientificContext sidecar reader & deterministic precondition gates.

Pure Python 3 standard library. Enforces four epistemic preconditions across
Phi plugins using *.phi-artifact.json sidecars (docs/contracts/artifact.md v1.1.0):
1. Value semantics gate (e.g., block log_transformed/TPM matrices entering count-based DE).
2. Donor-level pseudoreplication gate (block multi-sample donors without mixed/clustered modeling).
3. Genome build harmonization gate (block mixing hg19/GRCh37 with hg38/GRCh38).
4. Ancestry equity audit (warn when gnomAD/PRS reference ancestry mismatches sample ancestry).
"""
from __future__ import annotations

import json
import sys
from collections import Counter
from pathlib import Path
from typing import Any, Iterable

BUILD_ALIASES = {
    "grch37": "GRCh37",
    "hg19": "GRCh37",
    "b37": "GRCh37",
    "grch38": "GRCh38",
    "hg38": "GRCh38",
    "b38": "GRCh38",
    "grcm38": "GRCm38",
    "mm10": "GRCm38",
    "grcm39": "GRCm39",
    "mm39": "GRCm39",
    "t2t-chm13": "CHM13v2.0",
    "chm13v2.0": "CHM13v2.0",
}

ANCESTRY_ALIASES = {
    "eur": "EUR",
    "european": "EUR",
    "nfe": "EUR",
    "eas": "EAS",
    "east_asian": "EAS",
    "east asian": "EAS",
    "afr": "AFR",
    "african": "AFR",
    "amr": "AMR",
    "admixed_american": "AMR",
    "latino": "AMR",
    "sas": "SAS",
    "south_asian": "SAS",
    "mid": "MID",
    "middle_eastern": "MID",
}


class PreconditionError(ValueError):
    """Structured precondition violation raised before invalid scientific computation runs."""

    def __init__(self, code: str, message: str, fix: str, details: dict[str, Any] | None = None):
        super().__init__(message)
        self.code = code
        self.message = message
        self.fix = fix
        self.details = details or {}

    def to_dict(self) -> dict[str, Any]:
        return {
            "error": self.message,
            "code": self.code,
            "fix": self.fix,
            "details": self.details,
        }


def sidecar_path_for(artifact_path: str | Path) -> Path:
    return Path(str(artifact_path) + ".phi-artifact.json")


def load_scientific_context(artifact_path: str | Path) -> dict[str, Any]:
    """Read scientificContext from sibling .phi-artifact.json (prefers x-scientificContext)."""
    sc_path = sidecar_path_for(artifact_path)
    if not sc_path.is_file():
        return {}
    try:
        data = json.loads(sc_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {}
    if not isinstance(data, dict):
        return {}
    if isinstance(data.get("x-scientificContext"), dict):
        return data["x-scientificContext"]
    if isinstance(data.get("scientificContext"), dict):
        sys.stderr.write(
            f"WARNING: deprecated unprefixed 'scientificContext' key in {sc_path}; "
            "use 'x-scientificContext' instead.\n"
        )
        return data["scientificContext"]
    return {}


def write_scientific_context(artifact_path: str | Path, context: dict[str, Any]) -> Path:
    """Attach or update scientificContext inside sibling .phi-artifact.json."""
    sc_path = sidecar_path_for(artifact_path)
    if not sc_path.is_file():
        raise FileNotFoundError(f"Artifact sidecar not found: {sc_path}")
    data = json.loads(sc_path.read_text(encoding="utf-8"))
    existing = data.get("x-scientificContext")
    merged = {**(existing if isinstance(existing, dict) else {}), **context}
    data["x-scientificContext"] = merged
    tmp = Path(str(sc_path) + ".tmp")
    tmp.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    tmp.replace(sc_path)
    return sc_path


def assert_value_semantics(
    artifact_path: str | Path,
    allowed_semantics: Iterable[str],
    *,
    tool_name: str = "downstream_tool",
) -> str | None:
    """Block execution when declared valueSemantics conflicts with model assumptions."""
    ctx = load_scientific_context(artifact_path)
    actual = ctx.get("valueSemantics")
    if not actual:
        return None
    allowed = {s.strip().lower() for s in allowed_semantics}
    if str(actual).strip().lower() not in allowed:
        raise PreconditionError(
            code="VALUE_SEMANTICS_MISMATCH",
            message=(
                f"{tool_name} requires valueSemantics in {sorted(allowed)}, "
                f"but '{Path(artifact_path).name}' declares '{actual}'."
            ),
            fix=(
                "Pass the raw unnormalized count matrix (or re-aggregate pseudobulk counts) "
                "instead of log-transformed/TPM/batch-corrected values."
            ),
            details={"artifact": str(artifact_path), "actual": actual, "allowed": sorted(allowed)},
        )
    return str(actual)


def assert_no_unmodeled_pseudoreplication(
    artifact_path: str | Path,
    *,
    donor_col_specified: bool = False,
    tool_name: str = "downstream_tool",
) -> dict[str, Any]:
    """Detect repeated samples per donor in donorBySample and block unmodeled naive tests."""
    ctx = load_scientific_context(artifact_path)
    mapping = ctx.get("donorBySample")
    if not isinstance(mapping, dict) or not mapping:
        return {"checked": False, "repeated_donors": {}}
    counts = Counter(str(v) for v in mapping.values() if v is not None and str(v).strip())
    repeated = {donor: cnt for donor, cnt in counts.items() if cnt > 1}
    if repeated and not donor_col_specified:
        raise PreconditionError(
            code="UNMODELED_PSEUDOREPLICATION",
            message=(
                f"{tool_name} detected repeated samples per biological donor "
                f"({len(repeated)} donors with >1 sample, e.g. {list(repeated.items())[:3]}) "
                "without a donor/cluster random-effect or pseudobulk aggregation parameter."
            ),
            fix=(
                "Aggregate to donor-level pseudobulk or pass the donor/patient cluster ID "
                "for mixed-effects / cluster-robust variance estimation."
            ),
            details={"artifact": str(artifact_path), "repeated_donors": repeated},
        )
    return {"checked": True, "repeated_donors": repeated}


def normalize_genome_build(raw: str | None) -> str | None:
    if not raw or not isinstance(raw, str):
        return None
    return BUILD_ALIASES.get(raw.strip().lower(), raw.strip())


def assert_genome_build_match(artifact_paths: Iterable[str | Path]) -> str | None:
    """Ensure all input artifacts with declared genomeBuild share the exact same reference build."""
    observed: dict[str, str] = {}
    for p in artifact_paths:
        ctx = load_scientific_context(p)
        b = normalize_genome_build(ctx.get("genomeBuild"))
        if b:
            observed[str(p)] = b
    unique_builds = sorted(set(observed.values()))
    if len(unique_builds) > 1:
        raise PreconditionError(
            code="GENOME_BUILD_MISMATCH",
            message=f"Incompatible genome builds across inputs: {unique_builds}.",
            fix="LiftOver or re-align all inputs to a single reference build (e.g. GRCh38) before joining.",
            details={"builds_by_file": observed},
        )
    return unique_builds[0] if unique_builds else None


def normalize_ancestry(raw: str | None) -> str | None:
    if not raw or not isinstance(raw, str):
        return None
    return ANCESTRY_ALIASES.get(raw.strip().lower(), raw.strip().upper())


def audit_ancestry_equity(
    sample_ancestry: str | None,
    reference_ancestry: str | None,
    *,
    context_label: str = "PRS / allele-frequency reference",
) -> dict[str, Any]:
    """Evaluate ancestry transferability risk (ClawBio equity-scorer pattern)."""
    s_norm = normalize_ancestry(sample_ancestry)
    r_norm = normalize_ancestry(reference_ancestry)
    if not s_norm or not r_norm:
        return {
            "status": "UNKNOWN",
            "sample_ancestry": s_norm,
            "reference_ancestry": r_norm,
            "warning": f"{context_label}: ancestry metadata incomplete; verify population transferability manually.",
        }
    if s_norm == r_norm or r_norm in {"MULTI", "PAN", "ALL"}:
        return {
            "status": "MATCHED",
            "sample_ancestry": s_norm,
            "reference_ancestry": r_norm,
            "warning": None,
        }
    return {
        "status": "MISMATCH_RISK",
        "sample_ancestry": s_norm,
        "reference_ancestry": r_norm,
        "warning": (
            f"{context_label} ancestry mismatch: sample '{s_norm}' evaluated against '{r_norm}' reference. "
            "Expect attenuated PRS accuracy or population-specific allele-frequency inflation; "
            "prefer ancestry-matched weights (e.g. PRS-CSx) or gnomAD grpmax filtering."
        ),
    }
