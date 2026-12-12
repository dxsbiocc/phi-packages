"""Shared Phi plugin runtime library (phikit v1.0.0)."""
from __future__ import annotations

__version__ = "1.0.0"

from .artifacts import EXTENSION_MAP, write_artifact
from .envelope import make_envelope
from .gates import (
    PreconditionError,
    assert_genome_build_match,
    assert_no_unmodeled_pseudoreplication,
    assert_value_semantics,
    audit_ancestry_equity,
    load_scientific_context,
    normalize_ancestry,
    normalize_genome_build,
    sidecar_path_for,
    write_scientific_context,
)
from .io import emit, fail, info, open_text, read_text, replace_with_retry, write_text
from .provenance import DEFAULT_HASH_MAX_BYTES, clear_hash_cache, file_sha256
from .redact import redact_secrets, redact_url
from .stats import bh_fdr, setup_matplotlib

__all__ = [
    "__version__",
    "DEFAULT_HASH_MAX_BYTES",
    "EXTENSION_MAP",
    "PreconditionError",
    "assert_genome_build_match",
    "assert_no_unmodeled_pseudoreplication",
    "assert_value_semantics",
    "audit_ancestry_equity",
    "bh_fdr",
    "clear_hash_cache",
    "emit",
    "fail",
    "file_sha256",
    "info",
    "load_scientific_context",
    "make_envelope",
    "normalize_ancestry",
    "normalize_genome_build",
    "open_text",
    "read_text",
    "redact_secrets",
    "redact_url",
    "replace_with_retry",
    "setup_matplotlib",
    "sidecar_path_for",
    "write_artifact",
    "write_scientific_context",
    "write_text",
]
