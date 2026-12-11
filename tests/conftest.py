"""Shared pytest fixtures and artifact descriptor schema validation (D-01).

Validates every ``*.phi-artifact.json`` sidecar produced during tests against
``docs/contracts/artifact.schema.json``, and verifies that:
1. ``file`` matches the sidecar's stem (filename without ``.phi-artifact.json``).
2. The described artifact file exists beside the sidecar.
"""
from __future__ import annotations

import json
import re
import tempfile
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
ARTIFACT_SCHEMA_PATH = ROOT / "docs" / "contracts" / "artifact.schema.json"
ARTIFACT_SCHEMA: dict[str, Any] = json.loads(ARTIFACT_SCHEMA_PATH.read_text(encoding="utf-8"))

SIDECAR_SUFFIX = ".phi-artifact.json"
_FILE_RE = re.compile(r"^[^/\\]+$")
_MEDIA_TYPE_RE = re.compile(r"^[a-z]+/[A-Za-z0-9.+-]+$")
_SHA256_RE = re.compile(r"^[0-9a-f]{64}$")
_TOP_LEVEL_PROPS = set(ARTIFACT_SCHEMA["properties"].keys())
_PROVENANCE_PROPS = set(ARTIFACT_SCHEMA["properties"]["provenance"]["properties"].keys())
_INPUT_PROPS = set(
    ARTIFACT_SCHEMA["properties"]["provenance"]["properties"]["inputs"]["items"]["properties"].keys()
)
_FIGURE_PROPS = set(ARTIFACT_SCHEMA["properties"]["figure"]["properties"].keys())
_TABLE_PROPS = set(ARTIFACT_SCHEMA["properties"]["table"]["properties"].keys())
_VALID_KINDS = set(ARTIFACT_SCHEMA["properties"]["kind"]["enum"])
_VALID_FIG_FORMATS = set(ARTIFACT_SCHEMA["properties"]["figure"]["properties"]["format"]["enum"])

try:
    import jsonschema
    from jsonschema import Draft202012Validator, FormatChecker

    _VALIDATOR = Draft202012Validator(ARTIFACT_SCHEMA, format_checker=FormatChecker())
except ImportError:  # pragma: no cover - fallback when jsonschema is absent
    jsonschema = None
    _VALIDATOR = None


def _is_int(val: Any) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def _fallback_validate_descriptor(descriptor: Any, sidecar_path: Path) -> list[str]:
    """Strict pure-Python fallback matching docs/contracts/artifact.schema.json."""
    errors: list[str] = []
    if not isinstance(descriptor, dict):
        return [f"{sidecar_path}: root must be a JSON object"]

    for req in ARTIFACT_SCHEMA["required"]:
        if req not in descriptor:
            errors.append(f"{sidecar_path}: missing required field '{req}'")

    for key in descriptor:
        if key not in _TOP_LEVEL_PROPS and not key.startswith("x-"):
            errors.append(
                f"{sidecar_path}: invalid top-level field '{key}' "
                f"(additionalProperties is false; extension keys must start with 'x-')"
            )

    if "contractVersion" in descriptor and descriptor["contractVersion"] != "1.0.0":
        errors.append(
            f"{sidecar_path}: field 'contractVersion' must be '1.0.0', got {descriptor['contractVersion']!r}"
        )

    if "kind" in descriptor and descriptor["kind"] not in _VALID_KINDS:
        errors.append(f"{sidecar_path}: field 'kind' has invalid value {descriptor['kind']!r}")

    if "file" in descriptor:
        fval = descriptor["file"]
        if not isinstance(fval, str) or not fval or not _FILE_RE.match(fval):
            errors.append(f"{sidecar_path}: field 'file' is invalid ({fval!r})")

    if "mediaType" in descriptor:
        mval = descriptor["mediaType"]
        if not isinstance(mval, str) or not _MEDIA_TYPE_RE.match(mval):
            errors.append(f"{sidecar_path}: field 'mediaType' is invalid ({mval!r})")

    if "title" in descriptor:
        tval = descriptor["title"]
        if not isinstance(tval, str) or not (1 <= len(tval) <= 200):
            errors.append(f"{sidecar_path}: field 'title' must be a string of length 1..200")

    if "description" in descriptor:
        dval = descriptor["description"]
        if not isinstance(dval, str) or len(dval) > 2000:
            errors.append(f"{sidecar_path}: field 'description' must be a string of length <= 2000")

    prov = descriptor.get("provenance")
    if prov is not None:
        if not isinstance(prov, dict):
            errors.append(f"{sidecar_path}: field 'provenance' must be an object")
        else:
            for req in ("createdAt", "tool"):
                if req not in prov or not isinstance(prov[req], str) or not prov[req]:
                    errors.append(f"{sidecar_path}: field 'provenance.{req}' is required and must be a non-empty string")
            for pkey in prov:
                if pkey not in _PROVENANCE_PROPS:
                    errors.append(f"{sidecar_path}: invalid field 'provenance.{pkey}'")
            if "inputs" in prov:
                inputs = prov["inputs"]
                if not isinstance(inputs, list):
                    errors.append(f"{sidecar_path}: field 'provenance.inputs' must be an array")
                else:
                    for idx, item in enumerate(inputs):
                        if not isinstance(item, dict):
                            errors.append(f"{sidecar_path}: field 'provenance.inputs[{idx}]' must be an object")
                            continue
                        if "path" not in item or not isinstance(item["path"], str) or not item["path"]:
                            errors.append(f"{sidecar_path}: field 'provenance.inputs[{idx}].path' is required")
                        for ikey in item:
                            if ikey not in _INPUT_PROPS:
                                errors.append(f"{sidecar_path}: invalid field 'provenance.inputs[{idx}].{ikey}'")
                        if "sha256" in item:
                            sval = item["sha256"]
                            if not isinstance(sval, str) or not _SHA256_RE.match(sval):
                                errors.append(f"{sidecar_path}: invalid field 'provenance.inputs[{idx}].sha256'")
            if "parameters" in prov and not isinstance(prov["parameters"], dict):
                errors.append(f"{sidecar_path}: field 'provenance.parameters' must be an object")

    fig = descriptor.get("figure")
    if fig is not None:
        if not isinstance(fig, dict):
            errors.append(f"{sidecar_path}: field 'figure' must be an object")
        else:
            if fig.get("format") not in _VALID_FIG_FORMATS:
                errors.append(f"{sidecar_path}: field 'figure.format' must be one of {sorted(_VALID_FIG_FORMATS)}")
            for fkey in fig:
                if fkey not in _FIGURE_PROPS:
                    errors.append(f"{sidecar_path}: invalid field 'figure.{fkey}'")
            for dim in ("widthPx", "heightPx"):
                if dim in fig and (not _is_int(fig[dim]) or fig[dim] < 1):
                    errors.append(f"{sidecar_path}: field 'figure.{dim}' must be an integer >= 1")

    tbl = descriptor.get("table")
    if tbl is not None:
        if not isinstance(tbl, dict):
            errors.append(f"{sidecar_path}: field 'table' must be an object")
        else:
            for tkey in tbl:
                if tkey not in _TABLE_PROPS:
                    errors.append(f"{sidecar_path}: invalid field 'table.{tkey}'")
            if "rows" in tbl and (not _is_int(tbl["rows"]) or tbl["rows"] < 0):
                errors.append(f"{sidecar_path}: field 'table.rows' must be an integer >= 0")
            if "columns" in tbl:
                cols = tbl["columns"]
                ok_int = _is_int(cols) and cols >= 0
                ok_list = isinstance(cols, list) and all(isinstance(c, str) for c in cols)
                if not (ok_int or ok_list):
                    errors.append(f"{sidecar_path}: field 'table.columns' must be integer >= 0 or string[]")

    return errors


def validate_artifact_sidecar(sidecar_path: str | Path) -> None:
    """Validate a single ``*.phi-artifact.json`` file; raise AssertionError with file & field on failure."""
    sc = Path(sidecar_path)
    if not sc.is_file():
        raise AssertionError(f"{sc}: artifact descriptor file does not exist")
    if not sc.name.endswith(SIDECAR_SUFFIX):
        raise AssertionError(f"{sc}: artifact descriptor filename must end with '{SIDECAR_SUFFIX}'")

    try:
        descriptor = json.loads(sc.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        raise AssertionError(f"{sc}: invalid JSON ({exc})") from exc

    errors: list[str] = []
    if _VALIDATOR is not None:
        for err in sorted(_VALIDATOR.iter_errors(descriptor), key=lambda e: list(e.absolute_path)):
            field_path = ".".join(str(p) for p in err.absolute_path) or "<root>"
            errors.append(f"{sc} [field: {field_path}]: {err.message}")
    else:
        errors.extend(_fallback_validate_descriptor(descriptor, sc))

    expected_file = sc.name[: -len(SIDECAR_SUFFIX)]
    actual_file = descriptor.get("file") if isinstance(descriptor, dict) else None
    if actual_file != expected_file:
        errors.append(
            f"{sc} [field: file]: descriptor 'file' ({actual_file!r}) does not match "
            f"expected artifact filename ({expected_file!r})"
        )

    described_artifact = sc.parent / expected_file
    if not described_artifact.is_file():
        errors.append(
            f"{sc} [field: file]: described artifact '{described_artifact}' does not exist"
        )

    if errors:
        raise AssertionError("Artifact descriptor schema validation failed:\n  - " + "\n  - ".join(errors))


def validate_artifacts_in_dir(root_dir: str | Path) -> int:
    """Scan ``root_dir`` recursively and validate all ``*.phi-artifact.json`` files.

    Returns the number of validated sidecars; raises AssertionError if any fail.
    """
    base = Path(root_dir)
    if not base.exists():
        return 0
    errors: list[str] = []
    count = 0
    for sidecar in sorted(base.rglob(f"*{SIDECAR_SUFFIX}")):
        if not sidecar.is_file():
            continue
        count += 1
        try:
            validate_artifact_sidecar(sidecar)
        except AssertionError as exc:
            errors.append(str(exc))
    if errors:
        raise AssertionError("\n".join(errors))
    return count


try:
    import pytest

    def pytest_configure(config: Any) -> None:
        config.addinivalue_line(
            "markers",
            "allow_invalid_artifacts: opt out of automatic *.phi-artifact.json schema validation for negative tests.",
        )

    @pytest.fixture(autouse=True)
    def _validate_artifact_descriptors(request: Any, monkeypatch: Any):
        """After every test, validate all *.phi-artifact.json files written in temp dirs."""
        if request.node.get_closest_marker("allow_invalid_artifacts"):
            yield
            return

        collected_errors: list[str] = []
        scanned_dirs: set[Path] = set()
        orig_cleanup = tempfile.TemporaryDirectory.cleanup
        orig_exit = tempfile.TemporaryDirectory.__exit__

        def _scan_dir(path_str: str | None) -> None:
            if not path_str:
                return
            p = Path(path_str)
            if p in scanned_dirs or not p.exists():
                return
            scanned_dirs.add(p)
            try:
                validate_artifacts_in_dir(p)
            except AssertionError as exc:
                collected_errors.append(str(exc))

        def _wrapped_cleanup(self: Any) -> None:
            _scan_dir(getattr(self, "name", None))
            return orig_cleanup(self)

        def _wrapped_exit(self: Any, exc: Any, value: Any, tb: Any) -> Any:
            _scan_dir(getattr(self, "name", None))
            return orig_exit(self, exc, value, tb)

        monkeypatch.setattr(tempfile.TemporaryDirectory, "cleanup", _wrapped_cleanup)
        monkeypatch.setattr(tempfile.TemporaryDirectory, "__exit__", _wrapped_exit)

        yield

        tmp_path = request.node.funcargs.get("tmp_path")
        if tmp_path is not None:
            _scan_dir(str(tmp_path))

        if collected_errors:
            pytest.fail("\n".join(collected_errors))

except ImportError:  # pragma: no cover - pytest is optional when running unittest directly
    pass
