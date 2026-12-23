#!/usr/bin/env python3
"""Strict format and contract validation for all wrapper.yaml and USAGE.md files."""

import glob
import json
import os
import re
import unittest

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WRAPPERS_ROOT = os.path.join(REPO_ROOT, "resources", "wrappers")

CANON_TOP_KEYS = ["id", "name", "summary", "params", "outputs"]
ALLOWED_TOP_KEYS = set(CANON_TOP_KEYS)
ALLOWED_PARAM_KEYS = {"kind", "type", "required", "description", "minimum", "maximum", "enum"}
ALLOWED_OUT_KEYS = {"type", "path", "primary", "scientificContext"}
ALLOWED_KINDS = {"input", "output", "option"}

USAGE_REQUIRED_SECTIONS = [
    "## Modes",
    "## Built-in Flags",
    "## Common Pitfalls",
    "## Runtime",
]
USAGE_MAX_LINES = 60
USAGE_MAX_BYTES = 3500
FORBIDDEN_HOST_PATH_RE = re.compile(r"(?:/Users/|/home/ubuntu/|/data2?/|/cluster/facility/)")


def _extract_scalar(text: str, key: str) -> str:
    m = re.search(rf"^{key}:\s*(.*)$", text, re.M)
    if not m:
        return ""
    raw = m.group(1).strip()
    after = text[m.end() + 1 :]
    if raw in (">", ">-", "|", "|-"):
        lines = []
        for ln in after.splitlines():
            if ln.startswith("  ") or ln.strip() == "":
                lines.append(ln.strip())
            else:
                break
        return " ".join(x for x in lines if x)
    if (raw.startswith('"') and raw.endswith('"')) or (raw.startswith("'") and raw.endswith("'")):
        return raw[1:-1]
    cont = [raw]
    for ln in after.splitlines():
        if ln.startswith("  ") and not re.match(r"^\s+[A-Za-z0-9_-]+:", ln):
            cont.append(ln.strip())
        else:
            break
    return " ".join(x for x in cont if x)


class TestWrapperFormat(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.wrapper_yamls = sorted(
            glob.glob(os.path.join(WRAPPERS_ROOT, "**", "wrapper.yaml"), recursive=True)
        )
        cls.usage_mds = sorted(
            p
            for p in glob.glob(os.path.join(WRAPPERS_ROOT, "**", "wrapper", "USAGE.md"), recursive=True)
            if os.path.basename(p) == "USAGE.md"
        )

    def test_all_wrapper_yamls_strict_format(self):
        self.assertGreater(len(self.wrapper_yamls), 2000)
        errors = []
        seen_ids = {}

        for ypath in self.wrapper_yamls:
            rel = os.path.relpath(ypath, REPO_ROOT)
            with open(ypath, "rb") as fh:
                raw = fh.read()
            if b"\r\n" in raw:
                errors.append(f"{rel}: CRLF line endings")
                continue
            txt = raw.decode("utf-8")
            if "\t" in txt:
                errors.append(f"{rel}: contains tab character")
            for idx, ln in enumerate(txt.splitlines(), 1):
                if ln.endswith(" ") or ln.endswith("\t"):
                    errors.append(f"{rel}:{idx}: trailing whitespace")
                    break

            top_keys = re.findall(r"^([A-Za-z_][A-Za-z0-9_-]*):", txt, re.M)
            if top_keys != CANON_TOP_KEYS:
                errors.append(f"{rel}: top-level keys {top_keys} != {CANON_TOP_KEYS}")

            wid = _extract_scalar(txt, "id")
            if not re.match(r"^(nf-core|local)/(modules|subworkflows|workflows)/[a-z0-9][a-z0-9-]*$", wid):
                errors.append(f"{rel}: invalid id {wid!r}")
            if wid in seen_ids:
                errors.append(f"{rel}: duplicate id {wid!r} (also in {seen_ids[wid]})")
            seen_ids[wid] = rel

            name = _extract_scalar(txt, "name")
            if not (1 <= len(name) <= 80):
                errors.append(f"{rel}: invalid name length {len(name)}")

            summary = _extract_scalar(txt, "summary")
            if not (1 <= len(summary) <= 300):
                errors.append(f"{rel}: invalid summary length {len(summary)}")
            if "(Requires " in summary and not re.search(
                r"\(Requires (?:Docker/Singularity|host [^)]+)\)\.?$", summary
            ):
                errors.append(f"{rel}: runtime requirement tag must be at the end of summary: {summary!r}")

            # Validate params block
            m_p = re.search(r"^params:\s*\n(.*?)(?=^[A-Za-z_][A-Za-z0-9_-]*:|\Z)", txt, re.M | re.S)
            ptypes = {}
            if m_p:
                pblock = m_p.group(1)
                entries = list(re.finditer(r"^  ([A-Za-z0-9_-]+):\s*\n", pblock, re.M))
                for i, em in enumerate(entries):
                    pk = em.group(1)
                    if not re.match(r"^[a-z][a-z0-9_]*$", pk):
                        errors.append(f"{rel}: invalid param name {pk!r}")
                    body = pblock[em.end() : (entries[i + 1].start() if i + 1 < len(entries) else len(pblock))]
                    for sk in re.findall(r"^    ([A-Za-z_][A-Za-z0-9_-]*):", body, re.M):
                        if sk not in ALLOWED_PARAM_KEYS:
                            errors.append(f"{rel}: param {pk!r} has unknown key {sk!r}")
                    km = re.search(r"^    kind:\s*(\S+)", body, re.M)
                    if not km or km.group(1).strip("'\"") not in ALLOWED_KINDS:
                        errors.append(f"{rel}: param {pk!r} has invalid kind")
                    tm = re.search(r"^    type:\s*(\S+)", body, re.M)
                    if not tm:
                        errors.append(f"{rel}: param {pk!r} missing type")
                    else:
                        ptypes[pk] = tm.group(1).strip("'\"")
                    rm = re.search(r"^    required:\s*(\S+)", body, re.M)
                    if rm and rm.group(1).strip() not in ("true", "false"):
                        errors.append(f"{rel}: param {pk!r} invalid required value")
                    dm = re.search(r"^    description:\s*(.+)", body, re.M)
                    if not dm or not dm.group(1).strip().strip("'\""):
                        errors.append(f"{rel}: param {pk!r} missing description")

            # Validate outputs block
            m_o = re.search(r"^outputs:\s*\n(.*?)(?=^[A-Za-z_][A-Za-z0-9_-]*:|\Z)", txt, re.M | re.S)
            if not m_o:
                errors.append(f"{rel}: missing outputs block")
            else:
                oblock = m_o.group(1)
                for sk in re.findall(r"^    ([A-Za-z_][A-Za-z0-9_-]*):", oblock, re.M):
                    if sk not in ALLOWED_OUT_KEYS:
                        errors.append(f"{rel}: output has unknown key {sk!r}")
                if not re.search(r"^\s+primary:\s*true\b", oblock, re.M):
                    errors.append(f"{rel}: outputs missing primary: true")
                for ref in re.findall(r"\$\{([a-zA-Z0-9_]+)\}", oblock):
                    if ref not in ptypes:
                        errors.append(f"{rel}: output path references unknown param ${{{ref}}}")

            # Validate params.json default value types
            pj_path = os.path.join(os.path.dirname(ypath), "params.json")
            if not os.path.isfile(pj_path):
                errors.append(f"{rel}: missing sibling params.json")
            else:
                with open(pj_path, encoding="utf-8") as fh:
                    pj = json.load(fh)
                for k, v in pj.items():
                    if v is None or k not in ptypes:
                        continue
                    t = ptypes[k]
                    if t == "boolean" and not isinstance(v, bool):
                        errors.append(f"{rel}: params.json {k!r} expected boolean, got {v!r}")
                    elif t == "integer" and (isinstance(v, bool) or not isinstance(v, int)):
                        errors.append(f"{rel}: params.json {k!r} expected integer, got {v!r}")
                    elif t == "number" and (isinstance(v, bool) or not isinstance(v, (int, float))):
                        errors.append(f"{rel}: params.json {k!r} expected number, got {v!r}")

            # Container-only modules must disclose runtime requirement in summary
            if f"{os.sep}modules{os.sep}" in ypath:
                mnf = os.path.join(os.path.dirname(os.path.dirname(ypath)), "main.nf")
                if os.path.isfile(mnf):
                    with open(mnf, encoding="utf-8", errors="ignore") as fh:
                        mtxt = fh.read()
                    has_conda_directive = bool(re.search(r"^\s*conda\s+", mtxt, re.M))
                    unconditionally_rejects_conda = (
                        ("does not support Conda" in mtxt or "Conda environments cannot be used" in mtxt)
                        and 'type == "cram"' not in mtxt
                    )
                    if not has_conda_directive or unconditionally_rejects_conda:
                        if "Requires Docker/Singularity" not in summary and "Requires host " not in summary:
                            errors.append(
                                f"{rel}: module lacks working conda support but summary omits runtime requirement"
                            )

        self.assertEqual(errors, [], "\n".join(errors[:25]))

    def test_all_usage_mds_strict_template(self):
        errors = []
        for upath in self.usage_mds:
            rel = os.path.relpath(upath, REPO_ROOT)
            with open(upath, "rb") as fh:
                raw = fh.read()
            if b"\r\n" in raw:
                errors.append(f"{rel}: CRLF line endings")
                continue
            if len(raw) > USAGE_MAX_BYTES:
                errors.append(f"{rel}: exceeds {USAGE_MAX_BYTES} bytes ({len(raw)})")
            txt = raw.decode("utf-8")
            lines = txt.splitlines()
            if len(lines) > USAGE_MAX_LINES:
                errors.append(f"{rel}: exceeds {USAGE_MAX_LINES} lines ({len(lines)})")
            if "\t" in txt:
                errors.append(f"{rel}: contains tab character")
            for idx, ln in enumerate(lines, 1):
                if ln.endswith(" ") or ln.endswith("\t"):
                    errors.append(f"{rel}:{idx}: trailing whitespace")
                    break
            if FORBIDDEN_HOST_PATH_RE.search(txt):
                errors.append(f"{rel}: contains forbidden hardcoded host path")

            # Title must match wrapper.yaml name
            ypath = os.path.join(os.path.dirname(upath), "wrapper.yaml")
            with open(ypath, encoding="utf-8") as fh:
                expected_name = _extract_scalar(fh.read(), "name")
            non_empty = [l for l in lines if l.strip()]
            if not non_empty or non_empty[0] != f"# {expected_name}":
                errors.append(f"{rel}: first line must be '# {expected_name}', got {non_empty[0] if non_empty else None!r}")

            # Sections must match exact 4-section template in order
            h2s = [l.strip() for l in lines if l.startswith("## ")]
            if h2s != USAGE_REQUIRED_SECTIONS:
                errors.append(f"{rel}: sections {h2s} != {USAGE_REQUIRED_SECTIONS}")
                continue

            # Each section must contain at least one bullet
            sec_positions = [i for i, l in enumerate(lines) if l.startswith("## ")]
            for idx, start in enumerate(sec_positions):
                end = sec_positions[idx + 1] if idx + 1 < len(sec_positions) else len(lines)
                body = lines[start + 1 : end]
                if not any(l.startswith("- ") for l in body):
                    errors.append(f"{rel}: section '{lines[start]}' must contain at least one '- ' bullet")

        self.assertEqual(errors, [], "\n".join(errors[:25]))

    def test_all_module_dir_conda_envs_exist(self):
        errors = []
        for nf_path in sorted(glob.glob(os.path.join(WRAPPERS_ROOT, "**", "*.nf"), recursive=True)):
            if f"{os.sep}tests{os.sep}" in nf_path or f"{os.sep}.nextflow{os.sep}" in nf_path:
                continue
            with open(nf_path, encoding="utf-8", errors="ignore") as fh:
                txt = fh.read()
            for m in re.finditer(r'^\s*conda\s+["\']\$\{moduleDir\}/([^"\']+)["\']', txt, re.M):
                target = os.path.normpath(os.path.join(os.path.dirname(nf_path), m.group(1)))
                if not os.path.isfile(target):
                    errors.append(
                        f"{os.path.relpath(nf_path, REPO_ROOT)}: missing conda env {m.group(1)!r}"
                    )
        self.assertEqual(errors, [], "\n".join(errors[:25]))


if __name__ == "__main__":
    unittest.main()
