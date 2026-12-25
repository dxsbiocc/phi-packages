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

    def test_no_nextflow26_closure_calls_in_wrappers(self):
        """Nextflow 26 strict parser rejects calling a local closure variable `def f = { ... }` as `f(...)`."""
        errors = []
        for nf_path in sorted(glob.glob(os.path.join(WRAPPERS_ROOT, "**", "wrapper", "main.nf"), recursive=True)):
            with open(nf_path, encoding="utf-8", errors="ignore") as fh:
                txt = fh.read()
            for m in re.finditer(r"^\s+def\s+(\w+)\s*=\s*\{", txt, re.M):
                name = m.group(1)
                if re.search(rf"\b{re.escape(name)}\s*\(", txt):
                    errors.append(f"{os.path.relpath(nf_path, REPO_ROOT)}: local closure {name}() must be a top-level def function")
        self.assertEqual(errors, [], "\n".join(errors[:25]))

    def test_no_optional_null_val_process_inputs(self):
        """Optional option params initialized to null must not be passed bare to process calls (crashes Nextflow 26)."""
        errors = []
        for wy_path in sorted(glob.glob(os.path.join(WRAPPERS_ROOT, "**", "wrapper", "wrapper.yaml"), recursive=True)):
            mn_path = os.path.join(os.path.dirname(wy_path), "main.nf")
            if not os.path.isfile(mn_path):
                continue
            with open(wy_path, encoding="utf-8") as fh:
                wy_lines = fh.read().splitlines()
            opt_params = {}
            cur = None
            in_params = False
            for line in wy_lines:
                if line == "params:":
                    in_params = True
                    continue
                if re.match(r"^[a-zA-Z_]+:", line):
                    in_params = False
                if not in_params:
                    continue
                m = re.match(r"^  ([a-zA-Z0-9_]+):$", line)
                if m:
                    cur = m.group(1)
                    opt_params[cur] = {}
                m2 = re.match(r"^    (kind|required):\s*(.+)$", line)
                if m2 and cur:
                    opt_params[cur][m2.group(1)] = m2.group(2).strip().strip("'\"")
            with open(mn_path, encoding="utf-8", errors="ignore") as fh:
                txt = fh.read()
            for p, spec in opt_params.items():
                if spec.get("kind") == "option" and spec.get("required") == "false":
                    if re.search(rf"^params\.{re.escape(p)}\s*=\s*null\s*$", txt, re.M):
                        # Strip guarded `params.p ? file(params.p, ...) : []` before checking bare pass-through
                        cleaned = re.sub(rf"\bfile\(\s*params\.{re.escape(p)}\b", "file(GUARDED", txt)
                        if re.search(rf"[(,]\s*params\.{re.escape(p)}\s*[,)]", cleaned):
                            errors.append(f"{os.path.relpath(mn_path, REPO_ROOT)}: optional params.{p} = null passed bare")
        self.assertEqual(errors, [], "\n".join(errors[:25]))

    def test_subworkflow_wrappers_include_parent_nextflow_config(self):
        """Subworkflow wrappers must includeConfig '../nextflow.config' whenever the parent subworkflow ships one."""
        errors = []
        sub_root = os.path.join(WRAPPERS_ROOT, "subworkflows", "nf-core")
        for cfg in sorted(glob.glob(os.path.join(sub_root, "*", "nextflow.config"))):
            wcfg = os.path.join(os.path.dirname(cfg), "wrapper", "nextflow.config")
            if os.path.isfile(wcfg):
                with open(wcfg, encoding="utf-8") as fh:
                    if "includeConfig '../nextflow.config'" not in fh.read():
                        errors.append(f"{os.path.relpath(wcfg, REPO_ROOT)}: missing includeConfig '../nextflow.config'")
        self.assertEqual(errors, [], "\n".join(errors[:25]))

    def test_no_broken_publishdir_patterns(self):
        """publishDir.pattern must not contain uninterpolated $ variables or nested {..{..}..} globs."""
        errors = []
        for cfg in sorted(glob.glob(os.path.join(WRAPPERS_ROOT, "**", "wrapper", "nextflow.config"), recursive=True)):
            with open(cfg, encoding="utf-8", errors="ignore") as fh:
                txt = fh.read()
            for m in re.finditer(r"pattern:\s*'([^\n]*)'", txt):
                pat = m.group(1)
                if "$" in pat or re.search(r"\{[^}]*\{", pat) or "\\'" in pat:
                    errors.append(f"{os.path.relpath(cfg, REPO_ROOT)}: broken publishDir pattern {pat!r}")
        self.assertEqual(errors, [], "\n".join(errors[:25]))

    def test_no_phantom_params_in_module_wrappers(self):
        """Module wrappers must not declare phantom params parsed from comments or stageAs (e.g. params.s, params.to, params.for)."""
        errors = []
        phantom_names = {"s", "s_2", "to", "for", "gtf_2", "gtf_tbi_2"}
        mod_root = os.path.join(WRAPPERS_ROOT, "modules", "nf-core")
        for mn_path in sorted(glob.glob(os.path.join(mod_root, "**", "wrapper", "main.nf"), recursive=True)):
            parent_nf = os.path.join(os.path.dirname(os.path.dirname(mn_path)), "main.nf")
            if not os.path.isfile(parent_nf):
                continue
            with open(mn_path, encoding="utf-8", errors="ignore") as fh:
                txt = fh.read()
            with open(parent_nf, encoding="utf-8", errors="ignore") as fh:
                ptxt = fh.read()
            m_inp = re.search(r"\binput:\s*\n(.*?)(?:\n\s*(?:output:|when:|script:|shell:|exec:))", ptxt, re.S)
            inp_clean = ""
            if m_inp:
                inp_clean = re.sub(r"//.*$", "", m_inp.group(1), flags=re.M)
                inp_clean = re.sub(r"stageAs\s*:\s*['\"][^'\"]*['\"]", "", inp_clean)
            for m in re.finditer(r"^params\.([a-zA-Z0-9_]+)\s*=", txt, re.M):
                pname = m.group(1)
                if pname in phantom_names and not re.search(rf"\b{re.escape(pname)}\b", inp_clean):
                    errors.append(f"{os.path.relpath(mn_path, REPO_ROOT)}: phantom param params.{pname}")
        self.assertEqual(errors, [], "\n".join(errors[:25]))

    def test_optional_secondary_path_inputs_are_guarded(self):
        """Generated module wrappers must guard upstream-optional secondary path inputs instead of calling Channel.fromPath unconditionally."""
        errors = []
        mod_root = os.path.join(WRAPPERS_ROOT, "modules")
        for mn_path in sorted(glob.glob(os.path.join(mod_root, "**", "wrapper", "main.nf"), recursive=True)):
            parent_nf = os.path.join(os.path.dirname(os.path.dirname(mn_path)), "main.nf")
            if not os.path.isfile(parent_nf):
                continue
            with open(mn_path, encoding="utf-8", errors="ignore") as fh:
                wtxt = fh.read()
            if "Generated by scripts/generate-wrappers.py" not in wtxt:
                continue
            with open(parent_nf, encoding="utf-8", errors="ignore") as fh:
                utxt = fh.read()
            m_in = re.search(r"^\s*input:\s*\n(.*?)(?=^\s*(?:output|when|script|shell|exec):)", utxt, re.M | re.S)
            m_sc = re.search(r"^\s*script:\s*\n(.*?)(?=^\s*stub:|\Z)", utxt, re.M | re.S)
            if not (m_in and m_sc):
                continue
            in_lines = [l.strip() for l in m_in.group(1).splitlines() if l.strip() and not l.strip().startswith("//")]
            sc_txt = m_sc.group(1)
            for idx, line in enumerate(in_lines):
                if idx == 0:
                    continue
                for pm in re.finditer(r"path\s*\(\s*([A-Za-z_]\w*)\b|\bpath\s+([A-Za-z_]\w*)\b", line):
                    v = pm.group(1) or pm.group(2)
                    if not (
                        re.search(rf"(?<![A-Za-z0-9_.]){re.escape(v)}\s*\?", sc_txt)
                        or re.search(rf"if\s*\(\s*!?\s*{re.escape(v)}\b", sc_txt)
                    ):
                        continue
                    pat_s = re.compile(rf"^    {re.escape(v)}_ch = Channel\.fromPath\(params\.{re.escape(v)}, checkIfExists: true\)$", re.M)
                    pat_m = re.compile(
                        rf"^    {re.escape(v)}_ch = Channel\n        \.fromPath\(params\.{re.escape(v)}, checkIfExists: true\)\n        \.map \{{ f -> \[\[id: f\.simpleName\], f\] \}}$",
                        re.M,
                    )
                    if pat_s.search(wtxt) or pat_m.search(wtxt):
                        errors.append(f"{os.path.relpath(mn_path, REPO_ROOT)}: unguarded optional secondary input params.{v}")
        self.assertEqual(errors, [], "\n".join(errors[:25]))

    def test_input_output_name_collision_guarded(self):
        """Module wrappers whose upstream process rejects identical input/output names must set ext.prefix or disambiguate meta.id."""
        errors = []
        mod_root = os.path.join(WRAPPERS_ROOT, "modules")
        for mn_path in sorted(glob.glob(os.path.join(mod_root, "**", "wrapper", "main.nf"), recursive=True)):
            parent_nf = os.path.join(os.path.dirname(os.path.dirname(mn_path)), "main.nf")
            cfg_path = os.path.join(os.path.dirname(mn_path), "nextflow.config")
            if not os.path.isfile(parent_nf) or not os.path.isfile(cfg_path):
                continue
            with open(parent_nf, encoding="utf-8", errors="ignore") as fh:
                utxt = fh.read()
            if not re.search(r"Input and output names are the same|input and output files cannot be the same", utxt, re.I):
                continue
            with open(mn_path, encoding="utf-8", errors="ignore") as fh:
                wtxt = fh.read()
            with open(cfg_path, encoding="utf-8", errors="ignore") as fh:
                ctxt = fh.read()
            has_ext_prefix = bool(re.search(r"ext\.prefix\s*=", ctxt))
            uses_bare_name = bool(re.search(r"id\s*:\s*[A-Za-z_]\w*\.(?:simpleName|baseName)\s*[,\]\}]", wtxt))
            uses_from_pairs = bool(re.search(r"fromFilePairs\(", wtxt))
            if not has_ext_prefix and (uses_bare_name or uses_from_pairs):
                errors.append(f"{os.path.relpath(cfg_path, REPO_ROOT)}: missing ext.prefix disambiguation for upstream input/output collision guard")
        self.assertEqual(errors, [], "\n".join(errors[:25]))

    def test_no_unflattened_collect_with_groups_size(self):
        """Nextflow .collect() flattens tuples by default; checking groups.size() requires .collect(flat: false)."""
        errors = []
        for mn_path in sorted(glob.glob(os.path.join(WRAPPERS_ROOT, "**", "wrapper", "main.nf"), recursive=True)):
            with open(mn_path, encoding="utf-8", errors="ignore") as fh:
                wtxt = fh.read()
            if ".collect()" in wtxt and "groups.size()" in wtxt:
                errors.append(f"{os.path.relpath(mn_path, REPO_ROOT)}: uses .collect() (flattening) with groups.size(); use .collect(flat: false)")
        self.assertEqual(errors, [], "\n".join(errors[:25]))

    def test_fastq_direct_output_prefix_disambiguated(self):
        """Module wrappers whose upstream process writes directly to ${prefix}.fastq(.gz) must set ext.prefix to avoid symlink truncation."""
        errors = []
        mod_root = os.path.join(WRAPPERS_ROOT, "modules")
        for cfg_path in sorted(glob.glob(os.path.join(mod_root, "**", "wrapper", "nextflow.config"), recursive=True)):
            with open(cfg_path, encoding="utf-8", errors="ignore") as fh:
                ctxt = fh.read()
            if re.search(r"ext\.prefix\s*=", ctxt):
                continue
            parent_nf = os.path.join(os.path.dirname(os.path.dirname(cfg_path)), "main.nf")
            if not os.path.isfile(parent_nf):
                continue
            with open(parent_nf, encoding="utf-8", errors="ignore") as fh:
                utxt = fh.read().split("stub:")[0]
            if re.search(r"(?:--output|-o|>)\s*[\"']?\$\{?prefix\}?\.(?:fastq|fq)(?:\.gz)?\b", utxt):
                errors.append(f"{os.path.relpath(cfg_path, REPO_ROOT)}: missing ext.prefix for direct FASTQ output (symlink overwrite risk)")
        self.assertEqual(errors, [], "\n".join(errors[:25]))

    def test_same_extension_direct_output_prefix_disambiguated(self):
        """Module wrappers whose upstream process takes and writes the same file extension directly via ${prefix}<ext> must set ext.prefix."""
        exts = [
            ".bam", ".cram", ".sam", ".vcf.gz", ".vcf", ".bcf", ".bcf.gz",
            ".fa", ".fa.gz", ".fasta", ".fasta.gz", ".fna", ".fna.gz",
            ".bed", ".bed.gz", ".gtf", ".gff", ".gff3", ".h5ad", ".tsv", ".csv", ".txt",
        ]
        hints = {
            ".bam": ["bam"], ".cram": ["cram"], ".sam": ["sam"],
            ".vcf.gz": ["vcf"], ".vcf": ["vcf"], ".bcf": ["bcf", "vcf"], ".bcf.gz": ["bcf", "vcf"],
            ".fa": ["fasta", "fa", "contigs", "assembly", "genome", "seqs", "scaffolds"],
            ".fa.gz": ["fasta", "fa", "contigs", "assembly", "genome", "seqs", "scaffolds"],
            ".fasta": ["fasta", "fa", "contigs", "assembly", "genome", "seqs", "scaffolds"],
            ".fasta.gz": ["fasta", "fa", "contigs", "assembly", "genome", "seqs", "scaffolds"],
            ".fna": ["fasta", "fna", "fa", "genome"], ".fna.gz": ["fasta", "fna", "fa", "genome"],
            ".bed": ["bed"], ".bed.gz": ["bed"], ".gtf": ["gtf", "gff"], ".gff": ["gff", "gtf"], ".gff3": ["gff", "gff3"],
            ".h5ad": ["h5ad", "anndata", "adata"], ".tsv": ["tsv", "table", "matrix"], ".csv": ["csv", "table", "matrix"], ".txt": ["txt"],
        }
        errors = []
        mod_root = os.path.join(WRAPPERS_ROOT, "modules")
        for cfg_path in sorted(glob.glob(os.path.join(mod_root, "**", "wrapper", "nextflow.config"), recursive=True)):
            with open(cfg_path, encoding="utf-8", errors="ignore") as fh:
                ctxt = fh.read()
            if re.search(r"ext\.prefix\s*=", ctxt):
                continue
            parent_nf = os.path.join(os.path.dirname(os.path.dirname(cfg_path)), "main.nf")
            if not os.path.isfile(parent_nf):
                continue
            with open(parent_nf, encoding="utf-8", errors="ignore") as fh:
                utxt = fh.read()
            in_m = re.search(r"input:(.*?)output:", utxt, re.S)
            out_m = re.search(r"output:(.*?)(?:when:|script:|exec:)", utxt, re.S)
            if not in_m or not out_m:
                continue
            in_lower = " ".join(re.findall(r"path\(\s*([a-zA-Z0-9_]+)", in_m.group(1))).lower()
            out_sec = out_m.group(1)
            for ext in exts:
                if re.search(r"\$\{?prefix\}?" + re.escape(ext) + r"(?=[\s\"'\\;\)])", utxt):
                    if any(h in in_lower for h in hints[ext]):
                        if re.search(r"path\([^)]*[\"']\*" + re.escape(ext) + r"[\"']", out_sec):
                            errors.append(
                                f"{os.path.relpath(cfg_path, REPO_ROOT)}: missing ext.prefix for same-extension direct output ({ext})"
                            )
                            break
        self.assertEqual(errors, [], "\n".join(errors[:25]))

    def test_meta_single_end_and_list_reads_propagated(self):
        """Module wrappers whose upstream process branches on meta.single_end or reads instanceof List must propagate single_end or pair/collect reads."""
        exempt = {
            "nf-core/bbmap/bbsplit",
            "nf-core/cat/fastq",
            "nf-core/coptr/map",
            "nf-core/krakenuniq/preloadedkrakenuniq",
            "nf-core/rtgtools/format",
            "nf-core/samtools/import",
        }
        errors = []
        mod_root = os.path.join(WRAPPERS_ROOT, "modules")
        for mn_path in sorted(glob.glob(os.path.join(mod_root, "**", "wrapper", "main.nf"), recursive=True)):
            mod_dir = os.path.dirname(os.path.dirname(mn_path))
            mod_id = os.path.relpath(mod_dir, mod_root).replace(os.sep, "/")
            if mod_id in exempt:
                continue
            parent_nf = os.path.join(mod_dir, "main.nf")
            if not os.path.isfile(parent_nf):
                continue
            with open(parent_nf, encoding="utf-8", errors="ignore") as fh:
                utxt = fh.read()
            with open(mn_path, encoding="utf-8", errors="ignore") as fh:
                wtxt = fh.read()
            if "meta.single_end" in utxt and "single_end" not in wtxt and "fromFilePairs" not in wtxt:
                errors.append(f"{os.path.relpath(mn_path, REPO_ROOT)}: upstream uses meta.single_end without wrapper propagation")
            elif re.search(r"\b(reads|fastq)\s+instanceof\s+List\b", utxt) and "fromFilePairs" not in wtxt and ".collect(" not in wtxt:
                errors.append(f"{os.path.relpath(mn_path, REPO_ROOT)}: upstream checks reads instanceof List without fromFilePairs or .collect()")
        self.assertEqual(errors, [], "\n".join(errors[:25]))

    def test_no_control_characters_in_wrapper_files(self):
        """Wrapper adapter files must not contain stray ASCII control bytes (e.g. regex backreference corruption)."""
        errors = []
        for path in sorted(glob.glob(os.path.join(WRAPPERS_ROOT, "**", "wrapper", "*"), recursive=True)):
            if not os.path.isfile(path):
                continue
            with open(path, "rb") as fh:
                data = fh.read()
            if any(b < 9 or (13 < b < 32) for b in data):
                errors.append(os.path.relpath(path, REPO_ROOT))
        self.assertEqual(errors, [], f"Control bytes found in wrapper files: {errors[:25]}")

    def test_no_expired_biocontainers_pro_without_docker_fallback(self):
        """Module and workflow wrappers whose upstream processes reference containers.biocontainers.pro must set ext.singularity_pull_docker_container = true."""
        errors = []
        for tier in ("modules", "workflows"):
            tier_root = os.path.join(WRAPPERS_ROOT, tier)
            for cfg_path in sorted(glob.glob(os.path.join(tier_root, "**", "wrapper", "nextflow.config"), recursive=True)):
                pkg_dir = os.path.dirname(os.path.dirname(cfg_path))
                uses_expired = False
                for nf_path in glob.glob(os.path.join(pkg_dir, "**", "*.nf"), recursive=True):
                    if f"{os.sep}wrapper{os.sep}" in nf_path:
                        continue
                    with open(nf_path, encoding="utf-8", errors="ignore") as fh:
                        if "containers.biocontainers.pro" in fh.read():
                            uses_expired = True
                            break
                if not uses_expired:
                    continue
                with open(cfg_path, encoding="utf-8", errors="ignore") as fh:
                    ctxt = fh.read()
                if not re.search(r"ext\.singularity_pull_docker_container\s*=\s*true", ctxt):
                    errors.append(
                        f"{os.path.relpath(cfg_path, REPO_ROOT)}: upstream uses containers.biocontainers.pro without ext.singularity_pull_docker_container = true"
                    )
        self.assertEqual(errors, [], "\n".join(errors[:25]))

    def test_subworkflow_wrappers_preserve_upstream_ext_prefix(self):
        """Subworkflow wrappers must preserve ext.prefix disambiguation from upstream tests/nextflow.config to avoid chained-step filename collisions."""
        def _parse_withname_blocks(text):
            blocks = []
            for m in re.finditer(r"withName\s*:\s*['\"]?([^\s'\"\{]+)['\"]?\s*\{", text):
                name = m.group(1)
                i = m.end()
                depth = 1
                in_quote = None
                while i < len(text) and depth > 0:
                    ch = text[i]
                    if in_quote:
                        if ch == "\\" and i + 1 < len(text):
                            i += 2
                            continue
                        if ch == in_quote:
                            in_quote = None
                    else:
                        if ch == "/" and i + 1 < len(text) and text[i + 1] == "/":
                            nl = text.find("\n", i + 2)
                            i = len(text) if nl == -1 else nl + 1
                            continue
                        if ch == "/" and i + 1 < len(text) and text[i + 1] == "*":
                            end_comment = text.find("*/", i + 2)
                            i = len(text) if end_comment == -1 else end_comment + 2
                            continue
                        if ch in ("'", '"'):
                            in_quote = ch
                        elif ch == "{":
                            depth += 1
                        elif ch == "}":
                            depth -= 1
                    i += 1
                blocks.append((name, text[m.end():i - 1]))
            return blocks

        errors = []
        subwf_root = os.path.join(WRAPPERS_ROOT, "subworkflows")
        for cfg_path in sorted(glob.glob(os.path.join(subwf_root, "**", "wrapper", "nextflow.config"), recursive=True)):
            pkg_dir = os.path.dirname(os.path.dirname(cfg_path))
            tcfg = os.path.join(pkg_dir, "tests", "nextflow.config")
            if not os.path.isfile(tcfg):
                continue
            with open(tcfg, encoding="utf-8", errors="ignore") as fh:
                t_blocks = _parse_withname_blocks(fh.read())
            with open(cfg_path, encoding="utf-8", errors="ignore") as fh:
                combined = fh.read()
            pcfg = os.path.join(pkg_dir, "nextflow.config")
            if os.path.isfile(pcfg):
                with open(pcfg, encoding="utf-8", errors="ignore") as fh:
                    combined += "\n" + fh.read()
            c_blocks = _parse_withname_blocks(combined)
            for name, body in t_blocks:
                if "ext.prefix" not in body:
                    continue
                has_p = any(
                    "ext.prefix" in cb
                    for cn, cb in c_blocks
                    if cn == name or name.endswith(":" + cn) or cn.endswith(":" + name)
                )
                if not has_p:
                    errors.append(
                        f"{os.path.relpath(cfg_path, REPO_ROOT)}: missing ext.prefix for {name} (declared in tests/nextflow.config)"
                    )
        self.assertEqual(errors, [], "\n".join(errors[:25]))


if __name__ == "__main__":
    unittest.main()
