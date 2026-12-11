import assert from 'node:assert/strict'
import { execFileSync } from 'node:child_process'
import { resolve } from 'node:path'
import { fileURLToPath } from 'node:url'
import test from 'node:test'

const root = resolve(fileURLToPath(new URL('..', import.meta.url)))

const PYTHON_AST_CHECK = `
import ast, glob, json

ALLOWLIST_SHELL_TRUE = {
    # Explicit user-configured external OCR shell template (LIT_PDF_OCR_CMD)
    "resources/plugins/literature-library/skills/manage-library/scripts/lib/pdf_extract.py",
}

violations = []
for p in sorted(glob.glob("resources/plugins/**/skills/**/*.py", recursive=True)):
    rel = p.replace("\\\\", "/")
    src = open(p, encoding="utf-8").read()
    tree = ast.parse(src, filename=rel)
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        if isinstance(node.func, ast.Attribute) and node.func.attr in ("read_text", "write_text"):
            if "encoding" not in {kw.arg for kw in node.keywords}:
                violations.append(f"{rel}:{node.lineno}: {node.func.attr}() missing encoding='utf-8'")
        elif isinstance(node.func, ast.Name) and node.func.id == "open":
            kws = {kw.arg for kw in node.keywords}
            mode = None
            if len(node.args) >= 2 and isinstance(node.args[1], ast.Constant) and isinstance(node.args[1].value, str):
                mode = node.args[1].value
            for kw in node.keywords:
                if kw.arg == "mode" and isinstance(kw.value, ast.Constant) and isinstance(kw.value.value, str):
                    mode = kw.value.value
            if not (mode and "b" in mode) and "encoding" not in kws:
                violations.append(f"{rel}:{node.lineno}: text open() missing encoding='utf-8'")
        for kw in node.keywords:
            if kw.arg == "shell" and isinstance(kw.value, ast.Constant) and kw.value.value is True:
                if rel not in ALLOWLIST_SHELL_TRUE:
                    violations.append(f"{rel}:{node.lineno}: non-portable subprocess shell=True")

print(json.dumps(violations))
`

test('all plugin skill Python scripts satisfy W-05 UTF-8 encoding and shell portability rules', () => {
  const pyBin = process.platform === 'win32' ? 'python' : 'python3'
  const out = execFileSync(pyBin, ['-c', PYTHON_AST_CHECK], {
    cwd: root,
    encoding: 'utf8',
  })
  const violations = JSON.parse(out)
  assert.deepEqual(violations, [])
})
