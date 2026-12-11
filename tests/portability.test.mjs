import assert from 'node:assert/strict'
import { execFileSync } from 'node:child_process'
import { existsSync, readdirSync, readFileSync } from 'node:fs'
import { join, relative, resolve } from 'node:path'
import { fileURLToPath } from 'node:url'
import test from 'node:test'

const root = resolve(fileURLToPath(new URL('..', import.meta.url)))

function walkPyFiles(dir, out = []) {
  if (!existsSync(dir)) return out
  for (const entry of readdirSync(dir, { withFileTypes: true })) {
    if (entry.name === '__pycache__' || entry.name === '.DS_Store') continue
    const full = join(dir, entry.name)
    if (entry.isDirectory()) walkPyFiles(full, out)
    else if (entry.name.endsWith('.py')) out.push(full)
  }
  return out
}

test('resources/lib/phikit satisfies W-05 cross-platform portability rules', () => {
  const phikitDir = join(root, 'resources/lib/phikit/python/phikit')
  const pyFiles = walkPyFiles(phikitDir)
  assert.ok(pyFiles.length >= 6, 'expected phikit Python modules to exist')

  const violations = []
  for (const file of pyFiles) {
    const src = readFileSync(file, 'utf8')
    const rel = relative(root, file)
    if (/\.(read_text|write_text)\(\s*\)/.test(src)) {
      violations.push(`${rel}: read_text/write_text without explicit encoding`)
    }
    if (/\bshell\s*=\s*True\b/.test(src)) {
      violations.push(`${rel}: subprocess shell=True is non-portable`)
    }
    if (/\bhashlib\.sha256\([^)]*\.read_bytes\(\)\)/.test(src)) {
      violations.push(`${rel}: whole-file read_bytes() hashing violates B-03`)
    }
  }
  assert.deepEqual(violations, [])
})

test('vendor-phikit.mjs --check passes with zero drift', () => {
  const out = execFileSync(process.execPath, [join(root, 'scripts/vendor-phikit.mjs'), '--check'], {
    cwd: root,
    encoding: 'utf8',
  })
  assert.match(out, /^phikit \d+\.\d+\.\d+/)
})
