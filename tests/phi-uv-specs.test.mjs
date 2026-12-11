import test from 'node:test'
import assert from 'node:assert/strict'
import { existsSync, globSync, readFileSync } from 'node:fs'
import { dirname, join, resolve } from 'node:path'

const ROOT = resolve(import.meta.dirname, '..')
const pySpecs = globSync(join(ROOT, 'resources/plugins/*/environments/*/pyproject.toml')).sort()

test('all Python environments have uv pyproject.toml specs with no-build enforced', () => {
  assert.equal(pySpecs.length, 20, `expected 20 Python uv specs, found ${pySpecs.length}`)

  for (const file of pySpecs) {
    const raw = readFileSync(file, 'utf8')
    assert.match(raw, /^no-build\s*=\s*true\s*$/m, `${file}: must enforce no-build = true`)
    assert.match(raw, /^requires-python\s*=\s*">=3\.12,<3\.13"\s*$/m, `${file}: must pin Python 3.12`)
    assert.doesNotMatch(raw, /"scrublet"/, `${file}: must not depend on scrublet (use scanpy.pp.scrublet)`)
    assert.doesNotMatch(raw, /bioconda/i, `${file}: must not reference bioconda`)
  }
})

test('single-cell-atac declares win-x64 unavailable with signac alternative', () => {
  const unavailFile = join(ROOT, 'resources/plugins/single-cell-atac/environments/single-cell-atac/win-x64.unavailable.json')
  assert.ok(existsSync(unavailFile), 'single-cell-atac must have win-x64.unavailable.json')
  const data = JSON.parse(readFileSync(unavailFile, 'utf8'))
  assert.equal(data.platform, 'win-x64')
  assert.equal(data.alternative, 'signac')
  assert.ok(Array.isArray(data.modules) && data.modules.includes('snapatac2'))
})

test('spatial-transcriptomics configures dl.omicsagent.cn pypi-gapfill find-links', () => {
  const file = join(ROOT, 'resources/plugins/spatial-transcriptomics/environments/spatial-transcriptomics/pyproject.toml')
  const raw = readFileSync(file, 'utf8')
  assert.match(raw, /https:\/\/dl\.omicsagent\.cn\/pypi-gapfill\//)
})
