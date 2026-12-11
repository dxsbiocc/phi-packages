import test from 'node:test'
import assert from 'node:assert/strict'
import { existsSync, readdirSync, readFileSync } from 'node:fs'
import { join, resolve } from 'node:path'

const ROOT = resolve(import.meta.dirname, '..')
const RESOURCES_DIR = join(ROOT, 'resources')

function findFiles(dir, targetName, out = []) {
  for (const entry of readdirSync(dir, { withFileTypes: true })) {
    const full = join(dir, entry.name)
    if (entry.isDirectory()) findFiles(full, targetName, out)
    else if (entry.isFile() && entry.name === targetName) out.push(full)
  }
  return out
}

const rSpecs = findFiles(RESOURCES_DIR, 'r.yaml')

test('all R environments (including phi:base@1) have phi-r specs pinned to the unified immutable triplet', () => {
  assert.ok(rSpecs.length >= 4, `expected at least 4 r.yaml specs (phi-base + 3 plugins), found ${rSpecs.length}`)

  const rVersions = new Set()
  const biocVersions = new Set()
  const cranUrls = new Set()

  for (const file of rSpecs) {
    const raw = readFileSync(file, 'utf8')
    assert.match(raw, /^backend:\s*phi-r\s*$/m, `${file}: backend must be phi-r`)
    assert.doesNotMatch(raw, /cloud\.r-project\.org/i, `${file}: must not reference mutable cloud.r-project.org`)
    assert.match(raw, /platforms:.*darwin-arm64/m, `${file}: must include darwin-arm64`)
    assert.match(raw, /platforms:.*win-x64/m, `${file}: must include win-x64`)
    assert.match(raw, /https:\/\/dl\.omicsagent\.cn\/r-gapfill/, `${file}: must include dl.omicsagent.cn gapfill repo`)

    const rMatch = raw.match(/^r:\s*"?([^"\s]+)"?\s*$/m)
    const biocMatch = raw.match(/^bioconductor:\s*"?([^"\s]+)"?\s*$/m)
    const cranMatch = raw.match(/cran:\s*\n\s*url:\s*(\S+)/m)

    assert.ok(rMatch, `${file}: missing r version`)
    assert.ok(biocMatch, `${file}: missing bioconductor version`)
    assert.ok(cranMatch, `${file}: missing cran url`)
    assert.match(
      cranMatch[1],
      /^https:\/\/packagemanager\.posit\.co\/cran\/\d{4}-\d{2}-\d{2}$/,
      `${file}: cran url must be an immutable P3M date snapshot, got ${cranMatch[1]}`
    )

    rVersions.add(rMatch[1])
    biocVersions.add(biocMatch[1])
    cranUrls.add(cranMatch[1])

    const lockFile = join(file, '..', 'r.lock.json')
    if (existsSync(lockFile)) {
      const lockRaw = readFileSync(lockFile, 'utf8')
      assert.doesNotMatch(lockRaw, /cloud\.r-project\.org/i, `${lockFile}: lock must not reference cloud.r-project.org`)
      const lock = JSON.parse(lockRaw)
      assert.ok(lock.lockVersion >= 3, `${lockFile}: lockVersion must be >= 3`)
      assert.ok(Array.isArray(lock.roots) && lock.roots.length > 0, `${lockFile}: roots must be non-empty`)
    }
  }

  assert.equal(rVersions.size, 1, `all R environments must share one R version, got: ${[...rVersions].join(', ')}`)
  assert.equal(biocVersions.size, 1, `all R environments must share one Bioconductor release, got: ${[...biocVersions].join(', ')}`)
  assert.equal(cranUrls.size, 1, `all R environments must share one CRAN snapshot date, got: ${[...cranUrls].join(', ')}`)
})
