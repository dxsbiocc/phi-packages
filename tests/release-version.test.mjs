import assert from 'node:assert/strict'
import { existsSync, readFileSync } from 'node:fs'
import { dirname, resolve } from 'node:path'
import test from 'node:test'
import { fileURLToPath } from 'node:url'

import { readPackageVersion } from '../scripts/prepare-catalog.mjs'

const repoRoot = resolve(dirname(fileURLToPath(import.meta.url)), '..')

test('package.json declares a valid semver release version', () => {
  const version = readPackageVersion(repoRoot)
  assert.match(version, /^\d+\.\d+\.\d+(?:-[0-9A-Za-z.-]+)?$/)
})

test('CHANGELOG.md documents the current package.json release version', () => {
  const version = readPackageVersion(repoRoot)
  const changelogPath = resolve(repoRoot, 'CHANGELOG.md')
  assert.ok(existsSync(changelogPath), 'CHANGELOG.md must exist at repository root')
  const content = readFileSync(changelogPath, 'utf8')
  const heading = new RegExp(`^## \\[${version.replaceAll('.', '\\.')}\\] - \\d{4}-\\d{2}-\\d{2}$`, 'm')
  assert.match(
    content,
    heading,
    `CHANGELOG.md must contain a dated heading "## [${version}] - YYYY-MM-DD"`
  )
})
