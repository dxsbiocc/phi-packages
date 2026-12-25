#!/usr/bin/env node
/**
 * Release helper for phi-packages.
 *
 * Usage:
 *   node scripts/release.mjs <patch|minor|major|X.Y.Z> [--dry-run] [--tag] [--allow-dirty]
 *
 * What it does:
 *   1. Validates target semver and checks git working tree (unless --allow-dirty).
 *   2. Verifies CHANGELOG.md has a dated `## [<version>] - YYYY-MM-DD` section.
 *   3. Bumps `version` in package.json (skipped in --dry-run).
 *   4. Runs wrapper format CI (`tests/test_wrapper_format.py`) and release-version tests.
 *   5. With `--tag`, commits `package.json` + `CHANGELOG.md` and creates annotated tag `v<version>`.
 *      (Never pushes automatically; prints the exact `git push` command for review.)
 */

import { execFileSync } from 'node:child_process'
import { readFileSync, writeFileSync } from 'node:fs'
import { dirname, resolve } from 'node:path'
import { fileURLToPath } from 'node:url'

const repoRoot = resolve(dirname(fileURLToPath(import.meta.url)), '..')
const pkgPath = resolve(repoRoot, 'package.json')
const changelogPath = resolve(repoRoot, 'CHANGELOG.md')

const SEMVER_RE = /^(\d+)\.(\d+)\.(\d+)(?:-[0-9A-Za-z.-]+)?$/

function parseArgs(argv) {
  const flags = new Set()
  const positional = []
  for (const arg of argv) {
    if (arg.startsWith('--')) flags.add(arg)
    else positional.push(arg)
  }
  return { target: positional[0], flags }
}

function resolveVersion(current, target) {
  const m = current.match(SEMVER_RE)
  if (!m) throw new Error(`Current package.json version is not valid semver: ${current}`)
  const [major, minor, patch] = [Number(m[1]), Number(m[2]), Number(m[3])]
  if (target === 'patch') return `${major}.${minor}.${patch + 1}`
  if (target === 'minor') return `${major}.${minor + 1}.0`
  if (target === 'major') return `${major + 1}.0.0`
  if (SEMVER_RE.test(target)) return target
  throw new Error(`Invalid version target "${target}". Use patch, minor, major, or X.Y.Z.`)
}

function run(cmd, args, opts = {}) {
  return execFileSync(cmd, args, { cwd: repoRoot, stdio: 'inherit', ...opts })
}

function runCapture(cmd, args) {
  return execFileSync(cmd, args, { cwd: repoRoot, encoding: 'utf8' }).trim()
}

function main() {
  const { target, flags } = parseArgs(process.argv.slice(2))
  if (!target || flags.has('--help') || flags.has('-h')) {
    console.log(
      'Usage: node scripts/release.mjs <patch|minor|major|X.Y.Z> [--dry-run] [--tag] [--allow-dirty]'
    )
    process.exit(target ? 0 : 1)
  }

  const dryRun = flags.has('--dry-run')
  const createTag = flags.has('--tag')
  const allowDirty = flags.has('--allow-dirty')

  const pkg = JSON.parse(readFileSync(pkgPath, 'utf8'))
  const nextVersion = resolveVersion(pkg.version, target)
  const tagName = `v${nextVersion}`

  console.log(`Release: ${pkg.version} -> ${nextVersion} (${tagName})${dryRun ? ' [dry-run]' : ''}`)

  if (!allowDirty) {
    const status = runCapture('git', ['status', '--porcelain'])
    if (status) {
      throw new Error(
        `Working tree is not clean. Commit/stash changes first or pass --allow-dirty:\n${status}`
      )
    }
  }

  const existingTags = runCapture('git', ['tag', '--list', tagName])
  if (existingTags === tagName) {
    throw new Error(`Git tag ${tagName} already exists.`)
  }

  const changelog = readFileSync(changelogPath, 'utf8')
  const headingRe = new RegExp(
    `^## \\[${nextVersion.replaceAll('.', '\\.')}\\] - \\d{4}-\\d{2}-\\d{2}$`,
    'm'
  )
  if (!headingRe.test(changelog)) {
    const today = new Date().toISOString().slice(0, 10)
    throw new Error(
      `CHANGELOG.md is missing a dated section "## [${nextVersion}] - ${today}". Add release notes before running release.mjs.`
    )
  }

  if (!dryRun) {
    pkg.version = nextVersion
    writeFileSync(pkgPath, `${JSON.stringify(pkg, null, 2)}\n`, 'utf8')
    console.log(`Updated package.json version -> ${nextVersion}`)
  }

  console.log('Running wrapper format CI...')
  run('python3', ['-B', '-m', 'unittest', 'tests/test_wrapper_format.py'])

  if (!dryRun) {
    console.log('Running release-version tests...')
    run('node', ['--test', 'tests/release-version.test.mjs'])
  }

  if (createTag) {
    if (dryRun) {
      console.log(`[dry-run] Would commit package.json + CHANGELOG.md and create tag ${tagName}`)
    } else {
      run('git', ['add', 'package.json', 'CHANGELOG.md'])
      run('git', ['commit', '-m', `chore(release): ${tagName}`])
      run('git', ['tag', '-a', tagName, '-m', `Release ${tagName}`])
      console.log(`Created commit and annotated tag ${tagName}.`)
      console.log(`Next: git push origin main ${tagName}`)
    }
  } else {
    console.log(
      dryRun
        ? 'Dry-run checks passed.'
        : `Ready to commit and tag ${tagName} (re-run with --tag or commit manually).`
    )
  }
}

try {
  main()
} catch (err) {
  console.error(`Error: ${err.message}`)
  process.exit(1)
}
