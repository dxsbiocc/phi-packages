#!/usr/bin/env node
/**
 * Release helper for phi-packages.
 *
 * Usage:
 *   node scripts/release.mjs <patch|minor|major|X.Y.Z> [--dry-run] [--tag] [--allow-dirty]
 *
 * What it does:
 *   1. Validates CLI flags and target semver (rejects unknown flags, same version, or downgrades).
 *   2. Checks git working tree (unless --allow-dirty) and verifies tag does not already exist.
 *   3. Verifies CHANGELOG.md has a dated `## [<version>] - YYYY-MM-DD` section.
 *   4. Runs Python wrapper format & plugin alignment CI guards BEFORE mutating package.json.
 *   5. Bumps `version` in package.json (skipped in --dry-run) and runs release-version tests
 *      (rolling back package.json if validation fails).
 *   6. With `--tag`, commits ONLY `package.json` + `CHANGELOG.md` via `git commit --only`
 *      and creates annotated tag `v<version>`. Never pushes automatically.
 */

import { execFileSync } from 'node:child_process'
import { readFileSync, writeFileSync } from 'node:fs'
import { dirname, resolve } from 'node:path'
import { fileURLToPath } from 'node:url'

const repoRoot = resolve(dirname(fileURLToPath(import.meta.url)), '..')
const pkgPath = resolve(repoRoot, 'package.json')
const changelogPath = resolve(repoRoot, 'CHANGELOG.md')

const SEMVER_RE = /^(\d+)\.(\d+)\.(\d+)(?:-([0-9A-Za-z.-]+))?$/
const KNOWN_FLAGS = new Set(['--dry-run', '--tag', '--allow-dirty', '--help', '-h'])

function parseArgs(argv) {
  const flags = new Set()
  const positional = []
  for (const arg of argv) {
    if (arg.startsWith('-')) {
      if (!KNOWN_FLAGS.has(arg)) {
        throw new Error(`Unknown flag "${arg}". Supported flags: --dry-run, --tag, --allow-dirty`)
      }
      flags.add(arg)
    } else {
      positional.push(arg)
    }
  }
  if (positional.length > 1) {
    throw new Error(`Unexpected extra arguments: ${positional.slice(1).join(' ')}`)
  }
  return { target: positional[0], flags }
}

function comparePrerelease(left, right) {
  const leftParts = left.split('.')
  const rightParts = right.split('.')
  const len = Math.max(leftParts.length, rightParts.length)
  for (let i = 0; i < len; i++) {
    const a = leftParts[i]
    const b = rightParts[i]
    if (a === undefined) return -1
    if (b === undefined) return 1
    if (a === b) continue
    const aNum = /^\d+$/.test(a)
    const bNum = /^\d+$/.test(b)
    if (aNum && bNum) return Number(a) - Number(b)
    if (aNum) return -1
    if (bNum) return 1
    return a < b ? -1 : 1
  }
  return 0
}

function compareSemver(left, right) {
  const lm = left.match(SEMVER_RE)
  const rm = right.match(SEMVER_RE)
  if (!lm || !rm) throw new Error(`Invalid semver comparison: ${left} vs ${right}`)
  for (let i = 1; i <= 3; i++) {
    const diff = Number(lm[i]) - Number(rm[i])
    if (diff !== 0) return diff
  }
  const lPre = lm[4]
  const rPre = rm[4]
  if (!lPre && rPre) return 1
  if (lPre && !rPre) return -1
  if (lPre && rPre) return comparePrerelease(lPre, rPre)
  return 0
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

  const originalPkgRaw = readFileSync(pkgPath, 'utf8')
  const pkg = JSON.parse(originalPkgRaw)
  const nextVersion = resolveVersion(pkg.version, target)
  if (compareSemver(nextVersion, pkg.version) <= 0) {
    throw new Error(
      `Target version ${nextVersion} must be strictly greater than current version ${pkg.version}.`
    )
  }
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
  const headingMatch = headingRe.exec(changelog)
  if (!headingMatch) {
    const today = new Date().toISOString().slice(0, 10)
    throw new Error(
      `CHANGELOG.md is missing a dated section "## [${nextVersion}] - ${today}". Add release notes before running release.mjs.`
    )
  }
  const sectionRest = changelog.slice(headingMatch.index + headingMatch[0].length)
  const nextHeadingIdx = sectionRest.search(/^## \[/m)
  const sectionBody = (nextHeadingIdx === -1 ? sectionRest : sectionRest.slice(0, nextHeadingIdx)).trim()
  if (!sectionBody) {
    throw new Error(
      `CHANGELOG.md section "## [${nextVersion}]" is empty. Add release notes before running release.mjs.`
    )
  }

  console.log('Running wrapper format and plugin alignment CI guards...')
  run('python3', [
    '-B',
    '-m',
    'unittest',
    'tests/test_wrapper_format.py',
    'tests/test_plugin_workflow_alignment.py'
  ])

  if (!dryRun) {
    pkg.version = nextVersion
    writeFileSync(pkgPath, `${JSON.stringify(pkg, null, 2)}\n`, 'utf8')
    console.log(`Updated package.json version -> ${nextVersion}`)
    try {
      console.log('Running release-version tests...')
      run('node', ['--test', 'tests/release-version.test.mjs'])
    } catch (err) {
      writeFileSync(pkgPath, originalPkgRaw, 'utf8')
      throw err
    }
  }

  if (createTag) {
    if (dryRun) {
      console.log(`[dry-run] Would commit package.json + CHANGELOG.md and create tag ${tagName}`)
    } else {
      run('git', [
        'commit',
        '--only',
        '-m',
        `chore(release): ${tagName}`,
        '--',
        'package.json',
        'CHANGELOG.md'
      ])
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
