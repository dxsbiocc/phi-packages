#!/usr/bin/env node
/**
 * Vendor resources/lib/phikit into plugin skill scripts/_phikit/ directories,
 * or verify (--check) that all vendored _phikit/VERSION files match the current
 * phikit source SHA-256.
 *
 * Usage:
 *   node scripts/vendor-phikit.mjs --check
 *   node scripts/vendor-phikit.mjs --skill resources/plugins/<plugin>/skills/<skill>
 *   node scripts/vendor-phikit.mjs --all-existing
 */
import { createHash } from 'node:crypto'
import { cpSync, existsSync, mkdirSync, readdirSync, readFileSync, rmSync, writeFileSync } from 'node:fs'
import { join, relative, resolve } from 'node:path'
import { fileURLToPath } from 'node:url'

const ROOT = resolve(fileURLToPath(new URL('..', import.meta.url)))
const PHIKIT_SRC = join(ROOT, 'resources/lib/phikit/python/phikit')
const PLUGINS_DIR = join(ROOT, 'resources/plugins')

export function readPhikitVersion() {
  const initSrc = readFileSync(join(PHIKIT_SRC, '__init__.py'), 'utf8')
  const match = initSrc.match(/^__version__\s*=\s*["']([^"']+)["']/m)
  if (!match) throw new Error('Could not parse __version__ from phikit/__init__.py')
  return match[1]
}

export function computePhikitHash() {
  const files = []
  const walk = (dir) => {
    for (const entry of readdirSync(dir, { withFileTypes: true }).sort((a, b) => a.name.localeCompare(b.name))) {
      if (entry.name === '__pycache__' || entry.name === '.DS_Store') continue
      const full = join(dir, entry.name)
      if (entry.isDirectory()) walk(full)
      else files.push(full)
    }
  }
  walk(PHIKIT_SRC)
  const h = createHash('sha256')
  for (const f of files) {
    const rel = relative(PHIKIT_SRC, f).replace(/\\/g, '/')
    h.update(`FILE:${rel}\n`)
    h.update(readFileSync(f))
    h.update('\n')
  }
  return h.digest('hex')
}

export function findVendoredTargets() {
  const targets = []
  if (!existsSync(PLUGINS_DIR)) return targets
  for (const plugin of readdirSync(PLUGINS_DIR).sort()) {
    const skillsDir = join(PLUGINS_DIR, plugin, 'skills')
    if (!existsSync(skillsDir)) continue
    for (const skill of readdirSync(skillsDir).sort()) {
      const dest = join(skillsDir, skill, 'scripts', '_phikit')
      if (existsSync(dest)) targets.push(dest)
    }
  }
  return targets
}

export function vendorIntoSkill(skillDir) {
  const scriptsDir = join(resolve(ROOT, skillDir), 'scripts')
  if (!existsSync(scriptsDir)) {
    throw new Error(`Missing scripts/ directory in skill: ${skillDir}`)
  }
  const dest = join(scriptsDir, '_phikit')
  rmSync(dest, { recursive: true, force: true })
  mkdirSync(dest, { recursive: true })
  cpSync(PHIKIT_SRC, dest, {
    recursive: true,
    filter: (src) => !src.includes('__pycache__') && !src.endsWith('.pyc'),
  })
  const version = readPhikitVersion()
  const sha256 = computePhikitHash()
  writeFileSync(join(dest, 'VERSION'), `version=${version}\nsha256=${sha256}\n`, 'utf8')
  return { dest, version, sha256 }
}

function checkAll() {
  const expectedVer = readPhikitVersion()
  const expectedHash = computePhikitHash()
  const targets = findVendoredTargets()
  const drifted = []
  for (const dest of targets) {
    const verFile = join(dest, 'VERSION')
    if (!existsSync(verFile)) {
      drifted.push(`${relative(ROOT, dest)}: missing VERSION`)
      continue
    }
    const content = readFileSync(verFile, 'utf8')
    const gotHash = content.match(/^sha256=([0-9a-f]{64})$/m)?.[1]
    const gotVer = content.match(/^version=(\S+)$/m)?.[1]
    if (gotHash !== expectedHash || gotVer !== expectedVer) {
      drifted.push(`${relative(ROOT, dest)}: expected ${expectedVer}@${expectedHash.slice(0, 12)}, got ${gotVer}@${(gotHash ?? 'none').slice(0, 12)}`)
    }
  }
  if (drifted.length > 0) {
    console.error('Vendored _phikit drift detected. Run: node scripts/vendor-phikit.mjs --all-existing')
    for (const line of drifted) console.error(`  - ${line}`)
    process.exit(1)
  }
  console.log(`phikit ${expectedVer} (${expectedHash.slice(0, 12)}): verified ${targets.length} vendored target(s).`)
}

if (process.argv[1] && resolve(process.argv[1]) === fileURLToPath(import.meta.url)) {
  const args = process.argv.slice(2)
  if (args.includes('--check') || args.length === 0) {
    checkAll()
  } else if (args.includes('--all-existing')) {
    const targets = findVendoredTargets()
    for (const dest of targets) {
      const skillDir = resolve(dest, '../..')
      const res = vendorIntoSkill(skillDir)
      console.log(`Vendored ${res.version}@${res.sha256.slice(0, 12)} -> ${relative(ROOT, res.dest)}`)
    }
  } else {
    const idx = args.indexOf('--skill')
    if (idx === -1 || !args[idx + 1]) {
      console.error('Usage: node scripts/vendor-phikit.mjs [--check | --all-existing | --skill <skill-dir>]')
      process.exit(2)
    }
    const res = vendorIntoSkill(args[idx + 1])
    console.log(`Vendored ${res.version}@${res.sha256.slice(0, 12)} -> ${relative(ROOT, res.dest)}`)
  }
}
