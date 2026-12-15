#!/usr/bin/env node
/**
 * Export selected Phi standalone skills into portable, standard Agent Skills
 * directories by stripping the Phi-specific top-level `phi:` YAML frontmatter
 * block while preserving standard Agent Skills metadata, references, scripts,
 * schemas, SHA-256 manifest, and attribution README.
 */

import { createHash } from 'node:crypto'
import {
  chmodSync,
  existsSync,
  lstatSync,
  mkdirSync,
  readdirSync,
  readFileSync,
  realpathSync,
  rmSync,
  writeFileSync,
} from 'node:fs'
import { dirname, isAbsolute, join, parse, posix, relative, resolve } from 'node:path'
import { fileURLToPath } from 'node:url'

const REPO_ROOT = resolve(dirname(fileURLToPath(import.meta.url)), '..')
const SKILL_NAME_RE = /^[a-z0-9][a-z0-9-]{0,63}$/
const BLOCK_SCALAR_RE = /^([|>][-+]?\d*)(?:\s+#.*)?$/
const SKIP_DIR_NAMES = new Set(['__pycache__', '.pytest_cache', 'node_modules', '.git'])
const SKIP_FILE_NAMES = new Set(['.DS_Store', 'Thumbs.db'])
const SKIP_FILE_SUFFIXES = ['.pyc', '.pyo']

export const DEFAULT_EXPORT_SKILLS = Object.freeze([
  'research-provenance',
  'statistical-review',
  'credentials',
  'compute-preflight',
])

export const SOURCE_REPOSITORY = 'https://github.com/dxsbiocc/phi-packages'
export const HOMEPAGE_URL = 'https://phi.omicsagent.cn'

function sha256Buffer(buf) {
  return createHash('sha256').update(buf).digest('hex')
}

function toPosixRelative(baseDir, targetPath) {
  return relative(baseDir, targetPath).split(/[\\/]/).join(posix.sep)
}

function resolveWithExistingAncestor(targetPath) {
  const abs = resolve(targetPath)
  let current = abs
  const suffix = []
  while (!existsSync(current)) {
    const parent = dirname(current)
    if (parent === current) break
    suffix.unshift(current.slice(parent.length).replace(/^[\\/]+/, ''))
    current = parent
  }
  const baseReal = existsSync(current) ? realpathSync(current) : current
  return suffix.length > 0 ? join(baseReal, ...suffix) : baseReal
}

function updateFlowDepth(line, state) {
  let { depth, quote } = state
  for (let i = 0; i < line.length; i += 1) {
    const ch = line[i]
    if (quote) {
      if (quote === '"' && ch === '\\') {
        i += 1
        continue
      }
      if (ch === quote) quote = null
      continue
    }
    if (ch === '#') break
    if (ch === '"' || ch === "'") {
      quote = ch
      continue
    }
    if (ch === '{' || ch === '[') depth += 1
    else if (ch === '}' || ch === ']') depth = Math.max(0, depth - 1)
  }
  return { depth, quote }
}

/**
 * Strip the top-level `phi:` YAML block from a SKILL.md document while
 * preserving all standard Agent Skills frontmatter keys and the Markdown body.
 */
export function stripPhiFrontmatter(markdown, label = 'SKILL.md') {
  if (typeof markdown !== 'string') {
    throw new TypeError(`${label}: expected string content`)
  }
  const normalized = markdown.replace(/^\uFEFF/, '').replace(/\r\n/g, '\n')
  const lines = normalized.split('\n')

  if (lines.length < 3 || !/^---[ \t]*$/.test(lines[0])) {
    throw new Error(`${label}: missing opening YAML frontmatter fence (---)`)
  }

  let closingIdx = -1
  for (let i = 1; i < lines.length; i += 1) {
    if (/^---[ \t]*$/.test(lines[i])) {
      closingIdx = i
      break
    }
  }
  if (closingIdx === -1) {
    throw new Error(`${label}: missing closing YAML frontmatter fence (---)`)
  }

  const fmLines = lines.slice(1, closingIdx)
  const bodyLines = lines.slice(closingIdx + 1)
  const keptFmLines = []

  let strippedPhiBlock = false
  let i = 0
  while (i < fmLines.length) {
    const line = fmLines[i]
    const phiMatch = line.match(/^phi:(.*)$/)
    if (!phiMatch) {
      keptFmLines.push(line)
      i += 1
      continue
    }

    strippedPhiBlock = true
    const rest = phiMatch[1].trim()
    const isBlockScalar = BLOCK_SCALAR_RE.test(rest)
    const isBlockValue = rest === '' || rest.startsWith('#') || isBlockScalar

    if (isBlockValue) {
      i += 1
      while (i < fmLines.length) {
        const nextLine = fmLines[i]
        const isZeroIndentSeq = !isBlockScalar && /^-(?:\s|$)/.test(nextLine)
        if (nextLine.trim() === '' || /^[ \t]+/.test(nextLine) || isZeroIndentSeq) {
          i += 1
          continue
        }
        break
      }
    } else {
      let flowState = updateFlowDepth(rest, { depth: 0, quote: null })
      i += 1
      while (i < fmLines.length && (flowState.depth > 0 || flowState.quote !== null)) {
        flowState = updateFlowDepth(fmLines[i], flowState)
        i += 1
      }
    }
  }

  // Trim trailing blank lines inside frontmatter that may have preceded a stripped block
  while (keptFmLines.length > 0 && keptFmLines[keptFmLines.length - 1].trim() === '') {
    keptFmLines.pop()
  }

  if (keptFmLines.some(line => /^phi:/.test(line))) {
    throw new Error(`${label}: top-level phi: key remained after stripping`)
  }

  const rebuilt = ['---', ...keptFmLines, '---', ...bodyLines].join('\n')
  return {
    content: rebuilt,
    strippedPhiBlock,
    frontmatter: keptFmLines.join('\n'),
  }
}

function rawTopLevelField(frontmatter, key) {
  const match = frontmatter.match(new RegExp(`^${key}:[ \\t]*(.*)$`, 'm'))
  return match ? match[1].trim() : undefined
}

function unquoteYamlScalar(raw) {
  if (raw.startsWith('"') && raw.endsWith('"') && raw.length >= 2) {
    try {
      const parsed = JSON.parse(raw)
      if (typeof parsed === 'string') return parsed
    } catch {
      return raw.slice(1, -1)
    }
  }
  if (raw.startsWith("'") && raw.endsWith("'") && raw.length >= 2) {
    return raw.slice(1, -1).replace(/''/g, "'")
  }
  return raw
}

function parseDescription(frontmatter) {
  const raw = rawTopLevelField(frontmatter, 'description')
  if (raw === undefined) return ''

  const lines = frontmatter.split('\n')
  const startIdx = lines.findIndex(l => /^description:[ \t]*/.test(l))
  const blockMatch = raw.match(BLOCK_SCALAR_RE)
  if (!blockMatch) {
    if ((raw.startsWith('"') && raw.endsWith('"')) || (raw.startsWith("'") && raw.endsWith("'"))) {
      return unquoteYamlScalar(raw)
    }
    const parts = [raw]
    if (startIdx !== -1) {
      for (let i = startIdx + 1; i < lines.length; i += 1) {
        const line = lines[i]
        if (line.trim() === '' || !/^[ \t]+/.test(line)) break
        parts.push(line.trim())
      }
    }
    return parts.join(' ').replace(/\s+/g, ' ').trim()
  }

  const indicator = blockMatch[1]
  if (startIdx === -1) return ''
  const collected = []
  for (let i = startIdx + 1; i < lines.length; i += 1) {
    const line = lines[i]
    if (line === '') {
      collected.push('')
      continue
    }
    if (!/^[ \t]/.test(line)) break
    collected.push(line.trim())
  }
  return indicator.startsWith('|')
    ? collected.join('\n').trim()
    : collected.join(' ').replace(/\s+/g, ' ').trim()
}

function parseYamlMetadataScalar(rawValue, label, key) {
  const trimmed = rawValue.trim()
  if (!trimmed) {
    throw new Error(`${label}: metadata.${key} must be a scalar string value`)
  }
  if (trimmed.startsWith('"') || trimmed.startsWith("'")) {
    const quote = trimmed[0]
    let closedIdx = -1
    for (let i = 1; i < trimmed.length; i += 1) {
      if (quote === '"' && trimmed[i] === '\\') {
        i += 1
        continue
      }
      if (quote === "'" && trimmed[i] === "'" && trimmed[i + 1] === "'") {
        i += 1
        continue
      }
      if (trimmed[i] === quote) {
        closedIdx = i
        break
      }
    }
    if (closedIdx === -1) {
      throw new Error(`${label}: metadata.${key} has an unclosed quote`)
    }
    const trailing = trimmed.slice(closedIdx + 1).trim()
    if (trailing && !trailing.startsWith('#')) {
      throw new Error(`${label}: metadata.${key} has unexpected trailing content after closing quote`)
    }
    return unquoteYamlScalar(trimmed.slice(0, closedIdx + 1))
  }
  const stripped = trimmed.replace(/[ \t]+#.*$/, '').trim()
  if (!stripped) {
    throw new Error(`${label}: metadata.${key} must be a scalar string value`)
  }
  return stripped
}

export function parseMetadataBlock(frontmatter, label = 'SKILL.md') {
  const lines = frontmatter.replace(/\r\n/g, '\n').split('\n')
  const startIdx = lines.findIndex(line => /^metadata:[ \t]*(.*)$/.test(line))
  if (startIdx === -1) return undefined

  const inline = lines[startIdx].replace(/^metadata:[ \t]*/, '').trim()
  if (inline && !inline.startsWith('#')) {
    if (!inline.startsWith('{')) {
      throw new Error(`${label}: metadata must be an inline JSON object or a 2-space indented YAML block`)
    }
    let parsed
    try {
      parsed = JSON.parse(inline)
    } catch (err) {
      throw new Error(`${label}: invalid JSON in metadata field: ${err.message}`)
    }
    if (parsed === null || typeof parsed !== 'object' || Array.isArray(parsed)) {
      throw new Error(`${label}: metadata must be a string-to-string map`)
    }
    for (const [key, value] of Object.entries(parsed)) {
      if (typeof value !== 'string') {
        throw new Error(`${label}: metadata.${key} must be a string`)
      }
    }
    return parsed
  }

  const parsed = {}
  let entryCount = 0
  for (let i = startIdx + 1; i < lines.length; i += 1) {
    const line = lines[i]
    if (line.trim() === '') continue
    if (!/^[ \t]/.test(line)) break
    if (/^\s*#/.test(line)) continue
    if (!/^  \S/.test(line)) {
      throw new Error(`${label}: metadata entries must be indented exactly two spaces (got: ${line})`)
    }
    const entryMatch = line.match(/^  ([A-Za-z0-9_.-]+):[ \t]*(.*)$/)
    if (!entryMatch) {
      throw new Error(`${label}: invalid YAML metadata entry (${line.trim()})`)
    }
    const [, key, rawValue] = entryMatch
    if (Object.prototype.hasOwnProperty.call(parsed, key)) {
      throw new Error(`${label}: duplicate metadata key "${key}"`)
    }
    parsed[key] = parseYamlMetadataScalar(rawValue, label, key)
    entryCount += 1
  }

  if (entryCount === 0) {
    throw new Error(`${label}: metadata block has no entries`)
  }
  return parsed
}

export function parseSkillMetadata(frontmatter, expectedName) {
  const name = rawTopLevelField(frontmatter, 'name')
  if (!name || !SKILL_NAME_RE.test(name)) {
    throw new Error(`Invalid or missing skill name in frontmatter: "${name ?? ''}"`)
  }
  if (expectedName && name !== expectedName) {
    throw new Error(`Frontmatter name "${name}" does not match directory name "${expectedName}"`)
  }

  const description = parseDescription(frontmatter)
  if (!description || description.length > 1024) {
    throw new Error(`Skill "${name}" has invalid description length (${description.length})`)
  }

  const license = unquoteYamlScalar(rawTopLevelField(frontmatter, 'license') ?? 'MIT')
  let version = '1.0.0'
  let category = null
  const parsedMeta = parseMetadataBlock(frontmatter, `Skill "${name}"`)
  if (parsedMeta) {
    if (typeof parsedMeta.version === 'string' && parsedMeta.version.trim()) {
      version = parsedMeta.version.trim()
    }
    if (typeof parsedMeta.category === 'string' && parsedMeta.category.trim()) {
      category = parsedMeta.category.trim()
    }
  }

  return { name, version, license, category, description }
}

function assertContainedPath(rootRealPath, candidatePath, label) {
  const resolved = realpathSync(candidatePath)
  const rel = relative(rootRealPath, resolved)
  if (rel.startsWith('..') || isAbsolute(rel)) {
    throw new Error(`${label}: path escapes allowed root (${candidatePath})`)
  }
  return resolved
}

function collectSkillFiles(skillDir, sourceRootReal) {
  const rootReal = assertContainedPath(sourceRootReal, skillDir, skillDir)
  const visitedDirs = new Set([rootReal])
  const results = []

  function walk(currentDir) {
    const entries = readdirSync(currentDir, { withFileTypes: true }).sort((a, b) =>
      a.name.localeCompare(b.name),
    )
    for (const entry of entries) {
      if (SKIP_DIR_NAMES.has(entry.name) || SKIP_FILE_NAMES.has(entry.name)) continue
      if (SKIP_FILE_SUFFIXES.some(suffix => entry.name.endsWith(suffix))) continue

      const fullPath = join(currentDir, entry.name)
      const real = assertContainedPath(rootReal, fullPath, entry.name)
      const stat = lstatSync(real)
      if (stat.isDirectory()) {
        if (visitedDirs.has(real)) {
          throw new Error(`${entry.name}: duplicate or cyclic directory symlink detected (${fullPath})`)
        }
        visitedDirs.add(real)
        walk(fullPath)
      } else if (stat.isFile()) {
        results.push({
          sourcePath: fullPath,
          relPath: toPosixRelative(skillDir, fullPath),
          mode: stat.mode & 0o777,
        })
      }
    }
  }

  walk(skillDir)
  return results.sort((a, b) => a.relPath.localeCompare(b.relPath))
}

function renderExportReadme(exportedSkills) {
  const rows = exportedSkills
    .map(s => {
      const safeDesc = s.description.replace(/\r?\n+/g, ' ').replace(/\|/g, '\\|')
      return `| \`${s.name}\` | ${s.version} | ${s.license} | ${safeDesc} |`
    })
    .join('\n')

  return [
    '# Phi Standard Agent Skills Export',
    '',
    'Portable, zero-heavy-dependency scientific skills exported from [dxsbiocc/phi-packages](' +
      SOURCE_REPOSITORY +
      ') in the open **Agent Skills** directory format (Phi-specific `phi:` frontmatter extensions stripped cleanly; bundled Python scripts use only the Python 3 standard library).',
    '',
    '## Included Skills',
    '',
    '| Skill | Version | License | Summary |',
    '|---|---|---|---|',
    rows,
    '',
    '## Usage',
    '',
    'Copy any skill directory (e.g. `research-provenance/`) into your Agent Skills runtime directory (such as `.claude/skills/`, `.codex/skills/`, or your custom Agent Skills folder). All bundled `references/`, `scripts/`, and `schemas/` are preserved alongside `SKILL.md`.',
    '',
    'Integrity checksums for every exported file are recorded in [`export-manifest.json`](./export-manifest.json).',
    '',
    '## Full Scientific Platform',
    '',
    'These standalone skills are part of **Phi Desktop**, an integrated local scientific workspace providing 24 domain plugins, 16 biomedical MCP servers, and managed Python/R environments:',
    '',
    `- Website: ${HOMEPAGE_URL}`,
    `- Source Repository: ${SOURCE_REPOSITORY}`,
    '',
  ].join('\n')
}

export function exportAgentSkills({
  skills = DEFAULT_EXPORT_SKILLS,
  sourceDir = join(REPO_ROOT, 'resources/skills'),
  outDir = join(REPO_ROOT, 'dist/agent-skills'),
  dryRun = false,
  clean = false,
} = {}) {
  if (!Array.isArray(skills) || skills.length === 0) {
    throw new Error('At least one skill name must be provided for export')
  }

  const dedupedSkills = []
  const seen = new Set()
  for (const raw of skills) {
    const name = String(raw).trim()
    if (!SKILL_NAME_RE.test(name)) {
      throw new Error(`Invalid skill name "${name}": must match ${SKILL_NAME_RE}`)
    }
    if (!seen.has(name)) {
      seen.add(name)
      dedupedSkills.push(name)
    }
  }

  const absSourceDir = resolve(sourceDir)
  const absOutDir = resolve(outDir)

  if (!existsSync(absSourceDir)) {
    throw new Error(`Source skills directory does not exist: ${absSourceDir}`)
  }
  const sourceRootReal = realpathSync(absSourceDir)
  const repoRootReal = realpathSync(REPO_ROOT)

  if (!dryRun) {
    const outReal = resolveWithExistingAncestor(absOutDir)
    const relToSource = relative(sourceRootReal, outReal)
    const isFsRoot = outReal === parse(outReal).root
    if (
      isFsRoot ||
      outReal === sourceRootReal ||
      outReal === repoRootReal ||
      (!relToSource.startsWith('..') && !isAbsolute(relToSource))
    ) {
      throw new Error(`Refusing to write exports into source directory, repository root, or filesystem root: ${absOutDir}`)
    }
  }

  const plannedWrites = []
  const exportedSkills = []

  for (const skillName of dedupedSkills) {
    const skillDir = join(absSourceDir, skillName)
    const skillMdPath = join(skillDir, 'SKILL.md')
    if (!existsSync(skillMdPath)) {
      throw new Error(`Skill "${skillName}" not found at ${skillMdPath}`)
    }

    const entries = collectSkillFiles(skillDir, sourceRootReal)
    let meta = null
    let strippedPhiBlock = false
    const fileRecords = []

    for (const { sourcePath, relPath, mode } of entries) {
      let buffer
      if (relPath === 'SKILL.md') {
        const rawText = readFileSync(sourcePath, 'utf8')
        const stripped = stripPhiFrontmatter(rawText, `${skillName}/SKILL.md`)
        meta = parseSkillMetadata(stripped.frontmatter, skillName)
        strippedPhiBlock = stripped.strippedPhiBlock
        buffer = Buffer.from(stripped.content, 'utf8')
      } else {
        buffer = readFileSync(sourcePath)
      }

      const exportRelPath = `${skillName}/${relPath}`
      fileRecords.push({
        path: exportRelPath,
        sha256: sha256Buffer(buffer),
        bytes: buffer.byteLength,
      })
      plannedWrites.push({
        destPath: join(absOutDir, skillName, relPath),
        buffer,
        mode,
      })
    }

    if (!meta) {
      throw new Error(`Skill "${skillName}" did not produce valid SKILL.md metadata`)
    }

    exportedSkills.push({
      name: meta.name,
      version: meta.version,
      license: meta.license,
      description: meta.description,
      strippedPhiBlock,
      fileCount: fileRecords.length,
      files: fileRecords,
    })
  }

  const manifest = {
    schemaVersion: '1.0.0',
    standard: 'Agent Skills',
    sourceRepository: SOURCE_REPOSITORY,
    homepage: HOMEPAGE_URL,
    generatedAt: new Date().toISOString(),
    skillCount: exportedSkills.length,
    exportedSkills,
  }

  const readmeContent = renderExportReadme(exportedSkills)
  const manifestContent = `${JSON.stringify(manifest, null, 2)}\n`

  if (!dryRun) {
    mkdirSync(absOutDir, { recursive: true })
    if (clean) {
      for (const skillName of dedupedSkills) {
        rmSync(join(absOutDir, skillName), { recursive: true, force: true })
      }
    }
    for (const { destPath, buffer, mode } of plannedWrites) {
      mkdirSync(dirname(destPath), { recursive: true })
      writeFileSync(destPath, buffer)
      if (mode && (mode & 0o111) !== 0) {
        chmodSync(destPath, mode)
      }
    }
    writeFileSync(join(absOutDir, 'export-manifest.json'), manifestContent, 'utf8')
    writeFileSync(join(absOutDir, 'README.md'), readmeContent, 'utf8')
  }

  return {
    outDir: absOutDir,
    dryRun,
    manifest,
    readme: readmeContent,
  }
}

export function parseCliArgs(argv) {
  const options = {
    skills: [...DEFAULT_EXPORT_SKILLS],
    outDir: join(REPO_ROOT, 'dist/agent-skills'),
    sourceDir: join(REPO_ROOT, 'resources/skills'),
    dryRun: false,
    clean: false,
    help: false,
  }

  function nextValue(flag, inlineValue, idx) {
    if (inlineValue !== undefined) {
      if (!inlineValue) throw new Error(`${flag} requires a non-empty value`)
      return { value: inlineValue, nextIdx: idx }
    }
    const candidate = argv[idx + 1]
    if (!candidate || candidate.startsWith('-')) {
      throw new Error(`${flag} requires a value`)
    }
    return { value: candidate, nextIdx: idx + 1 }
  }

  for (let i = 0; i < argv.length; i += 1) {
    const raw = argv[i]
    const eqIdx = raw.startsWith('--') ? raw.indexOf('=') : -1
    const flag = eqIdx !== -1 ? raw.slice(0, eqIdx) : raw
    const inlineValue = eqIdx !== -1 ? raw.slice(eqIdx + 1) : undefined

    if (flag === '--help' || flag === '-h') {
      if (inlineValue !== undefined) throw new Error(`${flag} does not accept a value`)
      options.help = true
    } else if (flag === '--dry-run') {
      if (inlineValue !== undefined) throw new Error(`${flag} does not accept a value`)
      options.dryRun = true
    } else if (flag === '--clean') {
      if (inlineValue !== undefined) throw new Error(`${flag} does not accept a value`)
      options.clean = true
    } else if (flag === '--out') {
      const { value, nextIdx } = nextValue('--out', inlineValue, i)
      options.outDir = resolve(process.cwd(), value)
      i = nextIdx
    } else if (flag === '--source') {
      const { value, nextIdx } = nextValue('--source', inlineValue, i)
      options.sourceDir = resolve(process.cwd(), value)
      i = nextIdx
    } else if (flag === '--skills') {
      const { value, nextIdx } = nextValue('--skills', inlineValue, i)
      options.skills = value
        .split(',')
        .map(s => s.trim())
        .filter(Boolean)
      if (options.skills.length === 0) {
        throw new Error('--skills requires at least one skill name')
      }
      i = nextIdx
    } else {
      throw new Error(`Unknown argument: ${raw}`)
    }
  }

  return options
}

function printUsage() {
  console.log(
    [
      'Usage: node scripts/export-agent-skills.mjs [options]',
      '',
      'Options:',
      `  --skills <csv>   Comma-separated standalone skill names (default: ${DEFAULT_EXPORT_SKILLS.join(',')})`,
      '  --out <dir>      Output directory (default: dist/agent-skills)',
      '  --source <dir>   Source skills directory (default: resources/skills)',
      '  --clean          Remove existing exported target skill subdirectories before writing',
      '  --dry-run        Validate, strip frontmatter, and print JSON summary without writing files',
      '  -h, --help       Show this help message',
    ].join('\n'),
  )
}

function isExecutedAsMain() {
  if (!process.argv[1]) return false
  try {
    return realpathSync(resolve(process.argv[1])) === realpathSync(fileURLToPath(import.meta.url))
  } catch {
    return resolve(process.argv[1]) === fileURLToPath(import.meta.url)
  }
}

if (isExecutedAsMain()) {
  try {
    const opts = parseCliArgs(process.argv.slice(2))
    if (opts.help) {
      printUsage()
      process.exit(0)
    }
    const result = exportAgentSkills(opts)
    console.log(
      JSON.stringify(
        {
          status: 'ok',
          dryRun: result.dryRun,
          outDir: result.outDir,
          skillCount: result.manifest.skillCount,
          skills: result.manifest.exportedSkills.map(s => ({
            name: s.name,
            version: s.version,
            strippedPhiBlock: s.strippedPhiBlock,
            fileCount: s.fileCount,
          })),
        },
        null,
        2,
      ),
    )
  } catch (err) {
    console.error(`[export-agent-skills] ERROR: ${err.message}`)
    process.exit(1)
  }
}
