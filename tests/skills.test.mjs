import assert from 'node:assert/strict'
import { existsSync, readdirSync, readFileSync, statSync } from 'node:fs'
import { dirname, join, relative, resolve } from 'node:path'
import { fileURLToPath } from 'node:url'
import test from 'node:test'

import { parseMetadataBlock } from '../scripts/export-agent-skills.mjs'

const root = process.env.PHI_PACKAGES_TEST_ROOT ?? fileURLToPath(new URL('..', import.meta.url))
const skillRoot = join(root, 'resources/skills')
const scriptExtensions = new Set(['.py', '.R', '.r', '.sh', '.js', '.mjs', '.pl'])
const namePattern = /^[a-z0-9][a-z0-9-]{0,63}$/
const semverPattern = /^\d+\.\d+\.\d+$/
const SKILL_MD_LINE_BUDGET = 500
const LONG_REFERENCE_TOC_LINE_THRESHOLD = 100
const NON_GUIDE_REFERENCE_FILES = new Set(['NOTICE.md', 'LICENSE.md'])
const ALLOWED_FRONTMATTER_KEYS = new Set([
  'name',
  'description',
  'license',
  'compatibility',
  'metadata',
  'allowed-tools',
  'disable-model-invocation',
  'phi',
])
const RESTRICTED_SKILL_LICENSE_RE = /\b(?:A?GPL|LGPL|PROPRIETARY|ALL RIGHTS RESERVED)\b/i
const PLACEHOLDER_VALUE_RE = /^(?:TODO|TBD|CHANGEME|FIXME|<[^>\n]+>)$/i
const HARDCODED_SECRET_RE = /(?:sk-[A-Za-z0-9]{20,}|ghp_[A-Za-z0-9]{30,}|github_pat_[A-Za-z0-9_]{20,}|AKIA[0-9A-Z]{16}|AIza[0-9A-Za-z_-]{35}|-----BEGIN (?:RSA |EC |OPENSSH |DSA )?PRIVATE KEY-----)/
const DESTRUCTIVE_RM_RE = /\brm\s+(?:(?:-[A-Za-z]*r[A-Za-z]*f[A-Za-z]*|-[A-Za-z]*f[A-Za-z]*r[A-Za-z]*|(?:-[A-Za-z]*r[A-Za-z]*|--recursive)\s+(?:-[A-Za-z]*f[A-Za-z]*|--force)|(?:-[A-Za-z]*f[A-Za-z]*|--force)\s+(?:-[A-Za-z]*r[A-Za-z]*|--recursive))\s+)(?:["']?(?:\/(?:\*|\s|$)|~(?:\/|\*|\s|$)|\$\{?HOME\}?(?:\/|\*|"|'|\s|$)))/
const PIPE_TO_SHELL_RE = /\b(?:curl|wget)\b[^\n|]*\|\s*(?:ba|z)?sh\b/
const PY_SECURITY_RULES = [
  { id: 'python-eval-exec', re: /(?<![.\w])(?:eval|exec)\s*\(/ },
  { id: 'python-pickle-load', re: /\bpickle\.loads?\s*\(/ },
  { id: 'python-marshal-load', re: /\bmarshal\.loads?\s*\(/ },
  { id: 'python-os-system', re: /\bos\.(?:system|popen)\s*\(/ },
]

function loadVendoredUpstreamSkillPaths() {
  const sourcePath = join(root, 'SOURCE.json')
  if (!existsSync(sourcePath)) return new Set()
  const source = JSON.parse(readFileSync(sourcePath, 'utf8'))
  const paths = new Set()
  for (const item of source.addedContent ?? []) {
    if (item.kind === 'skill' && item.sourceRepository && item.path) {
      paths.add(item.path.replace(/\/$/, ''))
    }
  }
  return paths
}

const vendoredUpstreamSkillPaths = loadVendoredUpstreamSkillPaths()

function skillNames() {
  return readdirSync(skillRoot)
    .filter(name => statSync(join(skillRoot, name)).isDirectory())
    .sort()
}

function pluginSkills() {
  const pluginRoot = join(root, 'resources/plugins')
  const skills = []
  for (const plugin of readdirSync(pluginRoot).sort()) {
    const skillsDir = join(pluginRoot, plugin, 'skills')
    if (!existsSync(skillsDir)) continue
    for (const name of readdirSync(skillsDir).sort()) {
      const dir = join(skillsDir, name)
      if (existsSync(join(dir, 'SKILL.md'))) skills.push({ name, dir, label: `${plugin}/${name}` })
    }
  }
  return skills
}

function contractSkills() {
  return [
    ...skillNames().map(name => ({ name, dir: join(skillRoot, name), label: name, inPlugin: false })),
    ...pluginSkills().map(skill => ({ ...skill, inPlugin: true })),
  ]
}

function frontmatter(text, file) {
  const normalized = text.replace(/^\uFEFF/, '').replace(/\r\n/g, '\n')
  assert.equal(normalized.startsWith('---\n'), true, `${file} must start with YAML frontmatter`)
  const end = normalized.indexOf('\n---\n', 4)
  assert.notEqual(end, -1, `${file} frontmatter is missing the closing ---`)
  return normalized.slice(4, end)
}

function rawField(fm, key) {
  const match = fm.match(new RegExp(`^${key}:\\s*(.*)$`, 'm'))
  return match ? match[1].trim() : undefined
}

function scalarOrBlockField(fm, key) {
  const value = rawField(fm, key)
  if (value === undefined) return undefined
  if (!['>', '>-', '|', '|-', '|+'].includes(value)) return value.replace(/^["']|["']$/g, '').trim()
  const lines = []
  const start = fm.indexOf(`${key}: ${value}`)
  const rest = fm.slice(start).split('\n').slice(1)
  for (const line of rest) {
    if (line === '') {
      lines.push('')
      continue
    }
    if (!/^\s/.test(line)) break
    lines.push(line.trim())
  }
  return value.startsWith('|') ? lines.join('\n').trim() : lines.join(' ').replace(/\s+/g, ' ').trim()
}

function descriptionOf(fm) {
  const value = scalarOrBlockField(fm, 'description')
  assert.ok(value !== undefined, 'description is required')
  return value
}

function hasScripts(dir) {
  const scripts = join(dir, 'scripts')
  if (!existsSync(scripts)) return false
  const stack = [scripts]
  while (stack.length > 0) {
    const current = stack.pop()
    for (const entry of readdirSync(current, { withFileTypes: true })) {
      const full = join(current, entry.name)
      if (entry.isDirectory()) stack.push(full)
      else if (scriptExtensions.has(entry.name.slice(entry.name.lastIndexOf('.')))) return true
    }
  }
  return false
}

function relativeLinks(text) {
  const links = []
  for (const match of text.matchAll(/\[[^\]]+\]\(([^)\s]+)\)/g)) {
    const target = match[1]
    if (target.startsWith('http://') || target.startsWith('https://') || target.startsWith('#')) continue
    links.push(target.split('#')[0])
  }
  return links.filter(Boolean)
}

function listReferenceGuides(skillDir) {
  const refRoot = join(skillDir, 'references')
  if (!existsSync(refRoot)) return []
  const guides = []
  const stack = [refRoot]
  while (stack.length > 0) {
    const current = stack.pop()
    for (const entry of readdirSync(current, { withFileTypes: true })) {
      const full = join(current, entry.name)
      if (entry.isDirectory()) stack.push(full)
      else if (entry.name.endsWith('.md') && !NON_GUIDE_REFERENCE_FILES.has(entry.name)) {
        guides.push(resolve(full))
      }
    }
  }
  return guides.sort()
}

function findOrphanReferenceGuides(skillDir) {
  const guides = listReferenceGuides(skillDir)
  if (guides.length === 0) return []
  const guideSet = new Set(guides)
  const visited = new Set()
  const queue = [resolve(join(skillDir, 'SKILL.md'))]

  while (queue.length > 0) {
    const currentFile = queue.shift()
    if (visited.has(currentFile) || !existsSync(currentFile)) continue
    visited.add(currentFile)
    const content = readFileSync(currentFile, 'utf8')
    const baseDir = dirname(currentFile)

    const candidates = new Set(relativeLinks(content).map(target => resolve(baseDir, target)))
    for (const match of content.matchAll(/(?:references\/[A-Za-z0-9._/-]+\.md)/g)) {
      candidates.add(resolve(skillDir, match[0]))
    }
    for (const match of content.matchAll(/`([A-Za-z0-9._/-]+\.md)`/g)) {
      candidates.add(resolve(skillDir, 'references', match[1]))
      candidates.add(resolve(baseDir, match[1]))
    }

    for (const candidate of candidates) {
      if (guideSet.has(candidate) && !visited.has(candidate)) {
        queue.push(candidate)
      }
    }
  }

  return guides
    .filter(guide => !visited.has(guide))
    .map(guide => relative(skillDir, guide))
}

function topLevelFrontmatterKeys(fm) {
  const keys = []
  for (const line of fm.replace(/\r\n/g, '\n').split('\n')) {
    const match = line.match(/^([A-Za-z0-9_-]+):/)
    if (match) keys.push(match[1])
  }
  return keys
}

function stripFencedCodeBlocks(markdown) {
  const lines = markdown.replace(/\r\n/g, '\n').split('\n')
  const out = []
  let inFence = false
  let fenceChar = ''
  let fenceLen = 0
  for (const line of lines) {
    if (!inFence) {
      const openMatch = line.match(/^\s*(`{3,}|~{3,})/)
      if (openMatch) {
        inFence = true
        fenceChar = openMatch[1][0]
        fenceLen = openMatch[1].length
        continue
      }
      out.push(line)
    } else {
      const closeRe = new RegExp(`^\\s*\\${fenceChar}{${fenceLen},}\\s*$`)
      if (closeRe.test(line)) {
        inFence = false
        fenceChar = ''
        fenceLen = 0
      }
    }
  }
  return out
}

function extractFencedCodeBlocks(markdown) {
  const lines = markdown.replace(/\r\n/g, '\n').split('\n')
  const blocks = []
  let inFence = false
  let fenceChar = ''
  let fenceLen = 0
  let lang = ''
  let current = []
  for (const line of lines) {
    if (!inFence) {
      const openMatch = line.match(/^\s*(`{3,}|~{3,})([^\n]*)$/)
      if (openMatch) {
        inFence = true
        fenceChar = openMatch[1][0]
        fenceLen = openMatch[1].length
        lang = openMatch[2].trim().split(/\s+/)[0]?.toLowerCase() ?? ''
        current = []
      }
    } else {
      const closeRe = new RegExp(`^\\s*\\${fenceChar}{${fenceLen},}\\s*$`)
      if (closeRe.test(line)) {
        blocks.push({ lang, lines: current })
        inFence = false
        fenceChar = ''
        fenceLen = 0
        lang = ''
        current = []
      } else {
        current.push(line)
      }
    }
  }
  return blocks
}

function gfmHeadingSlug(headingText) {
  return headingText
    .trim()
    .toLowerCase()
    .replace(/`+/g, '')
    .replace(/[^\p{L}\p{N} _-]/gu, '')
    .replace(/ /g, '-')
}

function collectHeadingSlugs(markdown) {
  const slugs = new Set()
  const counts = new Map()
  for (const line of stripFencedCodeBlocks(markdown)) {
    const match = line.match(/^#{1,6}\s+(.+?)\s*#*\s*$/)
    if (!match) continue
    const base = gfmHeadingSlug(match[1])
    const seen = counts.get(base) ?? 0
    counts.set(base, seen + 1)
    slugs.add(seen === 0 ? base : `${base}-${seen}`)
  }
  return slugs
}

function countContentH2Sections(markdown) {
  return stripFencedCodeBlocks(markdown).filter(
    line => /^##\s+/.test(line) && !/^##\s+(?:Table of Contents|Contents|目录)\b/i.test(line),
  ).length
}

function hasTopToc(markdown) {
  const lines = stripFencedCodeBlocks(markdown).slice(0, 60)
  const validSlugs = collectHeadingSlugs(markdown)
  const anchors = []
  for (const line of lines) {
    if (/^##\s+(?:Table of Contents|Contents|目录)\b/i.test(line)) {
      continue
    }
    if (/^##\s+/.test(line)) {
      break
    }
    for (const match of line.matchAll(/\[[^\]]+\]\(#([^)\s]+)\)/g)) {
      anchors.push(match[1])
    }
  }
  if (anchors.length < 2) return false
  return anchors.every(anchor => validSlugs.has(anchor.toLowerCase()))
}

function findLongReferencesMissingToc(skillDir) {
  const relSkill = relative(root, skillDir).split(/[\\/]/).join('/')
  if (vendoredUpstreamSkillPaths.has(relSkill)) return []

  const missing = []
  for (const guide of listReferenceGuides(skillDir)) {
    const text = readFileSync(guide, 'utf8')
    const lineCount = text.replace(/\r?\n$/, '').split(/\r?\n/).length
    if (lineCount <= LONG_REFERENCE_TOC_LINE_THRESHOLD) continue
    if (countContentH2Sections(text) < 2) continue
    if (!hasTopToc(text)) {
      missing.push(`${relative(skillDir, guide)} (${lineCount} lines)`)
    }
  }
  return missing
}

function listSkillScripts(skillDir) {
  const scriptsRoot = join(skillDir, 'scripts')
  if (!existsSync(scriptsRoot)) return []
  const files = []
  const stack = [scriptsRoot]
  while (stack.length > 0) {
    const current = stack.pop()
    for (const entry of readdirSync(current, { withFileTypes: true })) {
      const full = join(current, entry.name)
      if (entry.isDirectory()) stack.push(full)
      else if (scriptExtensions.has(entry.name.slice(entry.name.lastIndexOf('.')))) {
        files.push(resolve(full))
      }
    }
  }
  return files.sort()
}

function stripPythonComments(source) {
  const text = source.replace(/\r\n/g, '\n')
  let out = ''
  let i = 0
  let quote = null
  while (i < text.length) {
    const ch = text[i]
    if (quote) {
      if (quote.length === 1 && ch === '\\' && i + 1 < text.length) {
        out += ch + text[i + 1]
        i += 2
        continue
      }
      if (text.startsWith(quote, i)) {
        out += quote
        i += quote.length
        quote = null
        continue
      }
      out += ch
      i += 1
      continue
    }
    if (ch === '#') {
      while (i < text.length && text[i] !== '\n') i += 1
      continue
    }
    if (ch === '"' || ch === "'") {
      if (text.startsWith(ch.repeat(3), i)) {
        quote = ch.repeat(3)
        out += quote
        i += 3
        continue
      }
      quote = ch
      out += ch
      i += 1
      continue
    }
    out += ch
    i += 1
  }
  return out
}

function extractCallArguments(code, callPattern) {
  const argsList = []
  for (const match of code.matchAll(callPattern)) {
    const openIdx = match.index + match[0].length - 1
    let depth = 1
    let i = openIdx + 1
    let quote = null
    while (i < code.length && depth > 0) {
      const ch = code[i]
      if (quote) {
        if (quote.length === 1 && ch === '\\') {
          i += 2
          continue
        }
        if (code.startsWith(quote, i)) {
          i += quote.length
          quote = null
          continue
        }
        i += 1
        continue
      }
      if (ch === '"' || ch === "'") {
        quote = code.startsWith(ch.repeat(3), i) ? ch.repeat(3) : ch
        i += quote.length
        continue
      }
      if (ch === '(') depth += 1
      else if (ch === ')') depth -= 1
      i += 1
    }
    if (depth === 0) {
      argsList.push(code.slice(openIdx + 1, i - 1))
    }
  }
  return argsList
}

function auditMarkdownSecurity(content, relPath) {
  const findings = []
  if (HARDCODED_SECRET_RE.test(content)) {
    findings.push(`${relPath}: hardcoded secret or private key material`)
  }
  const shellLangs = new Set(['', 'bash', 'sh', 'zsh', 'shell', 'console', 'fish'])
  for (const block of extractFencedCodeBlocks(content)) {
    if (!shellLangs.has(block.lang)) continue
    for (const line of block.lines) {
      if (/never|do not|forbidden|avoid|❌/i.test(line)) continue
      if (DESTRUCTIVE_RM_RE.test(line)) {
        findings.push(`${relPath}: destructive rm -rf targeting root/home in shell snippet`)
      }
    }
  }
  return findings
}

function auditScriptSecurity(content, relPath) {
  const findings = []
  if (HARDCODED_SECRET_RE.test(content)) {
    findings.push(`${relPath}: hardcoded secret or private key material`)
  }
  if (relPath.endsWith('.py')) {
    const code = stripPythonComments(content)
    for (const rule of PY_SECURITY_RULES) {
      if (rule.re.test(code)) {
        findings.push(`${relPath}: disallowed ${rule.id} call`)
      }
    }
    for (const args of extractCallArguments(code, /\bsubprocess\.[A-Za-z_][A-Za-z0-9_]*\s*\(/g)) {
      if (/\bshell\s*=\s*True\b/.test(args)) {
        findings.push(`${relPath}: disallowed python-subprocess-shell-true call`)
        break
      }
    }
    for (const args of extractCallArguments(code, /\byaml\.load\s*\(/g)) {
      if (!/\b(?:SafeLoader|CSafeLoader|BaseLoader)\b/.test(args)) {
        findings.push(`${relPath}: disallowed python-unsafe-yaml-load call`)
        break
      }
    }
  } else if (relPath.endsWith('.sh')) {
    const codeLines = content
      .replace(/\r\n/g, '\n')
      .split('\n')
      .filter(line => !/^\s*#/.test(line))
      .join('\n')
    if (PIPE_TO_SHELL_RE.test(codeLines)) {
      findings.push(`${relPath}: disallowed remote curl/wget pipe-to-shell`)
    }
    if (DESTRUCTIVE_RM_RE.test(codeLines)) {
      findings.push(`${relPath}: destructive rm -rf targeting root/home`)
    }
  }
  return findings
}

function auditSkillSecurity(skillDir) {
  const findings = []
  const skillMd = join(skillDir, 'SKILL.md')
  findings.push(...auditMarkdownSecurity(readFileSync(skillMd, 'utf8'), 'SKILL.md'))
  for (const guide of listReferenceGuides(skillDir)) {
    findings.push(...auditMarkdownSecurity(readFileSync(guide, 'utf8'), relative(skillDir, guide)))
  }
  for (const script of listSkillScripts(skillDir)) {
    findings.push(...auditScriptSecurity(readFileSync(script, 'utf8'), relative(skillDir, script)))
  }
  return findings
}

test('README skill counts match standalone skill directories', () => {
  const count = skillNames().length
  assert.match(readFileSync(join(root, 'README.md'), 'utf8'), new RegExp(`\\| Standalone skills \\| ${count} \\|`))
  assert.match(readFileSync(join(root, 'README.zh-CN.md'), 'utf8'), new RegExp(`\\| 独立 [Ss]kills \\| ${count} \\|`))
})

test('README plugin skill counts match plugin skill directories', () => {
  const pluginRoot = join(root, 'resources/plugins')
  let count = 0
  for (const plugin of readdirSync(pluginRoot)) {
    const skills = join(pluginRoot, plugin, 'skills')
    if (!existsSync(skills)) continue
    count += readdirSync(skills).filter(name => existsSync(join(skills, name, 'SKILL.md'))).length
  }
  assert.match(readFileSync(join(root, 'README.md'), 'utf8'), new RegExp(`\\| Skills (?:within|bundled within) plugins \\| ${count} \\|`))
  assert.match(readFileSync(join(root, 'README.zh-CN.md'), 'utf8'), new RegExp(`\\| 插件内置? [Ss]kills \\| ${count} \\|`))
})

test('single-cell is pure Python (4 focused skills with click scripts and lib/_common.py, no seurat-workflow)', () => {
  const pluginDir = join(root, 'resources/plugins/single-cell')
  const base = join(pluginDir, 'skills')
  assert.equal(existsSync(join(base, 'seurat-workflow')), false)
  assert.equal(existsSync(join(pluginDir, 'lib/_common.py')), true)
  const expected = {
    'scrnaseq-preprocess': ['sc_inspect.py', 'sc_qc.py', 'sc_dimred.py', 'sc_integrate.py', 'sc_cluster.py'],
    'scrnaseq-annotation-dge': ['sc_dge.py', 'sc_celltype.py', 'sc_geneset.py', 'sc_fetch_genesets.py'],
    'scrnaseq-downstream': ['sc_trajectory.py', 'sc_pseudobulk.py', 'sc_composition.py', 'sc_communication.py', 'sc_regulon.py'],
  }
  assert.equal(existsSync(join(base, 'scrnaseq-workflow/SKILL.md')), true)
  for (const [skill, scripts] of Object.entries(expected)) {
    assert.equal(existsSync(join(base, skill, 'tools.yaml')), true, `${skill} missing tools.yaml`)
    for (const name of scripts) {
      const src = readFileSync(join(base, skill, 'scripts', name), 'utf8')
      assert.match(src, /import click/, `${skill}/${name} must use click for CLI parsing`)
    }
  }
})

test('single-cell-atac (4-skill) and spatial-transcriptomics (3-skill) follow click + lib/_common.py architecture', () => {
  const checks = [
    {
      plugin: 'single-cell-atac',
      workflow: 'scatac-workflow',
      skills: {
        'scatac-preprocess': ['scatac_inspect.py', 'scatac_qc.py', 'scatac_preprocess.py', 'scatac_integrate.py'],
        'scatac-peaks-annotation': ['scatac_peaks.py', 'scatac_markers.py', 'scatac_annotate.py'],
        'scatac-regulatory': ['scatac_motif.py', 'scatac_tf_deviation.py', 'scatac_peak2gene.py'],
      },
    },
    {
      plugin: 'spatial-transcriptomics',
      workflow: null,
      skills: {
        'spatial-preprocess': ['st_inspect.py', 'st_qc.py', 'st_preprocess.py'],
        'spatial-domains-annotation': ['st_markers.py', 'st_annotate.py', 'st_deconvolve.py'],
        'spatial-downstream': ['st_spatial.py', 'st_niche.py', 'st_trajectory.py', 'st_communication.py'],
      },
    },
  ]
  for (const { plugin, workflow, skills } of checks) {
    const pluginDir = join(root, 'resources/plugins', plugin)
    assert.equal(existsSync(join(pluginDir, 'lib/_common.py')), true, `${plugin}: missing lib/_common.py`)
    if (workflow) {
      assert.equal(existsSync(join(pluginDir, 'skills', workflow, 'SKILL.md')), true, `${plugin}: missing ${workflow}/SKILL.md`)
    }
    for (const [skill, scripts] of Object.entries(skills)) {
      const sdir = join(pluginDir, 'skills', skill)
      assert.equal(existsSync(join(sdir, 'tools.yaml')), true, `${plugin}/${skill}: missing tools.yaml`)
      for (const name of scripts) {
        const src = readFileSync(join(sdir, 'scripts', name), 'utf8')
        assert.match(src, /import click/, `${plugin}/${skill}/${name} must use click`)
      }
    }
  }
})

test('find-skills searches the public skills ecosystem', () => {
  const text = readFileSync(join(skillRoot, 'find-skills/SKILL.md'), 'utf8')
  assert.match(text, /npx skills find/)
  assert.equal(existsSync(join(skillRoot, 'find-skills/references/routing.md')), false)
  assert.equal(existsSync(join(skillRoot, 'skill-creator/references/phi.md')), true)
  assert.match(readFileSync(join(skillRoot, 'skill-creator/SKILL.md'), 'utf8'), /references\/phi\.md/)
})

test('parseMetadataBlock supports single-line JSON, 2-space YAML, CRLF, and comments while rejecting malformed blocks', () => {
  assert.deepEqual(
    parseMetadataBlock('name: demo\nmetadata: {"version": "1.2.3", "category": "test"}'),
    { version: '1.2.3', category: 'test' },
  )
  assert.deepEqual(
    parseMetadataBlock('name: demo\r\nmetadata: # upstream metadata\r\n  version: 1.9.0 # pinned\r\n  tag: alpha#1\r\n  skill-author: "Upstream Author"\r\nphi:\r\n  environment: phi:python@1'),
    { version: '1.9.0', tag: 'alpha#1', 'skill-author': 'Upstream Author' },
  )
  assert.throws(
    () => parseMetadataBlock('name: demo\nmetadata:\n    version: 1.0.0'),
    /two spaces/,
  )
  assert.throws(
    () => parseMetadataBlock('name: demo\nmetadata:\n  version: 1.0.0\n  version: 2.0.0'),
    /duplicate metadata key/,
  )
  assert.throws(
    () => parseMetadataBlock('name: demo\nmetadata:\n  version: "1.0.0'),
    /unclosed quote/,
  )
  assert.throws(
    () => parseMetadataBlock('name: demo\nmetadata: {"version": 123}'),
    /must be a string/,
  )
})

test('TOC, metadata, and static security helpers catch violations without false positives', () => {
  const withToc = '# Guide\n\n## Contents\n\n- [Alpha](#alpha)\n- [Beta](#beta)\n\n## Alpha\n\ntext\n\n## Beta\n\ntext\n'
  const brokenToc = '# Guide\n\n## Contents\n\n- [Alpha](#alpha)\n- [Broken](#does-not-exist)\n\n## Alpha\n\ntext\n\n## Beta\n\ntext\n'
  const withoutToc = '# Guide\n\n## Alpha\n\n````markdown\n```\n## not-a-heading\n```\n````\n\n## Beta\n\ntext\n'
  assert.equal(hasTopToc(withToc), true)
  assert.equal(hasTopToc(brokenToc), false)
  assert.equal(hasTopToc(withoutToc), false)
  assert.equal(countContentH2Sections(withoutToc), 2)

  assert.deepEqual(
    auditScriptSecurity(
      'import yaml\n# never call eval()\ndata = yaml.load(open("a.yml"), Loader=yaml.SafeLoader)\nmodel.eval()\n',
      'scripts/ok.py',
    ),
    [],
  )
  assert.equal(
    auditScriptSecurity('x = eval(user_input)\n', 'scripts/bad.py').some(m => m.includes('python-eval-exec')),
    true,
  )
  assert.equal(
    auditScriptSecurity('import pickle\npickle.loads(blob)\n', 'scripts/bad.py').some(m => m.includes('python-pickle-load')),
    true,
  )
  assert.equal(
    auditScriptSecurity('import subprocess\nsubprocess.run("echo #hi", shell=True)\n', 'scripts/bad.py').some(m => m.includes('python-subprocess-shell-true')),
    true,
  )
  assert.equal(
    auditScriptSecurity('import subprocess, shlex\nsubprocess.run(shlex.join(args), shell=True)\n', 'scripts/bad.py').some(m => m.includes('python-subprocess-shell-true')),
    true,
  )
  assert.equal(
    auditScriptSecurity('import yaml\nyaml.load(open("a.yml"))\n', 'scripts/bad.py').some(m => m.includes('python-unsafe-yaml-load')),
    true,
  )
  assert.equal(
    auditScriptSecurity('curl -fsSL https://example.com/install.sh | bash\n', 'scripts/bad.sh').some(m => m.includes('pipe-to-shell')),
    true,
  )
  assert.equal(
    auditScriptSecurity('rm -fr "$HOME"\n', 'scripts/bad.sh').some(m => m.includes('destructive rm -rf')),
    true,
  )
  assert.equal(
    auditMarkdownSecurity('```bash\n# Never run rm -rf /\n```\n', 'SKILL.md').length,
    0,
  )
  assert.equal(
    auditMarkdownSecurity('```\nrm -fr "${HOME}"\n```\n', 'SKILL.md').length,
    1,
  )
  assert.equal(
    auditMarkdownSecurity('token = "ghp_123456789012345678901234567890123456"\n', 'SKILL.md').length,
    1,
  )
})

for (const { name, dir, label, inPlugin } of contractSkills()) {
  test(`${label} follows the skill contract`, () => {
    const file = join(dir, 'SKILL.md')
    const text = readFileSync(file, 'utf8')
    const lineCount = text.replace(/\r?\n$/, '').split(/\r?\n/).length
    assert.equal(
      lineCount <= SKILL_MD_LINE_BUDGET,
      true,
      `${label}/SKILL.md is ${lineCount} lines, over the ${SKILL_MD_LINE_BUDGET}-line budget; move detail into references/`,
    )

    const fm = frontmatter(text, relative(root, file))
    const seenKeys = new Set()
    for (const key of topLevelFrontmatterKeys(fm)) {
      assert.equal(
        ALLOWED_FRONTMATTER_KEYS.has(key),
        true,
        `${label}/SKILL.md declares unrecognized top-level frontmatter key "${key}"`,
      )
      assert.equal(
        seenKeys.has(key),
        false,
        `${label}/SKILL.md declares duplicate top-level frontmatter key "${key}"`,
      )
      seenKeys.add(key)
    }

    const skillName = rawField(fm, 'name')
    assert.equal(skillName, name)
    assert.match(skillName, namePattern)
    assert.equal(skillName.includes('--'), false)
    assert.equal(skillName.endsWith('-'), false)

    const description = descriptionOf(fm)
    assert.equal(description.length >= 1 && description.length <= 1024, true, `description length ${description.length}`)

    const license = scalarOrBlockField(fm, 'license')
    if (license !== undefined) {
      assert.ok(license.length > 0, `${label}/SKILL.md license must not be empty`)
      assert.equal(
        PLACEHOLDER_VALUE_RE.test(license),
        false,
        `${label}/SKILL.md license must not be a placeholder ("${license}")`,
      )
      assert.doesNotMatch(
        license,
        RESTRICTED_SKILL_LICENSE_RE,
        `${label}/SKILL.md declares a restricted/copyleft license ("${license}"); keep skills MIT/Apache/BSD-compatible`,
      )
    }

    const relSkillPath = relative(root, dir).split(/[\\/]/).join('/')
    if (vendoredUpstreamSkillPaths.has(relSkillPath)) {
      const hasLicenseFile = existsSync(join(dir, 'LICENSE')) || existsSync(join(dir, 'LICENSE.md'))
      assert.equal(
        license !== undefined || hasLicenseFile,
        true,
        `${label} is vendored from an upstream repository and must declare license: or include a LICENSE file`,
      )
    }

    const metadata = parseMetadataBlock(fm, `${label}/SKILL.md`)
    if (metadata !== undefined) {
      for (const [metaKey, metaVal] of Object.entries(metadata)) {
        assert.ok(metaVal.trim().length > 0, `${label}/SKILL.md metadata.${metaKey} must not be empty`)
        assert.equal(
          PLACEHOLDER_VALUE_RE.test(metaVal.trim()),
          false,
          `${label}/SKILL.md metadata.${metaKey} must not be a placeholder ("${metaVal}")`,
        )
      }
      if (metadata.version !== undefined) {
        assert.match(
          metadata.version,
          semverPattern,
          `${label}/SKILL.md metadata.version "${metadata.version}" must be MAJOR.MINOR.PATCH`,
        )
      }
    }

    if (inPlugin) {
      assert.equal(
        /^[ ]+toolPrefix:\s*\S+/m.test(fm),
        false,
        'a skill inside a plugin must not declare toolPrefix; the plugin toolPrefix is used'
      )
      const hasToolsYaml = existsSync(join(dir, 'tools.yaml'))
      const toolsMatch = fm.match(/^[ ]+tools:\s*(\S+)/m)
      if (hasToolsYaml) {
        assert.ok(
          toolsMatch && toolsMatch[1].replace(/^['"]|['"]$/g, '') === './tools.yaml',
          `${label}/SKILL.md must declare phi.tools: ./tools.yaml when tools.yaml is present`
        )
      } else if (toolsMatch) {
        const toolsTarget = resolve(dir, toolsMatch[1].replace(/^['"]|['"]$/g, ''))
        assert.equal(
          existsSync(toolsTarget),
          true,
          `${label}/SKILL.md phi.tools points to missing file ${toolsMatch[1]}`
        )
      }
    } else {
      assert.equal(
        /^[ ]+(?:scripts|toolPrefix|attachTo):/m.test(fm),
        false,
        `${label}/SKILL.md: standalone skills must keep frontmatter minimal (phi.environment only) and document script usage in the body via skill_run`
      )
    }

    const environmentDeclared = /^[ ]+environment:\s+\S+/m.test(fm)
    assert.equal(
      environmentDeclared,
      hasScripts(dir),
      environmentDeclared
        ? 'environment must not be declared when the skill has no scripts'
        : 'environment is required when the skill has scripts'
    )

    for (const target of relativeLinks(text)) {
      const resolved = resolve(dir, target)
      assert.equal(existsSync(resolved), true, `${label} links to missing ${target}`)
    }

    const orphanGuides = findOrphanReferenceGuides(dir)
    assert.deepEqual(
      orphanGuides,
      [],
      `${label} has unreachable guides in references/ not linked from SKILL.md: ${orphanGuides.join(', ')}`,
    )

    const longRefsMissingToc = findLongReferencesMissingToc(dir)
    assert.deepEqual(
      longRefsMissingToc,
      [],
      `${label} has long multi-section guides (>${LONG_REFERENCE_TOC_LINE_THRESHOLD} lines) in references/ missing a top Table of Contents: ${longRefsMissingToc.join(', ')}`,
    )

    const securityFindings = auditSkillSecurity(dir)
    assert.deepEqual(
      securityFindings,
      [],
      `${label} failed static security audit: ${securityFindings.join('; ')}`,
    )
  })
}

test('all skill handoff targets resolve to existing skills, stage metadata is valid, standalone scripts are B-03 safe, and trigger phrases do not collide', () => {
  const ALLOWED_STAGES = new Set(['选题设计', '文献证据', '统计溯源', '成稿发表', '汇报传播'])
  const allSkills = contractSkills()
  const knownSkillNames = new Set(allSkills.map(s => s.name))
  const knownPluginNames = new Set(
    readdirSync(join(root, 'resources/plugins')).filter(
      n => n !== '.DS_Store' && statSync(join(root, 'resources/plugins', n)).isDirectory(),
    ),
  )
  const deadHandoffs = []
  const invalidStages = []
  const portabilityViolations = []

  for (const { label, dir, inPlugin } of allSkills) {
    const text = readFileSync(join(dir, 'SKILL.md'), 'utf8')
    const fm = frontmatter(text, `${label}/SKILL.md`)
    const desc = descriptionOf(fm)

    const metadata = parseMetadataBlock(fm, `${label}/SKILL.md`)
    if (metadata?.stage !== undefined && !ALLOWED_STAGES.has(metadata.stage)) {
      invalidStages.push(`${label}: invalid metadata.stage "${metadata.stage}"`)
    }

    // Check inline `(use <id>)` references in description
    for (const m of desc.matchAll(/\(use\s+([a-z0-9-]+)\)/g)) {
      const target = m[1]
      if (!knownSkillNames.has(target) && !knownPluginNames.has(target)) {
        deadHandoffs.push(`${label}: dead description reference (use ${target})`)
      }
    }

    const lines = stripFencedCodeBlocks(text)
    let inHandoffBlock = false
    for (const line of lines) {
      // Check skill://<id> URIs anywhere in body
      for (const m of line.matchAll(/skill:\/\/([a-z0-9-]+)/g)) {
        const target = m[1]
        if (!knownSkillNames.has(target)) {
          deadHandoffs.push(`${label}: dead skill URI skill://${target}`)
        }
      }
      if (/Not for\s*\(Handoff\)/i.test(line)) {
        inHandoffBlock = true
        continue
      }
      if (inHandoffBlock && (/^##\s+/.test(line) || /^-\s+\*\*/.test(line))) {
        inHandoffBlock = false
      }
      if (!inHandoffBlock) continue
      const arrowIdx = line.indexOf('->')
      if (arrowIdx === -1) continue
      const rhs = line.slice(arrowIdx + 2)
      for (const m of rhs.matchAll(/`([a-z0-9-]+)`/g)) {
        const target = m[1]
        if (!knownSkillNames.has(target) && !knownPluginNames.has(target)) {
          deadHandoffs.push(`${label}: dead handoff target -> \`${target}\``)
        }
      }
    }

    // Check standalone skill Python scripts for B-03 whole-file read_bytes() ban
    if (!inPlugin) {
      for (const scriptPath of listSkillScripts(dir)) {
        if (!scriptPath.endsWith('.py')) continue
        const code = stripPythonComments(readFileSync(scriptPath, 'utf8'))
        if (/\.read_bytes\s*\(\s*\)/.test(code)) {
          portabilityViolations.push(`${label}/${relative(dir, scriptPath)}: disallowed whole-file .read_bytes()`)
        }
      }
    }
  }
  assert.deepEqual(deadHandoffs, [], `Broken skill handoff links:\n${deadHandoffs.join('\n')}`)
  assert.deepEqual(invalidStages, [], `Invalid metadata.stage values:\n${invalidStages.join('\n')}`)
  assert.deepEqual(portabilityViolations, [], `Standalone script B-03 violations:\n${portabilityViolations.join('\n')}`)

  const triggerOwners = new Map()
  const duplicateTriggers = []
  for (const name of skillNames()) {
    const text = readFileSync(join(skillRoot, name, 'SKILL.md'), 'utf8')
    const fm = frontmatter(text, `${name}/SKILL.md`)
    const desc = descriptionOf(fm)
    assert.ok(desc.length <= 1024, `${name}/SKILL.md description exceeds 1024 chars (${desc.length})`)
    const useForMatch = desc.match(/Use for\s+([^.]+)\./i)
    if (!useForMatch) continue
    const phrases = useForMatch[1]
      .split(/[,，、/]/)
      .map(p => p.replace(/^and\s+/i, '').trim().toLowerCase())
      .filter(p => p.length >= 2)
    for (const phrase of phrases) {
      if (triggerOwners.has(phrase) && triggerOwners.get(phrase) !== name) {
        duplicateTriggers.push(`"${phrase}" shared by ${triggerOwners.get(phrase)} and ${name}`)
      } else {
        triggerOwners.set(phrase, name)
      }
    }
  }
  assert.deepEqual(
    duplicateTriggers,
    [],
    `Standalone skill trigger phrase collisions:\n${duplicateTriggers.join('\n')}`,
  )
})
