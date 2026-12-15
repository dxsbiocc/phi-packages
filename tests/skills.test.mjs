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
const NON_GUIDE_REFERENCE_FILES = new Set(['NOTICE.md', 'LICENSE.md'])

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
  assert.equal(text.startsWith('---\n'), true, `${file} must start with YAML frontmatter`)
  const end = text.indexOf('\n---\n', 4)
  assert.notEqual(end, -1, `${file} frontmatter is missing the closing ---`)
  return text.slice(4, end)
}

function rawField(fm, key) {
  const match = fm.match(new RegExp(`^${key}:\\s*(.*)$`, 'm'))
  return match ? match[1].trim() : undefined
}

function descriptionOf(fm) {
  const value = rawField(fm, 'description')
  assert.ok(value !== undefined, 'description is required')
  if (!['>', '>-', '|', '|-', '|+'].includes(value)) return value.replace(/^["']|["']$/g, '')
  const lines = []
  const start = fm.indexOf(`description: ${value}`)
  const rest = fm.slice(start).split('\n').slice(1)
  for (const line of rest) {
    if (line === '') {
      lines.push('')
      continue
    }
    if (!/^\s/.test(line)) break
    lines.push(line.trim())
  }
  return value.startsWith('|') ? lines.join('\n') : lines.join(' ').replace(/\s+/g, ' ').trim()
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

test('README skill counts match standalone skill directories', () => {
  const count = skillNames().length
  assert.match(readFileSync(join(root, 'README.md'), 'utf8'), new RegExp(`\\| 独立 skills \\| ${count} \\|`))
  assert.match(readFileSync(join(root, 'README.en.md'), 'utf8'), new RegExp(`\\| Standalone skills \\| ${count} \\|`))
})

test('README plugin skill counts match plugin skill directories', () => {
  const pluginRoot = join(root, 'resources/plugins')
  let count = 0
  for (const plugin of readdirSync(pluginRoot)) {
    const skills = join(pluginRoot, plugin, 'skills')
    if (!existsSync(skills)) continue
    count += readdirSync(skills).filter(name => existsSync(join(skills, name, 'SKILL.md'))).length
  }
  assert.match(readFileSync(join(root, 'README.md'), 'utf8'), new RegExp(`\\| 插件内 skills \\| ${count} \\|`))
  assert.match(readFileSync(join(root, 'README.en.md'), 'utf8'), new RegExp(`\\| Skills within plugins \\| ${count} \\|`))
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

test('single-cell-atac and spatial-transcriptomics follow the 4-skill click + lib/_common.py architecture', () => {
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
      workflow: 'spatial-workflow',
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
    assert.equal(existsSync(join(pluginDir, 'skills', workflow, 'SKILL.md')), true, `${plugin}: missing ${workflow}/SKILL.md`)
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
    const skillName = rawField(fm, 'name')
    assert.equal(skillName, name)
    assert.match(skillName, namePattern)
    assert.equal(skillName.includes('--'), false)
    assert.equal(skillName.endsWith('-'), false)

    const description = descriptionOf(fm)
    assert.equal(description.length >= 1 && description.length <= 1024, true, `description length ${description.length}`)

    const metadata = parseMetadataBlock(fm, `${label}/SKILL.md`)
    if (metadata !== undefined && metadata.version !== undefined) {
      assert.match(
        metadata.version,
        semverPattern,
        `${label}/SKILL.md metadata.version "${metadata.version}" must be MAJOR.MINOR.PATCH`,
      )
    }

    if (inPlugin) {
      assert.equal(
        /^[ ]+toolPrefix:\s*\S+/m.test(fm),
        false,
        'a skill inside a plugin must not declare toolPrefix; the plugin toolPrefix is used'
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
  })
}
