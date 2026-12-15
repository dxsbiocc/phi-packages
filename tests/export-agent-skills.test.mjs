import assert from 'node:assert/strict'
import { createHash } from 'node:crypto'
import {
  existsSync,
  mkdirSync,
  mkdtempSync,
  readFileSync,
  rmSync,
  symlinkSync,
  writeFileSync,
} from 'node:fs'
import { tmpdir } from 'node:os'
import { join, parse } from 'node:path'
import test from 'node:test'

import {
  DEFAULT_EXPORT_SKILLS,
  exportAgentSkills,
  HOMEPAGE_URL,
  parseCliArgs,
  parseSkillMetadata,
  SOURCE_REPOSITORY,
  stripPhiFrontmatter,
} from '../scripts/export-agent-skills.mjs'

function sha256(filePath) {
  return createHash('sha256').update(readFileSync(filePath)).digest('hex')
}

test('stripPhiFrontmatter removes nested block phi: section while preserving standard fields and body', () => {
  const input = [
    '---',
    'name: demo-skill',
    'description: "Standard description."',
    'license: MIT',
    'metadata: {"version": "1.2.3"}',
    'phi:',
    '  environment: phi:python@1',
    '  attachTo:',
    '    - main',
    '  toolPrefix: demo',
    '  scripts:',
    '    - name: run_demo',
    '      run: [python, ./scripts/demo.py]',
    '',
    'allowed-tools: Bash(python:*)',
    '---',
    '',
    '# Demo Skill',
    '',
    'Body mentions `phi:` in prose and must stay untouched.',
  ].join('\n')

  const { content, strippedPhiBlock, frontmatter } = stripPhiFrontmatter(input)
  assert.equal(strippedPhiBlock, true)
  assert.equal(/^phi:/m.test(frontmatter), false)
  assert.match(frontmatter, /^name: demo-skill$/m)
  assert.match(frontmatter, /^allowed-tools: Bash\(python:\*\)$/m)
  assert.match(content, /Body mentions `phi:` in prose and must stay untouched\./)
})

test('stripPhiFrontmatter handles UTF-8 BOM, CRLF, block scalar phi:, flow phi:, and skills without phi:', () => {
  const noPhi = '\uFEFF---\r\nname: clean-skill\r\ndescription: Clean skill\r\n---\r\n\r\n# Clean\r\n'
  const res1 = stripPhiFrontmatter(noPhi)
  assert.equal(res1.strippedPhiBlock, false)
  assert.match(res1.content, /^---\nname: clean-skill\ndescription: Clean skill\n---\n\n# Clean\n$/)

  const flowPhi =
    '---\nname: flow-skill\ndescription: Flow test\nphi: { toolPrefix: x,\n  attachTo: [main] }\nlicense: MIT\n---\n# Body\n'
  const res2 = stripPhiFrontmatter(flowPhi)
  assert.equal(res2.strippedPhiBlock, true)
  assert.equal(/^phi:/m.test(res2.frontmatter), false)
  assert.match(res2.frontmatter, /^license: MIT$/m)

  const scalarPhi =
    '---\nname: scalar-phi\ndescription: >- # inline comment\n  Multi-line description.\nphi: |-\n  legacy_blob\n  line_two\nlicense: MIT\n---\n# Body\n'
  const res3 = stripPhiFrontmatter(scalarPhi)
  assert.equal(res3.strippedPhiBlock, true)
  assert.equal(/^phi:/m.test(res3.frontmatter), false)
  assert.equal(res3.frontmatter.includes('legacy_blob'), false)
  const meta = parseSkillMetadata(res3.frontmatter, 'scalar-phi')
  assert.equal(meta.description, 'Multi-line description.')

  const zeroIndentSeqPhi =
    '---\nname: seq-phi\ndescription: Plain first line\n  continued second line\nphi:\n- item1\n- item2\nlicense: "Apache-2.0"\n---\n# Body\n'
  const res4 = stripPhiFrontmatter(zeroIndentSeqPhi)
  assert.equal(res4.strippedPhiBlock, true)
  assert.equal(res4.frontmatter.includes('item1'), false)
  const meta4 = parseSkillMetadata(res4.frontmatter, 'seq-phi')
  assert.equal(meta4.description, 'Plain first line continued second line')
  assert.equal(meta4.license, 'Apache-2.0')

  const yamlMeta = [
    '---',
    'name: yaml-meta-skill',
    'description: Uses standard multi-line Agent Skills metadata block.',
    'license: MIT',
    'metadata:',
    '  version: 1.9.0',
    '  category: "医学影像"',
    '  skill-author: Upstream Author',
    '---',
    '# Body',
  ].join('\n')
  const res5 = stripPhiFrontmatter(yamlMeta)
  const meta5 = parseSkillMetadata(res5.frontmatter, 'yaml-meta-skill')
  assert.equal(meta5.version, '1.9.0')
  assert.equal(meta5.category, '医学影像')

  const badIndentYamlMeta = [
    'name: bad-indent',
    'description: Four-space indented metadata must be rejected.',
    'metadata:',
    '    version: 1.0.0',
  ].join('\n')
  assert.throws(() => parseSkillMetadata(badIndentYamlMeta, 'bad-indent'), /two spaces/)
})

test('stripPhiFrontmatter rejects malformed frontmatter', () => {
  assert.throws(() => stripPhiFrontmatter('# No frontmatter'), /missing opening/)
  assert.throws(() => stripPhiFrontmatter('---\nname: broken\n# no closing'), /missing closing/)
})

test('exportAgentSkills exports all 4 default standalone skills with verified SHA-256 manifest', () => {
  const tmp = mkdtempSync(join(tmpdir(), 'phi-agent-skills-export-'))
  try {
    const outDir = join(tmp, 'exported')
    const result = exportAgentSkills({ outDir, clean: true })

    assert.equal(result.dryRun, false)
    assert.equal(result.manifest.skillCount, DEFAULT_EXPORT_SKILLS.length)
    assert.equal(result.manifest.sourceRepository, SOURCE_REPOSITORY)
    assert.equal(result.manifest.homepage, HOMEPAGE_URL)

    const manifestPath = join(outDir, 'export-manifest.json')
    const readmePath = join(outDir, 'README.md')
    assert.equal(existsSync(manifestPath), true)
    assert.equal(existsSync(readmePath), true)

    const manifest = JSON.parse(readFileSync(manifestPath, 'utf8'))
    const readme = readFileSync(readmePath, 'utf8')
    assert.match(readme, /phi\.omicsagent\.cn/)
    assert.match(readme, /dxsbiocc\/phi-packages/)

    for (const skill of manifest.exportedSkills) {
      assert.ok(DEFAULT_EXPORT_SKILLS.includes(skill.name))
      const skillMdPath = join(outDir, skill.name, 'SKILL.md')
      assert.equal(existsSync(skillMdPath), true)

      const exportedMd = readFileSync(skillMdPath, 'utf8')
      const endFence = exportedMd.indexOf('\n---\n', 4)
      assert.notEqual(endFence, -1)
      const fm = exportedMd.slice(4, endFence)
      assert.equal(/^phi:/m.test(fm), false, `${skill.name} still has top-level phi:`)
      assert.match(fm, new RegExp(`^name: ${skill.name}$`, 'm'))

      if (skill.name === 'credentials') {
        assert.equal(skill.strippedPhiBlock, false)
      } else {
        assert.equal(skill.strippedPhiBlock, true)
      }

      for (const file of skill.files) {
        assert.equal(file.path.includes('__pycache__'), false, `Unexpected __pycache__ in ${file.path}`)
        assert.equal(file.path.endsWith('.pyc'), false, `Unexpected .pyc in ${file.path}`)
        const abs = join(outDir, file.path)
        assert.equal(existsSync(abs), true, `Missing exported file ${file.path}`)
        assert.equal(sha256(abs), file.sha256, `SHA-256 mismatch for ${file.path}`)
      }

      for (const match of exportedMd.matchAll(/\[[^\]]+\]\(([^)\s]+)\)/g)) {
        const target = match[1]
        if (target.startsWith('http://') || target.startsWith('https://') || target.startsWith('#')) continue
        const relTarget = target.split('#')[0]
        if (!relTarget) continue
        assert.equal(
          existsSync(join(outDir, skill.name, relTarget)),
          true,
          `${skill.name}/SKILL.md links to missing exported file ${relTarget}`,
        )
      }
    }
  } finally {
    rmSync(tmp, { recursive: true, force: true })
  }
})

test('exportAgentSkills dry-run writes nothing to disk', () => {
  const tmp = mkdtempSync(join(tmpdir(), 'phi-agent-skills-dry-'))
  try {
    const outDir = join(tmp, 'should-not-exist')
    const result = exportAgentSkills({ outDir, dryRun: true })
    assert.equal(result.dryRun, true)
    assert.equal(result.manifest.skillCount, 4)
    assert.equal(existsSync(outDir), false)
  } finally {
    rmSync(tmp, { recursive: true, force: true })
  }
})

test('exportAgentSkills rejects path traversal, symlink escapes, cyclic dir symlinks, and unsafe outDir', () => {
  const tmp = mkdtempSync(join(tmpdir(), 'phi-agent-skills-sec-'))
  try {
    const src = join(tmp, 'skills')
    const out = join(tmp, 'out')
    const secret = join(tmp, 'outside-secret.txt')
    const outsideSkill = join(tmp, 'outside-skill')

    mkdirSync(join(src, 'bad-link'), { recursive: true })
    mkdirSync(join(src, 'cyclic-link'), { recursive: true })
    mkdirSync(outsideSkill, { recursive: true })

    writeFileSync(secret, 'top-secret', 'utf8')
    writeFileSync(
      join(src, 'bad-link', 'SKILL.md'),
      '---\nname: bad-link\ndescription: symlink test\n---\n# Test\n',
      'utf8',
    )
    symlinkSync(secret, join(src, 'bad-link', 'leak.txt'))

    writeFileSync(
      join(src, 'cyclic-link', 'SKILL.md'),
      '---\nname: cyclic-link\ndescription: cyclic test\n---\n# Test\n',
      'utf8',
    )
    symlinkSync('.', join(src, 'cyclic-link', 'loop'))

    writeFileSync(
      join(outsideSkill, 'SKILL.md'),
      '---\nname: escaped-skill\ndescription: outside dir\n---\n# Outside\n',
      'utf8',
    )
    symlinkSync(outsideSkill, join(src, 'escaped-skill'))

    assert.throws(
      () => exportAgentSkills({ skills: ['../escape'], sourceDir: src, outDir: out }),
      /Invalid skill name/,
    )
    assert.throws(
      () => exportAgentSkills({ skills: ['nonexistent-skill'], sourceDir: src, outDir: out }),
      /not found/,
    )
    assert.throws(
      () => exportAgentSkills({ skills: ['bad-link'], sourceDir: src, outDir: out }),
      /escapes allowed root/,
    )
    assert.throws(
      () => exportAgentSkills({ skills: ['cyclic-link'], sourceDir: src, outDir: out }),
      /cyclic directory symlink/,
    )
    assert.throws(
      () => exportAgentSkills({ skills: ['escaped-skill'], sourceDir: src, outDir: out }),
      /escapes allowed root/,
    )
    assert.throws(
      () => exportAgentSkills({ skills: ['bad-link'], sourceDir: src, outDir: src }),
      /Refusing to write exports/,
    )
    assert.throws(
      () => exportAgentSkills({ skills: ['bad-link'], sourceDir: src, outDir: parse(tmp).root }),
      /Refusing to write exports/,
    )
  } finally {
    rmSync(tmp, { recursive: true, force: true })
  }
})

test('parseCliArgs supports space and equals syntax and rejects missing or unknown flags', () => {
  const parsed = parseCliArgs([
    '--skills=credentials, research-provenance',
    '--out=dist/custom-skills',
    '--dry-run',
    '--clean',
  ])
  assert.deepEqual(parsed.skills, ['credentials', 'research-provenance'])
  assert.equal(parsed.outDir.endsWith('dist/custom-skills'), true)
  assert.equal(parsed.dryRun, true)
  assert.equal(parsed.clean, true)
  assert.throws(() => parseCliArgs(['--unknown-flag']), /Unknown argument/)
  assert.throws(() => parseCliArgs(['--out', '--dry-run']), /--out requires a value/)
  assert.throws(() => parseCliArgs(['--skills=,,,']), /requires at least one skill name/)
  assert.throws(() => parseCliArgs(['--dry-run=false']), /does not accept a value/)
  assert.throws(() => parseCliArgs(['--clean=false']), /does not accept a value/)
})
