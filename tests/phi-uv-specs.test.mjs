import test from 'node:test'
import assert from 'node:assert/strict'
import { existsSync, globSync, readFileSync } from 'node:fs'
import { dirname, join, resolve } from 'node:path'

const ROOT = resolve(import.meta.dirname, '..')
const pySpecs = [
  ...globSync(join(ROOT, 'resources/plugins/*/environments/pyproject.toml')),
  ...globSync(join(ROOT, 'resources/plugins/*/environments/*/pyproject.toml'))
].sort()

test('all Python environments have uv pyproject.toml specs with no-build enforced', () => {
  assert.equal(pySpecs.length, 6, `expected 6 Python uv specs, found ${pySpecs.length}`)

  for (const file of pySpecs) {
    const raw = readFileSync(file, 'utf8')
    assert.match(raw, /^no-build\s*=\s*true\s*$/m, `${file}: must enforce no-build = true`)
    assert.match(raw, /^requires-python\s*=\s*">=3\.14,<3\.15"\s*$/m, `${file}: must pin Python 3.14`)
    assert.doesNotMatch(raw, /sys_platform == 'darwin' and platform_machine == 'x86_64'/, `${file}: must exclude darwin-x64`)
    const darwinUnavail = join(dirname(file), 'darwin-x64.unavailable.json')
    assert.ok(existsSync(darwinUnavail), `${file}: must declare darwin-x64.unavailable.json`)
    assert.equal(JSON.parse(readFileSync(darwinUnavail, 'utf8')).platform, 'darwin-x64')
    assert.doesNotMatch(raw, /"scrublet"/, `${file}: must not depend on scrublet (use scanpy.pp.scrublet)`)
    assert.doesNotMatch(raw, /bioconda/i, `${file}: must not reference bioconda`)
    const lockFile = join(dirname(file), 'uv.lock')
    assert.ok(existsSync(lockFile), `${file}: must have uv.lock`)
    const lockRaw = readFileSync(lockFile, 'utf8')
    assert.match(lockRaw, /^requires-python\s*=\s*"==3\.14\.\*"\s*$/m, `${lockFile}: must be locked for Python 3.14`)
  }
})

test('single-cell-atac declares win-x64 unavailable with signac alternative', () => {
  const unavailFile = join(ROOT, 'resources/plugins/single-cell-atac/environments/win-x64.unavailable.json')
  assert.ok(existsSync(unavailFile), 'single-cell-atac must have win-x64.unavailable.json')
  const data = JSON.parse(readFileSync(unavailFile, 'utf8'))
  assert.equal(data.platform, 'win-x64')
  assert.equal(data.alternative, 'signac')
  assert.ok(Array.isArray(data.modules) && data.modules.includes('snapatac2'))
})

test('gapfill environments configure dl.omicsagent.cn pypi-gapfill find-links', () => {
  for (const rel of [
    'resources/plugins/spatial-transcriptomics/environments/pyproject.toml',
    'resources/plugins/protein-design/environments/pyproject.toml',
    'resources/plugins/single-cell-atac/environments/pyproject.toml'
  ]) {
    const raw = readFileSync(join(ROOT, rel), 'utf8')
    assert.match(raw, /pypi-gapfill\/index\.html"/, `${rel}: must configure pypi-gapfill/index.html find-links`)
  }
  const pathoSpec = join(ROOT, 'resources/plugins/computational-pathology/environments/pyproject.toml')
  const pathoLock = join(ROOT, 'resources/plugins/computational-pathology/environments/uv.lock')
  assert.doesNotMatch(
    readFileSync(pathoSpec, 'utf8'),
    /pypi-gapfill/,
    'computational-pathology resolves on pure PyPI and must not depend on pypi-gapfill'
  )
  assert.ok(existsSync(pathoLock), 'computational-pathology uv.lock must exist')
})

test('phi:base@1 ships unified Python uv spec + cross-platform lock and consolidates 8 lightweight plugins', () => {
  const baseSpec = join(ROOT, 'resources/environments/phi-base/pyproject.toml')
  const baseLock = join(ROOT, 'resources/environments/phi-base/uv.lock')
  const baseDarwinUnavail = join(ROOT, 'resources/environments/phi-base/darwin-x64.unavailable.json')
  assert.ok(existsSync(baseSpec), 'phi-base pyproject.toml must exist')
  assert.ok(existsSync(baseLock), 'phi-base uv.lock must exist')
  assert.match(readFileSync(baseLock, 'utf8'), /^requires-python\s*=\s*"==3\.14\.\*"\s*$/m, 'phi-base uv.lock must be locked for Python 3.14')
  assert.ok(existsSync(baseDarwinUnavail), 'phi-base must declare darwin-x64.unavailable.json')
  assert.equal(JSON.parse(readFileSync(baseDarwinUnavail, 'utf8')).platform, 'darwin-x64')

  const raw = readFileSync(baseSpec, 'utf8')
  assert.match(raw, /^no-build\s*=\s*true\s*$/m)
  assert.match(raw, /^requires-python\s*=\s*">=3\.14,<3\.15"\s*$/m)
  assert.doesNotMatch(raw, /sys_platform == 'darwin' and platform_machine == 'x86_64'/)
  for (const pkg of [
    'numpy',
    'pandas',
    'scipy',
    'scikit-learn',
    'statsmodels',
    'matplotlib',
    'seaborn',
    'ipykernel',
    'nbformat',
    'nbclient',
    'openpyxl',
    'python-docx',
    'python-pptx',
    'pypdf',
    'pdfplumber'
  ]) {
    assert.ok(raw.includes(`"${pkg}"`), `phi-base must include ${pkg}`)
  }

  const lightweightPlugins = [
    'clinical-germline',
    'crispr',
    'immunoinformatics',
    'mendelian-randomization',
    'molecular-cloning',
    'pharmacogenomics',
    'statistical-genetics',
    'wetlab-assay'
  ]
  for (const plugin of lightweightPlugins) {
    assert.equal(
      existsSync(join(ROOT, 'resources/plugins', plugin, 'environments')),
      false,
      `${plugin}: lightweight phi:base@1 plugin must not keep redundant environments/`
    )
    const skillFiles = globSync(join(ROOT, 'resources/plugins', plugin, 'skills/*/SKILL.md'))
    assert.ok(skillFiles.length > 0, `${plugin}: expected at least one SKILL.md`)
    let execSkillCount = 0
    for (const sf of skillFiles) {
      const sRaw = readFileSync(sf, 'utf8')
      if (existsSync(join(dirname(sf), 'scripts'))) {
        execSkillCount += 1
        assert.match(
          sRaw,
          /^\s+environment:\s+phi:base@1\s*$/m,
          `${sf}: lightweight plugin executable skill must bind to phi:base@1`
        )
      } else {
        assert.doesNotMatch(
          sRaw,
          /^\s+environment:\s+\S+/m,
          `${sf}: script-less orchestrator skill must not declare environment`
        )
      }
    }
    assert.ok(execSkillCount > 0, `${plugin}: expected at least one executable skill bound to phi:base@1`)
  }
})
