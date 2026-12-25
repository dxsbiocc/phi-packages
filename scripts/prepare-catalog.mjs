import { spawnSync } from 'node:child_process'
import { readFileSync } from 'node:fs'
import { dirname, resolve } from 'node:path'
import { fileURLToPath } from 'node:url'

const sourceRoot = resolve(dirname(fileURLToPath(import.meta.url)), '..')

export function readPackageVersion(root = sourceRoot) {
  const pkg = JSON.parse(readFileSync(resolve(root, 'package.json'), 'utf8'))
  if (typeof pkg.version !== 'string' || !/^\d+\.\d+\.\d+(?:-[0-9A-Za-z.-]+)?$/.test(pkg.version)) {
    throw new Error(`package.json must declare a valid semver version (got ${JSON.stringify(pkg.version)})`)
  }
  return pkg.version
}

const argv = process.argv.slice(2)
if (process.argv[1] && resolve(process.argv[1]) === fileURLToPath(import.meta.url)) {
  if (argv.includes('--help')) {
    console.log(
      'node scripts/prepare-catalog.mjs --phi ../Phi --out /tmp/phi-registry [--wrapper-version <semver>]'
    )
    process.exit(0)
  }
  function argument(name, fallback) {
    const index = argv.indexOf(name)
    if (index < 0 && fallback !== undefined) return fallback
    const value = index < 0 ? undefined : argv[index + 1]
    if (!value || value.startsWith('--')) throw new Error(`${name} requires a value`)
    return value
  }
  try {
    const phiRoot = resolve(argument('--phi', resolve(sourceRoot, '../Phi')))
    const wrapperVersion = argv.includes('--wrapper-version')
      ? argument('--wrapper-version')
      : readPackageVersion(sourceRoot)
    const command = [
      '--import',
      resolve(phiRoot, 'scripts/test-loader.mjs'),
      resolve(phiRoot, 'scripts/packages/build-registry.ts'),
      '--source',
      sourceRoot,
      '--out',
      resolve(argument('--out')),
      '--wrapper-version',
      wrapperVersion
    ]
    const result = spawnSync(process.execPath, command, { cwd: phiRoot, stdio: 'inherit' })
    if (result.error) throw result.error
    process.exitCode = result.status ?? 1
  } catch (error) {
    console.error(error instanceof Error ? error.message : String(error))
    process.exitCode = 1
  }
}
