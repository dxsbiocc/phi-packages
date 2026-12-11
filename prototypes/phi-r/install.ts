// phi-r installer: materializes one platform of an r.lock.json, including the R runtime
// itself. It never resolves dependencies; everything it installs is named, versioned
// and hashed by the lock.
//
// Usage: node install.ts --lock <r.lock.json> --root <dir> [--artifacts <dir>] [--jobs <n>]

import { createHash } from 'node:crypto'
import { createReadStream, createWriteStream, existsSync } from 'node:fs'
import { mkdir, readFile, readdir, rename, rm, symlink, writeFile } from 'node:fs/promises'
import { cpus } from 'node:os'
import { dirname, join, resolve } from 'node:path'
import { Readable } from 'node:stream'
import { pipeline } from 'node:stream/promises'
import { fileURLToPath } from 'node:url'
import { parseArgs } from 'node:util'
import { exec, provisionR, relocateMachO, type Runtime } from './runtime.ts'

type Artifact = { repo: string; path: string; sha256: string }
type Entry = {
  version: string
  kind: 'binary' | 'source'
  repo: string
  path: string
  sha256: string
  needsCompilation: boolean
  depends: string[]
  built?: string
}
type Repo = { url: string; mirrors: string[] }
type Lock = {
  lockVersion: number
  id: string
  r: string
  repos: Record<string, Repo>
  platforms: Record<string, { runtime: Runtime; provided: Record<string, string>; packages: Record<string, Entry> }>
}

const isWindows = process.platform === 'win32'
const here = dirname(fileURLToPath(import.meta.url))
const { values: opts } = parseArgs({
  options: {
    lock: { type: 'string' },
    root: { type: 'string' },
    artifacts: { type: 'string' },
    jobs: { type: 'string', default: '16' }
  }
})
if (!opts.lock || !opts.root) throw new Error('usage: node install.ts --lock <r.lock.json> --root <dir>')

const platform =
  process.platform === 'darwin' && process.arch === 'arm64'
    ? 'darwin-arm64'
    : process.platform === 'win32' && process.arch === 'x64'
      ? 'win-x64'
      : undefined
if (!platform) throw new Error(`unsupported platform ${process.platform}-${process.arch}`)

const lockText = await readFile(opts.lock, 'utf8')
const lock = JSON.parse(lockText) as Lock
const target = lock.platforms[platform]
if (!target) throw new Error(`${opts.lock} has no ${platform} section`)

const root = resolve(opts.root)
const rMinor = lock.r.split('.').slice(0, 2).join('.')
const cacheDir = join(root, 'cache', 'sha256')
const emptyDir = join(root, 'empty')
const jobs = Number(opts.jobs)
const timings: Record<string, number> = {}
const counts = {
  storeHits: 0,
  cacheHits: 0,
  localArtifacts: 0,
  downloaded: 0,
  downloadedBytes: 0,
  sourceBuilt: 0,
  machOPatched: 0
}
const foreignDylibs: Record<string, string[]> = {}

const envKey = createHash('sha256')
  .update(JSON.stringify({ runtime: target.runtime, provided: target.provided, packages: target.packages }))
  .digest('hex')
  .slice(0, 12)
const envDir = join(root, 'envs', `${lock.id}-${envKey}`)
const storePath = (name: string, e: Entry): string =>
  join(root, 'store', platform, rMinor, name, `${e.version}-${e.sha256.slice(0, 12)}`)

async function phase<T>(name: string, run: () => Promise<T>): Promise<T> {
  const t0 = performance.now()
  try {
    return await run()
  } finally {
    timings[name] = Math.round(performance.now() - t0)
  }
}

async function mapLimit<T>(items: T[], limit: number, run: (item: T) => Promise<void>): Promise<void> {
  let next = 0
  const worker = async (): Promise<void> => {
    while (next < items.length) await run(items[next++])
  }
  await Promise.all(Array.from({ length: Math.min(limit, items.length) }, worker))
}

// Streams into a temp file while hashing; the file only becomes visible under its
// sha256 name after the digest matches the lock.
async function hashInto(source: AsyncIterable<Uint8Array>, want: string): Promise<number> {
  const part = join(cacheDir, `${want}.part-${process.pid}`)
  const hash = createHash('sha256')
  let bytes = 0
  await pipeline(
    source,
    async function* (chunks: AsyncIterable<Uint8Array>) {
      for await (const chunk of chunks) {
        hash.update(chunk)
        bytes += chunk.length
        yield chunk
      }
    },
    createWriteStream(part)
  )
  const got = hash.digest('hex')
  if (got !== want) {
    await rm(part, { force: true })
    throw new Error(`sha256 mismatch: got ${got}, lock pins ${want}`)
  }
  await rename(part, join(cacheDir, want))
  return bytes
}

async function artifact(name: string, e: Artifact): Promise<string> {
  const file = join(cacheDir, e.sha256)
  if (existsSync(file)) {
    counts.cacheHits++
    return file
  }
  const local = opts.artifacts && join(opts.artifacts, 'sha256', e.sha256)
  if (local && existsSync(local)) {
    await hashInto(createReadStream(local), e.sha256)
    counts.localArtifacts++
    return file
  }
  const repo = lock.repos[e.repo]
  const errors: string[] = []
  for (const base of [...repo.mirrors, repo.url]) {
    for (let attempt = 1; attempt <= 3; attempt++) {
      try {
        const res = await fetch(`${base}/${e.path}`)
        if (res.status === 429 || res.status >= 500) {
          await res.body?.cancel()
          if (attempt === 3) errors.push(`${base}: HTTP ${res.status}`)
          else await new Promise((ok) => setTimeout(ok, 1000 * 2 ** attempt))
          continue
        }
        if (!res.ok || !res.body) throw new Error(`HTTP ${res.status}`)
        const bytes = await hashInto(Readable.fromWeb(res.body as never), e.sha256)
        counts.downloaded++
        counts.downloadedBytes += bytes
        return file
      } catch (err) {
        // Truncated bodies surface as hash mismatches; both are worth another attempt.
        errors.push(`${base}: ${(err as Error).message}`)
      }
    }
  }
  throw new Error(`${name}: ${errors.join('; ')}`)
}

async function extractBinary(name: string, e: Entry): Promise<void> {
  const dest = storePath(name, e)
  if (existsSync(join(dest, name, 'DESCRIPTION'))) {
    counts.storeHits++
    return
  }
  const file = await artifact(name, e)
  const tmp = `${dest}.tmp-${process.pid}`
  await rm(tmp, { recursive: true, force: true })
  await mkdir(tmp, { recursive: true })
  // bsdtar reads both .tgz and .zip; Windows 10+ ships it as tar.exe.
  await exec('tar', ['-xf', file, '-C', tmp])
  if (!existsSync(join(tmp, name, 'DESCRIPTION'))) throw new Error(`${name}: archive has no ${name}/DESCRIPTION`)
  // CRAN's macOS binaries link /Library/Frameworks/R.framework/...; point them at the
  // R that loads them instead (see runtime.ts).
  if (platform === 'darwin-arm64' && e.needsCompilation) {
    const r = await relocateMachO(join(tmp, name), rMinor)
    counts.machOPatched += r.patched
    for (const [f, refs] of Object.entries(r.foreign)) foreignDylibs[`${name}/${f}`] = refs
  }
  await rename(tmp, dest).catch(async () => rm(tmp, { recursive: true, force: true }))
}

async function installSource(name: string, e: Entry, lib: string): Promise<void> {
  const dest = storePath(name, e)
  if (existsSync(join(dest, name, 'DESCRIPTION'))) {
    counts.storeHits++
    return
  }
  const file = await artifact(name, e)
  const work = join(root, 'tmp', `${name}-${process.pid}`)
  const tmp = `${dest}.tmp-${process.pid}`
  await rm(work, { recursive: true, force: true })
  await rm(tmp, { recursive: true, force: true })
  await mkdir(work, { recursive: true })
  await mkdir(tmp, { recursive: true })
  await exec('tar', ['-xf', file, '-C', work])
  const [top] = await readdir(work)
  await exec(R.r, ['CMD', 'INSTALL', '--no-docs', '--no-multiarch', '-l', tmp, join(work, top)], rEnv(lib))
  await rename(tmp, dest)
  await rm(work, { recursive: true, force: true })
  counts.sourceBuilt++
}

const linkInto = (lib: string, name: string, e: Entry): Promise<void> =>
  symlink(join(storePath(name, e), name), join(lib, name), isWindows ? 'junction' : 'dir')

const t0 = performance.now()
if (existsSync(join(envDir, 'phi-env.json'))) {
  console.log(JSON.stringify({ platform, env: envDir, upToDate: true, totalMs: Math.round(performance.now() - t0) }))
  process.exit(0)
}

await mkdir(cacheDir, { recursive: true })
await mkdir(emptyDir, { recursive: true })

const rt = target.runtime
const R = await phase('runtime', async () =>
  provisionR(
    rt,
    await artifact(`R ${rt.version}`, rt),
    join(root, 'runtimes', 'r', platform, `${rt.version}-${rt.sha256.slice(0, 12)}`)
  )
)
// Apps started from Finder inherit no LANG, and R then runs in the C locale and cannot
// read non-ASCII file or column names. Only the character type is forced, so message
// language still follows the user. R on Windows is UTF-8 natively since 4.2.
const locale = platform === 'darwin-arm64' ? { LC_CTYPE: 'en_US.UTF-8' } : {}
const runtimeEnv = { ...R.env, ...locale, R_LIBS_USER: emptyDir, R_LIBS_SITE: emptyDir }
const rEnv = (lib: string): NodeJS.ProcessEnv => ({ ...process.env, ...runtimeEnv, R_LIBS: lib })

const entries = Object.entries(target.packages)
const binaries = entries.filter(([, e]) => e.kind === 'binary')
const sources = entries.filter(([, e]) => e.kind === 'source')

await phase('binaries', () => mapLimit(binaries, jobs, ([n, e]) => extractBinary(n, e)))
await phase('sourceArtifacts', () => mapLimit(sources, jobs, async ([n, e]) => void (await artifact(n, e))))

const tmpEnv = `${envDir}.tmp-${process.pid}`
const lib = join(tmpEnv, 'library')
await rm(tmpEnv, { recursive: true, force: true })
await mkdir(lib, { recursive: true })
await phase('link', () => mapLimit(binaries, jobs, ([n, e]) => linkInto(lib, n, e)))

// Source packages install in dependency order; independent ones run in parallel.
await phase('sourceInstall', async () => {
  const pending = new Map(sources)
  while (pending.size) {
    const ready = [...pending].filter(([, e]) => !e.depends.some((d) => pending.has(d)))
    if (!ready.length) throw new Error(`dependency cycle among ${[...pending.keys()].join(', ')}`)
    await mapLimit(ready, jobs, async ([n, e]) => {
      await installSource(n, e, lib)
      await linkInto(lib, n, e)
    })
    for (const [n] of ready) pending.delete(n)
  }
})

await phase('verify', async () => {
  const expected = [
    ...entries.map(([n, e]) => `${n}\t${e.version}\tenv`),
    ...Object.entries(target.provided).map(([n, v]) => `${n}\t${v}\tr`)
  ]
  const list = join(tmpEnv, 'expected.tsv')
  await writeFile(list, expected.join('\n') + '\n')
  const out = await exec(R.rscript, ['--vanilla', join(here, 'verify.R'), list, lib, rt.version], rEnv(lib))
  process.stderr.write(out)
})

await writeFile(
  join(tmpEnv, 'phi-env.json'),
  JSON.stringify(
    {
      id: lock.id,
      platform,
      r: lock.r,
      rHome: R.rHome,
      rscript: R.rscript,
      lockSha256: createHash('sha256').update(lockText).digest('hex'),
      library: join(envDir, 'library'),
      env: { ...runtimeEnv, R_LIBS: join(envDir, 'library') }
    },
    null,
    2
  )
)
// Rename into place: a running R session keeps using the old directory (Windows cannot
// replace loaded DLLs), new sessions pick up the new one through the pointer file.
await rename(tmpEnv, envDir)
const pointer = join(root, 'envs', `${lock.id}.json`)
await writeFile(`${pointer}.tmp`, JSON.stringify({ env: envDir }))
await rename(`${pointer}.tmp`, pointer)

console.log(
  JSON.stringify({
    platform,
    env: envDir,
    packages: entries.length,
    providedByR: Object.keys(target.provided).length,
    ...counts,
    foreignDylibs,
    downloadedMB: +(counts.downloadedBytes / 2 ** 20).toFixed(1),
    jobs,
    cpus: cpus().length,
    phasesMs: timings,
    totalMs: Math.round(performance.now() - t0)
  })
)
