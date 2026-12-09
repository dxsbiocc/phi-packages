// Private R runtimes. phi never uses an R the user installed: the lock pins the
// upstream R installer by sha256, and it is unpacked into the phi root without admin
// rights, registry entries or changes to /Library.
//
// macOS: CRAN's R.framework hard-codes /Library/Frameworks/R.framework in shell
// scripts, config files and every Mach-O load command, and so does every compiled CRAN
// package. Text files are rewritten to the private R_HOME. Mach-O load commands are
// rewritten to @executable_path/../../, which resolves from bin/exec/R (the only
// executable that loads R code) to R_HOME. Without that, dyld prefers a system R of the
// same minor version over the private one, and the process mixes two R builds.

import { spawn } from 'node:child_process'
import { existsSync } from 'node:fs'
import { mkdir, open, readFile, readdir, rename, rm, writeFile } from 'node:fs/promises'
import { join, relative } from 'node:path'

export type Runtime = {
  version: string
  kind: 'macos-pkg' | 'inno'
  repo: string
  path: string
  sha256: string
  rHome: string // relative to the unpacked runtime directory
}

export function exec(cmd: string, args: string[], env?: NodeJS.ProcessEnv): Promise<string> {
  return new Promise((ok, fail) => {
    const child = spawn(cmd, args, { env: env ?? process.env, stdio: ['ignore', 'pipe', 'pipe'] })
    let out = ''
    child.stdout.on('data', (d) => (out += d))
    child.stderr.on('data', (d) => (out += d))
    child.on('error', fail)
    child.on('close', (code) => (code === 0 ? ok(out) : fail(new Error(`${cmd} ${args.join(' ')}\n${out}`))))
  })
}

const FRAMEWORK = '/Library/Frameworks/R.framework/'
const LOAD_COMMANDS = new Set([
  0xc, // LC_LOAD_DYLIB
  0xd, // LC_ID_DYLIB
  0x20, // LC_LAZY_LOAD_DYLIB
  0x80000018, // LC_LOAD_WEAK_DYLIB
  0x8000001f, // LC_REEXPORT_DYLIB
  0x80000023, // LC_LOAD_UPWARD_DYLIB
  0x8000001c // LC_RPATH
])

function relocated(path: string, rMinor: string): string {
  const homes = [`Versions/${rMinor}-arm64/Resources/`, 'Versions/Current/Resources/', 'Resources/']
  for (const home of homes) {
    if (path.startsWith(FRAMEWORK + home)) return '@executable_path/../../' + path.slice(FRAMEWORK.length + home.length)
  }
  if (path === `${FRAMEWORK}Versions/${rMinor}-arm64/R` || path === `${FRAMEWORK}R`) {
    return '@executable_path/../../lib/libR.dylib'
  }
  throw new Error(`unexpected R.framework reference ${path}`)
}

// Rewrites R.framework paths in one thin 64-bit Mach-O slice in place. The replacement
// is always shorter than the original, so it fits in the existing load command.
function patchSlice(buf: Buffer, base: number, rMinor: string, foreign: Set<string>): boolean {
  if (buf.readUInt32LE(base) !== 0xfeedfacf) throw new Error('not a 64-bit Mach-O slice')
  const ncmds = buf.readUInt32LE(base + 16)
  let at = base + 32
  let changed = false
  for (let i = 0; i < ncmds; i++) {
    const cmd = buf.readUInt32LE(at)
    const size = buf.readUInt32LE(at + 4)
    if (LOAD_COMMANDS.has(cmd)) {
      const start = at + buf.readUInt32LE(at + 8)
      const end = buf.indexOf(0, start)
      const name = buf.toString('utf8', start, end)
      if (name.startsWith(FRAMEWORK)) {
        const next = Buffer.from(relocated(name, rMinor))
        buf.fill(0, start, at + size)
        next.copy(buf, start)
        changed = true
      } else if (name.startsWith('/') && !/^\/(usr\/lib|System)\//.test(name)) {
        foreign.add(name)
      }
    }
    at += size
  }
  return changed
}

async function patchMachO(file: string, rMinor: string, foreign: Set<string>): Promise<boolean> {
  const fd = await open(file, 'r')
  const head = Buffer.alloc(4)
  await fd.read(head, 0, 4, 0)
  await fd.close()
  const le = head.readUInt32LE(0)
  const be = head.readUInt32BE(0)
  if (le !== 0xfeedfacf && be !== 0xcafebabe) return false
  const buf = await readFile(file)
  let changed = false
  if (le === 0xfeedfacf) {
    changed = patchSlice(buf, 0, rMinor, foreign)
  } else {
    const n = buf.readUInt32BE(4)
    if (n > 16) return false // Java class files share the fat magic
    for (let i = 0; i < n; i++) {
      if (patchSlice(buf, buf.readUInt32BE(8 + i * 20 + 8), rMinor, foreign)) changed = true
    }
  }
  if (changed) await writeFile(file, buf)
  return changed
}

async function walk(dir: string, skip: (name: string) => boolean, out: string[] = []): Promise<string[]> {
  for (const d of await readdir(dir, { withFileTypes: true })) {
    if (skip(d.name)) continue
    const p = join(dir, d.name)
    if (d.isDirectory()) await walk(p, skip, out)
    else if (d.isFile()) out.push(p)
  }
  return out
}

// Patches every Mach-O under dir and re-signs the changed files ad hoc: arm64 refuses
// to map pages whose signature no longer matches. codesign ships with macOS itself.
export async function relocateMachO(
  dir: string,
  rMinor: string
): Promise<{ patched: number; foreign: Record<string, string[]> }> {
  const foreign: Record<string, string[]> = {}
  const files = await walk(dir, (n) => n.endsWith('.dSYM') || n === 'doc' || n === 'help' || n === 'html')
  const patched: string[] = []
  for (const f of files) {
    const refs = new Set<string>()
    if (await patchMachO(f, rMinor, refs)) patched.push(f)
    if (refs.size) foreign[relative(dir, f)] = [...refs].sort()
  }
  for (let i = 0; i < patched.length; i += 64) {
    await exec('/usr/bin/codesign', ['--force', '--sign', '-', ...patched.slice(i, i + 64)])
  }
  return { patched: patched.length, foreign }
}

// Optional modules that also need software outside CRAN's R.framework (XQuartz, CRAN's
// separate tcltk.pkg); R only loads them on demand, exactly as with a stock install.
const OPTIONAL = /^(modules\/R_X11\.so|modules\/R_de\.so|library\/tcltk\/libs\/|library\/grDevices\/libs\/cairo\.so)/

async function relocateText(runtimeDir: string, rHome: string, rMinor: string): Promise<void> {
  const home = join(runtimeDir, rHome)
  const files = ['bin/R', 'etc/Makeconf', 'etc/Renviron', 'fontconfig/fonts/fonts.conf', 'lib/pkgconfig/libR.pc']
  for (const rel of files) {
    const p = join(home, rel)
    if (!existsSync(p)) continue
    const text = (await readFile(p, 'utf8'))
      .replaceAll(`${FRAMEWORK}Versions/${rMinor}-arm64/Resources`, home)
      .replaceAll(`${FRAMEWORK}Resources`, home)
      .replaceAll(`-F${FRAMEWORK}..`, `-F${runtimeDir}`)
    if (text.includes(FRAMEWORK)) throw new Error(`${p} still references ${FRAMEWORK}`)
    await writeFile(p, text)
  }
}

export type Provisioned = { rHome: string; rscript: string; r: string; env: Record<string, string>; patched: number }

// Unpacks the runtime installer into dest (atomically) and returns how to invoke it.
export async function provisionR(rt: Runtime, installer: string, dest: string): Promise<Provisioned> {
  const rMinor = rt.version.split('.').slice(0, 2).join('.')
  const rHome = join(dest, rt.rHome)
  const marker = join(dest, 'phi-runtime.json')
  const win = rt.kind === 'inno'
  const result = (patched: number): Provisioned => ({
    rHome,
    r: join(rHome, 'bin', win ? 'R.exe' : 'R'),
    rscript: join(rHome, 'bin', win ? 'Rscript.exe' : 'Rscript'),
    // Rscript has /Library/Frameworks/... compiled in; RHOME overrides it.
    env: win ? {} : { RHOME: rHome },
    patched
  })
  if (existsSync(marker)) return result(JSON.parse(await readFile(marker, 'utf8')).patched)

  const tmp = `${dest}.tmp-${process.pid}`
  await rm(dest, { recursive: true, force: true })
  await rm(tmp, { recursive: true, force: true })
  await mkdir(tmp, { recursive: true })
  let patched = 0
  if (rt.kind === 'macos-pkg') {
    const expanded = join(tmp, '.pkg')
    await exec('/usr/sbin/pkgutil', ['--expand', installer, expanded])
    await exec('tar', ['-xf', join(expanded, 'R-fw.pkg', 'Payload'), '-C', tmp])
    await rm(expanded, { recursive: true, force: true })
    // Load commands become location independent; only text files name the final path.
    const r = await relocateMachO(join(tmp, rt.rHome), rMinor)
    const required = Object.entries(r.foreign).filter(([f]) => !OPTIONAL.test(f))
    if (required.length) throw new Error(`R runtime links outside itself: ${JSON.stringify(required)}`)
    patched = r.patched
  } else {
    // Inno Setup, per user, no tasks: no file associations, no registry version key,
    // no shortcuts. R on Windows finds R_HOME from its own executable's location.
    await exec(installer, [
      '/VERYSILENT', '/SUPPRESSMSGBOXES', '/NORESTART', '/SP-', '/CURRENTUSER', '/NOICONS',
      '/TASKS=', `/DIR=${tmp}`
    ])
  }
  await rename(tmp, dest)
  if (rt.kind === 'macos-pkg') await relocateText(dest, rt.rHome, rMinor)
  await writeFile(marker, JSON.stringify({ version: rt.version, sha256: rt.sha256, patched }))
  return result(patched)
}
