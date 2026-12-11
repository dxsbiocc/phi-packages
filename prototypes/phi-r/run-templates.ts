// Runs every omics-visualization template's documented example inside a
// materialized phi-r environment and reports pass/fail and timings.
//
// Usage: node run-templates.ts --env <envs/<id>.json> --out <dir> [--jobs <n>] [--rscript <path>]

import { spawn } from 'node:child_process'
import { existsSync, globSync, statSync } from 'node:fs'
import { mkdir, readFile, writeFile } from 'node:fs/promises'
import { cpus } from 'node:os'
import { dirname, join, relative, resolve } from 'node:path'
import { fileURLToPath } from 'node:url'
import { parseArgs } from 'node:util'

const here = dirname(fileURLToPath(import.meta.url))
const scripts = resolve(here, '../../resources/plugins/visualization/skills/omics-visualization/scripts')
const { values: opts } = parseArgs({
  options: {
    env: { type: 'string' },
    out: { type: 'string' },
    jobs: { type: 'string', default: String(cpus().length) },
    rscript: { type: 'string' },
    only: { type: 'string' },
    timeout: { type: 'string', default: '300' }
  }
})
if (!opts.env || !opts.out) throw new Error('usage: node run-templates.ts --env <pointer.json> --out <dir>')

const pointer = JSON.parse(await readFile(opts.env, 'utf8')) as { env: string }
const meta = JSON.parse(await readFile(join(pointer.env, 'phi-env.json'), 'utf8')) as {
  rscript: string
  env: Record<string, string>
}
const rscript = opts.rscript ?? meta.rscript
const out = resolve(opts.out)
await mkdir(out, { recursive: true })

type Result = { id: string; ok: boolean; ms: number; bytes: number; tail?: string }

const only = opts.only ? new Set(opts.only.split(',')) : undefined
const templates = globSync('**/plot.R', { cwd: scripts })
  .filter((rel) => !only || only.has(dirname(rel).replaceAll('/', '-')))
  .sort()
const results: Result[] = []

function exampleArgs(source: string): string[] | undefined {
  const lines = source.split('\n')
  const inline = lines.map((l) => /^#.*Example:\s*Rscript plot\.R\s+(.+)$/.exec(l)).find(Boolean)
  if (inline) return inline[1].trim().split(/\s+/)
  const at = lines.findIndex((l) => /^#\s*Example:/.test(l))
  for (const line of lines.slice(at + 1, at + 6)) {
    const m = /^#\s*Rscript plot\.R\s+(.+)$/.exec(line)
    if (m) return m[1].trim().split(/\s+/)
  }
  return undefined
}

// Runs from a scratch directory: some templates open R's default device, which would
// otherwise leave Rplots.pdf inside the read-only skill directory.
async function run(dir: string, id: string, args: string[]): Promise<{ code: number | null; log: string }> {
  const cwd = join(out, '.cwd', id)
  await mkdir(cwd, { recursive: true })
  return new Promise((ok) => {
    const child = spawn(rscript, ['--vanilla', join(dir, 'plot.R'), ...args], {
      cwd,
      env: { ...process.env, ...meta.env },
      stdio: ['ignore', 'pipe', 'pipe'],
      timeout: Number(opts.timeout) * 1000
    })
    let log = ''
    child.stdout.on('data', (d) => (log += d))
    child.stderr.on('data', (d) => (log += d))
    child.on('close', (code) => ok({ code, log }))
  })
}

let next = 0
const t0 = performance.now()
await Promise.all(
  Array.from({ length: Number(opts.jobs) }, async () => {
    while (next < templates.length) {
      const rel = templates[next++]
      const dir = join(scripts, dirname(rel))
      const id = dirname(rel).replaceAll('/', '-')
      const args = exampleArgs(await readFile(join(dir, 'plot.R'), 'utf8'))
      if (!args) {
        results.push({ id, ok: false, ms: 0, bytes: 0, tail: 'no "Rscript plot.R" example in header' })
        continue
      }
      const target = join(out, `${id}.pdf`)
      const started = performance.now()
      const inputs = args.slice(0, -1).map((a) => (a.startsWith('-') ? a : join(dir, a)))
      const { code, log } = await run(dir, id, [...inputs, target])
      const bytes = existsSync(target) ? statSync(target).size : 0
      const ok = code === 0 && bytes > 0
      await writeFile(join(out, `${id}.log`), log)
      results.push({
        id,
        ok,
        ms: Math.round(performance.now() - started),
        bytes,
        tail: ok ? undefined : log.trim().split('\n').slice(-6).join('\n')
      })
    }
  })
)

results.sort((a, b) => a.id.localeCompare(b.id))
const failed = results.filter((r) => !r.ok)
const ms = results.map((r) => r.ms).sort((a, b) => a - b)
const summary = {
  templates: results.length,
  passed: results.length - failed.length,
  failed: failed.map((r) => r.id),
  wallSeconds: +((performance.now() - t0) / 1000).toFixed(1),
  medianMs: ms[Math.floor(ms.length / 2)],
  p95Ms: ms[Math.floor(ms.length * 0.95)],
  jobs: Number(opts.jobs)
}
await writeFile(join(out, 'results.json'), JSON.stringify({ summary, results }, null, 2))
console.log(JSON.stringify(summary, null, 2))
for (const r of failed) console.log(`\n--- ${r.id}\n${r.tail}`)
console.log(`\nresults: ${relative(process.cwd(), join(out, 'results.json'))}`)
