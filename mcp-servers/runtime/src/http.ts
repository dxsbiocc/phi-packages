import { createHash, randomBytes } from "node:crypto";
import { mkdir, open, readdir, readFile, rename, rm, stat, unlink, writeFile } from "node:fs/promises";
import path from "node:path";
import type { RuntimeConfig } from "./config.js";
import { noteFetch } from "./context.js";
import { redactSecrets } from "./redact.js";

export class InputError extends Error {
  constructor(message: string) {
    super(message);
    this.name = "InputError";
  }
}

export class UpstreamError extends Error {
  readonly status: number | null;
  readonly retryable: boolean;
  constructor(status: number | null, message: string, retryable: boolean) {
    super(redactSecrets(message));
    this.name = "UpstreamError";
    this.status = status;
    this.retryable = retryable;
  }
}

export interface UpstreamRequest {
  headers?: Record<string, string>;
  accept?: string;
  /** Bypass memory/disk cache for stateful submissions or live job status polling. */
  noCache?: boolean;
}

export interface JsonClient {
  getJson(url: string, request?: UpstreamRequest): Promise<unknown>;
  postJson(url: string, body: unknown, request?: UpstreamRequest): Promise<unknown>;
  postForm?(url: string, form: URLSearchParams, request?: UpstreamRequest): Promise<unknown>;
  getText?(url: string, request?: UpstreamRequest): Promise<string>;
}

const nextSlot = new Map<string, number>();

/** Monotonic in-process per-host rate pacer (immune to wall-clock jumps). */
async function paceLocal(host: string, rps: number): Promise<void> {
  if (rps <= 0) return;
  const gap = 1000 / rps;
  const now = performance.now();
  const slot = Math.max(now, nextSlot.get(host) ?? 0);
  nextSlot.set(host, slot + gap);
  const wait = slot - now;
  if (wait > 0) await new Promise((resolve) => setTimeout(resolve, wait));
}

const LEASE_STALE_MS = 2000;
const LEASE_MAX_SPIN_MS = 2000;

/**
 * Lightweight cross-process rate-limit coordinator using atomic O_EXCL lockfiles and slot timestamps
 * under `<cacheDir>/.ratelimit/`. Releases the lock before sleeping so concurrent processes never
 * serialize on wait time; falls back to in-process pacing on filesystem errors or timeout.
 */
export async function acquireCrossProcessSlot(cacheDir: string, host: string, rps: number): Promise<void> {
  if (rps <= 0) return;
  const gap = 1000 / rps;
  const dir = path.join(cacheDir, ".ratelimit");
  const id = createHash("sha256").update(host).digest("hex").slice(0, 16);
  const slotFile = path.join(dir, `${id}.slot`);
  const lockFile = path.join(dir, `${id}.lock`);
  try {
    await mkdir(dir, { recursive: true });
  } catch {
    await paceLocal(host, rps);
    return;
  }

  const deadline = performance.now() + LEASE_MAX_SPIN_MS;
  let acquired = false;
  while (performance.now() < deadline) {
    try {
      const handle = await open(lockFile, "wx");
      await handle.close();
      acquired = true;
      break;
    } catch (error) {
      const code = (error as NodeJS.ErrnoException | null)?.code;
      if (code !== "EEXIST") {
        await paceLocal(host, rps);
        return;
      }
      const info = await stat(lockFile).catch(() => null);
      if (info && Date.now() - info.mtimeMs > LEASE_STALE_MS) {
        await unlink(lockFile).catch(() => undefined);
        continue;
      }
      await new Promise((resolve) => setTimeout(resolve, 15));
    }
  }

  if (!acquired) {
    await paceLocal(host, rps);
    return;
  }

  let waitMs = 0;
  try {
    const now = Date.now();
    const raw = await readFile(slotFile, "utf8").catch(() => "");
    const prev = Number(raw.trim());
    const maxAheadMs = Math.max(10_000, gap * 20);
    const boundedPrev = Number.isFinite(prev) ? Math.min(prev, now + maxAheadMs) : now;
    const slot = Math.max(now, boundedPrev);
    await writeFile(slotFile, String(Math.ceil(slot + gap)));
    waitMs = Math.max(0, slot - now);
  } catch {
    await paceLocal(host, rps);
    return;
  } finally {
    await unlink(lockFile).catch(() => undefined);
  }

  if (waitMs > 0) await new Promise((resolve) => setTimeout(resolve, waitMs));
}

function cacheFile(dir: string, key: string): string {
  const hash = createHash("sha256").update(key).digest("hex");
  return path.join(dir, hash.slice(0, 2), `${hash}.json`);
}

interface CacheHit {
  body: unknown;
  storedAt: number;
}

interface MemEntry {
  body: unknown;
  storedAt: number;
  expires: number;
  bytes: number;
}

function deepFreeze<T>(value: T, seen = new WeakSet<object>()): T {
  if (value === null || typeof value !== "object") return value;
  if (ArrayBuffer.isView(value)) return value;
  const obj = value as object;
  if (seen.has(obj) || Object.isFrozen(obj)) return value;
  seen.add(obj);
  if (Array.isArray(value)) {
    for (const item of value) deepFreeze(item, seen);
  } else {
    for (const key of Object.keys(obj)) {
      deepFreeze((obj as Record<string, unknown>)[key], seen);
    }
  }
  return Object.freeze(value);
}

/** O(1) bounded in-memory LRU cache keyed by request fingerprint. */
export class MemoryLruCache {
  private readonly entries = new Map<string, MemEntry>();
  private totalBytes = 0;

  constructor(
    private readonly maxEntries: number,
    private readonly maxBytes: number,
  ) {}

  get size(): number {
    return this.entries.size;
  }

  get bytes(): number {
    return this.totalBytes;
  }

  get(key: string, now = Date.now()): CacheHit | undefined {
    if (this.maxEntries <= 0 || this.maxBytes <= 0) return undefined;
    const entry = this.entries.get(key);
    if (!entry) return undefined;
    if (entry.expires < now) {
      this.entries.delete(key);
      this.totalBytes -= entry.bytes;
      return undefined;
    }
    // Refresh recency in Map insertion order.
    this.entries.delete(key);
    this.entries.set(key, entry);
    return { body: entry.body, storedAt: entry.storedAt };
  }

  set(key: string, body: unknown, storedAt: number, ttlMs: number, bytes: number): void {
    if (this.maxEntries <= 0 || this.maxBytes <= 0 || ttlMs <= 0) return;
    if (!Number.isFinite(bytes) || bytes < 0 || bytes > this.maxBytes) return;
    const existing = this.entries.get(key);
    if (existing) {
      this.totalBytes -= existing.bytes;
      this.entries.delete(key);
    }
    while (this.entries.size >= this.maxEntries || this.totalBytes + bytes > this.maxBytes) {
      const oldestKey = this.entries.keys().next().value;
      if (oldestKey === undefined) break;
      const oldest = this.entries.get(oldestKey);
      this.entries.delete(oldestKey);
      if (oldest) this.totalBytes -= oldest.bytes;
    }
    this.entries.set(key, { body: deepFreeze(body), storedAt, expires: storedAt + ttlMs, bytes });
    this.totalBytes += bytes;
  }
}

interface BreakerState {
  status: "closed" | "open" | "half-open";
  failures: number;
  openedAt: number;
  probeInFlight: boolean;
}

/** Per-host circuit breaker preventing cascading timeouts when an upstream database is down. */
export class CircuitBreaker {
  private readonly hosts = new Map<string, BreakerState>();

  constructor(
    private readonly threshold: number,
    private readonly cooldownMs: number,
    private readonly nowFn: () => number = () => performance.now(),
  ) {}

  /** Returns null if the request may proceed, or remaining cooldown seconds when open. */
  beforeRequest(host: string): number | null {
    if (this.threshold <= 0) return null;
    const state = this.hosts.get(host);
    if (!state || state.status === "closed") return null;
    const now = this.nowFn();
    if (state.status === "open") {
      const elapsed = now - state.openedAt;
      if (elapsed < this.cooldownMs) {
        return Math.max(1, Math.ceil((this.cooldownMs - elapsed) / 1000));
      }
      state.status = "half-open";
      state.probeInFlight = true;
      return null;
    }
    // half-open: allow only one probe at a time.
    if (state.probeInFlight) return 1;
    state.probeInFlight = true;
    return null;
  }

  recordSuccess(host: string): void {
    if (this.threshold <= 0) return;
    this.hosts.delete(host);
  }

  recordFailure(host: string, retryable: boolean): void {
    if (this.threshold <= 0) return;
    const state = this.hosts.get(host) ?? { status: "closed", failures: 0, openedAt: 0, probeInFlight: false };
    if (!retryable) {
      // Non-retryable 4xx (e.g. 404) proves upstream is reachable; close half-open probe cleanly.
      if (state.status === "half-open") this.hosts.delete(host);
      return;
    }
    state.failures += 1;
    if (state.status === "half-open" || state.failures >= this.threshold) {
      state.status = "open";
      state.openedAt = this.nowFn();
      state.probeInFlight = false;
    }
    this.hosts.set(host, state);
  }

  statusOf(host: string): "closed" | "open" | "half-open" {
    return this.hosts.get(host)?.status ?? "closed";
  }
}

async function readCache(file: string, ttlMs: number): Promise<(CacheHit & { bytes: number }) | undefined> {
  try {
    const raw = await readFile(file, "utf8");
    const parsed = JSON.parse(raw) as { expires: number; stored?: number; body: unknown };
    if (parsed.expires < Date.now()) return undefined;
    // Entries written before `stored` existed: the best estimate is expiry minus the lifetime.
    return { body: parsed.body, storedAt: parsed.stored ?? parsed.expires - ttlMs, bytes: Buffer.byteLength(raw, "utf8") };
  } catch {
    return undefined;
  }
}

async function writeCache(file: string, body: unknown, ttlMs: number): Promise<number> {
  if (ttlMs <= 0) return 0;
  await mkdir(path.dirname(file), { recursive: true });
  const now = Date.now();
  const payload = JSON.stringify({ expires: now + ttlMs, stored: now, body });
  // Write then rename so a concurrent reader never sees half a file.
  const temp = `${file}.${randomBytes(6).toString("hex")}.tmp`;
  await writeFile(temp, payload);
  await rename(temp, file);
  return Buffer.byteLength(payload, "utf8");
}

async function mapConcurrent<T, R>(items: readonly T[], concurrency: number, fn: (item: T) => Promise<R>): Promise<R[]> {
  const results = new Array<R>(items.length);
  let next = 0;
  const workers = Array.from({ length: Math.min(concurrency, items.length) }, async () => {
    for (;;) {
      const idx = next;
      next += 1;
      if (idx >= items.length) break;
      results[idx] = await fn(items[idx]!);
    }
  });
  await Promise.all(workers);
  return results;
}

const SWEEP_EVERY_MS = 10 * 60 * 1000;
const SWEEP_CONCURRENCY = 8;
let lastSweep = 0;
let sweepInFlight = false;

function warn(message: string, detail: unknown): void {
  const text = redactSecrets(detail instanceof Error ? detail.message : String(detail));
  process.stderr.write(`${JSON.stringify({ level: "warn", message, detail: text })}\n`);
}

/**
 * Keep the on-disk cache bounded: drop files older than the TTL, then the oldest files until the
 * directory is under 80% of the cap. Uses bounded concurrency and never blocks a request.
 */
export async function sweepCache(dir: string, ttlMs: number, maxBytes: number, now = Date.now()): Promise<{ removed: number; bytes: number }> {
  const buckets = (await readdir(dir, { withFileTypes: true }).catch(() => []))
    .filter((entry) => entry.isDirectory() && entry.name !== ".ratelimit");

  const candidatePaths: string[] = [];
  await mapConcurrent(buckets, SWEEP_CONCURRENCY, async (bucket) => {
    const bucketDir = path.join(dir, bucket.name);
    const names = await readdir(bucketDir).catch(() => [] as string[]);
    for (const name of names) candidatePaths.push(path.join(bucketDir, name));
  });

  const statResults = await mapConcurrent(candidatePaths, SWEEP_CONCURRENCY, async (file) => {
    const info = await stat(file).catch(() => null);
    return info?.isFile() ? { file, size: info.size, mtime: info.mtimeMs } : null;
  });

  const expired: string[] = [];
  let kept: { file: string; size: number; mtime: number }[] = [];
  for (const entry of statResults) {
    if (!entry) continue;
    if (now - entry.mtime > ttlMs) expired.push(entry.file);
    else kept.push(entry);
  }

  let bytes = kept.reduce((sum, entry) => sum + entry.size, 0);
  const toEvict: string[] = [...expired];
  if (bytes > maxBytes) {
    kept = kept.sort((left, right) => left.mtime - right.mtime);
    for (const entry of kept) {
      if (bytes <= maxBytes * 0.8) break;
      toEvict.push(entry.file);
      bytes -= entry.size;
    }
  }

  await mapConcurrent(toEvict, SWEEP_CONCURRENCY, (file) => rm(file, { force: true }));
  return { removed: toEvict.length, bytes };
}

function maybeSweep(config: RuntimeConfig): void {
  const now = Date.now();
  if (config.cacheTtlMs <= 0 || sweepInFlight || now - lastSweep < SWEEP_EVERY_MS) return;
  lastSweep = now;
  sweepInFlight = true;
  void sweepCache(config.cacheDir, config.cacheTtlMs, config.cacheMaxBytes ?? DEFAULT_CACHE_MAX_BYTES)
    .catch((error: unknown) => warn("cache sweep failed", error))
    .finally(() => { sweepInFlight = false; });
}

export const DEFAULT_CACHE_MAX_BYTES = 500_000_000;
export const DEFAULT_MEM_CACHE_ENTRIES = 256;
export const DEFAULT_MEM_CACHE_MAX_BYTES = 16_000_000;
export const DEFAULT_CB_THRESHOLD = 5;
export const DEFAULT_CB_COOLDOWN_MS = 30_000;

function retryAfterMs(response: Response): number | null {
  const header = response.headers?.get?.("retry-after");
  if (!header) return null;
  const seconds = Number(header);
  const ms = Number.isFinite(seconds) ? seconds * 1000 : Date.parse(header) - Date.now();
  return Number.isFinite(ms) && ms > 0 ? Math.min(ms, 10_000) : null;
}

/** Read a response body without buffering more than `max` bytes. */
async function readBounded(response: Response, max: number): Promise<string> {
  const declared = Number(response.headers?.get?.("content-length"));
  if (Number.isFinite(declared) && declared > max) {
    await response.body?.cancel();
    throw new UpstreamError(response.status, `response exceeded ${max} bytes`, false);
  }
  if (!response.body) {
    const text = await response.text();
    if (Buffer.byteLength(text) > max) throw new UpstreamError(response.status, `response exceeded ${max} bytes`, false);
    return text;
  }
  const reader = response.body.getReader();
  const chunks: Uint8Array[] = [];
  let total = 0;
  for (;;) {
    const { done, value } = await reader.read();
    if (done) break;
    total += value.byteLength;
    if (total > max) {
      await reader.cancel();
      throw new UpstreamError(response.status, `response exceeded ${max} bytes`, false);
    }
    chunks.push(value);
  }
  return Buffer.concat(chunks).toString("utf8");
}

function effectiveRps(config: RuntimeConfig, host: string): number {
  if (config.rateLimitRps <= 0) return 0;
  return config.hostRateLimits?.[host] ?? config.rateLimitRps;
}

export class UpstreamClient implements JsonClient {
  private readonly memCache: MemoryLruCache;
  private readonly breaker: CircuitBreaker;

  constructor(
    private readonly config: RuntimeConfig,
    private readonly fetchImpl: typeof fetch = fetch,
  ) {
    this.memCache = new MemoryLruCache(
      config.memCacheEntries ?? DEFAULT_MEM_CACHE_ENTRIES,
      config.memCacheMaxBytes ?? DEFAULT_MEM_CACHE_MAX_BYTES,
    );
    this.breaker = new CircuitBreaker(
      config.circuitBreakerThreshold ?? DEFAULT_CB_THRESHOLD,
      config.circuitBreakerCooldownMs ?? DEFAULT_CB_COOLDOWN_MS,
    );
  }

  getJson(url: string, request?: UpstreamRequest): Promise<unknown> {
    return this.request(url, "GET", undefined, request, "json");
  }

  postJson(url: string, body: unknown, request?: UpstreamRequest): Promise<unknown> {
    return this.request(url, "POST", body, request, "json");
  }

  postForm(url: string, form: URLSearchParams, request?: UpstreamRequest): Promise<unknown> {
    return this.request(url, "POST", form, { ...request, noCache: request?.noCache ?? true }, "json");
  }

  getText(url: string, request?: UpstreamRequest): Promise<string> {
    return this.request(url, "GET", undefined, request, "text").then((body) => String(body));
  }

  private readonly inFlight = new Map<string, Promise<CacheHit>>();

  private async request(url: string, method: "GET" | "POST", body?: unknown, request?: UpstreamRequest, as: "json" | "text" = "json"): Promise<unknown> {
    if (request?.noCache === true) {
      const hit = await this.fetchFresh(url, method, body, request, as, "", "", false);
      noteFetch(hit.storedAt);
      return hit.body;
    }

    const useCache = this.config.cacheTtlMs > 0;
    const headerKey = request?.headers && Object.keys(request.headers).length > 0 ? ` ${JSON.stringify(request.headers)}` : "";
    const acceptKey = request?.accept ? ` accept=${request.accept}` : "";
    const textKey = as === "text" ? "TEXT " : "";
    const bodyKey = body instanceof URLSearchParams ? body.toString() : JSON.stringify(body);
    const key = method === "GET"
      ? `${textKey}${url}${headerKey}${acceptKey}`
      : `${textKey}${method} ${url} ${bodyKey}${headerKey}${acceptKey}`;

    let file = "";
    if (useCache) {
      const hot = this.memCache.get(key);
      if (hot !== undefined) {
        noteFetch(hot.storedAt);
        return hot.body;
      }
      file = cacheFile(this.config.cacheDir, key);
      const cached = await readCache(file, this.config.cacheTtlMs);
      if (cached !== undefined) {
        this.memCache.set(key, cached.body, cached.storedAt, this.config.cacheTtlMs, cached.bytes);
        noteFetch(cached.storedAt);
        return cached.body;
      }
    }

    // Identical concurrent requests share one upstream call unless noCache is explicitly set.
    let pending = this.inFlight.get(key);
    if (!pending) {
      pending = this.fetchFresh(url, method, body, request, as, file, key, useCache).finally(() => this.inFlight.delete(key));
      this.inFlight.set(key, pending);
    }
    const hit = await pending;
    noteFetch(hit.storedAt);
    return hit.body;
  }

  private async pace(host: string): Promise<void> {
    const rps = effectiveRps(this.config, host);
    if (rps <= 0) return;
    if (this.config.crossProcessRateLimit !== false && this.config.cacheDir) {
      await acquireCrossProcessSlot(this.config.cacheDir, host, rps);
    } else {
      await paceLocal(host, rps);
    }
  }

  private async fetchFresh(
    url: string,
    method: "GET" | "POST",
    body: unknown,
    request: UpstreamRequest | undefined,
    as: "json" | "text",
    file: string,
    cacheKey: string,
    useCache: boolean,
  ): Promise<CacheHit> {
    const host = new URL(url).host;
    const openWaitSec = this.breaker.beforeRequest(host);
    if (openWaitSec != null) {
      throw new UpstreamError(null, `upstream circuit open for ${host}; retry in ${openWaitSec}s`, true);
    }

    const isForm = body instanceof URLSearchParams;
    const encodedBody = body === undefined ? undefined : isForm ? body.toString() : JSON.stringify(body);
    const contentType = body === undefined
      ? undefined
      : isForm
        ? "application/x-www-form-urlencoded"
        : "application/json";

    let last: UpstreamError | null = null;
    let wait = 0;
    let settled = false;
    try {
    for (let attempt = 0; attempt <= this.config.retries; attempt += 1) {
      await this.pace(host);
      try {
        const response = await this.fetchImpl(url, {
          method,
          headers: {
            accept: request?.accept ?? (as === "json" ? "application/json" : "application/xml, text/xml, text/plain, */*"),
            "user-agent": this.config.userAgent,
            ...(contentType === undefined ? {} : { "content-type": contentType }),
            ...(request?.headers ?? {}),
          },
          body: encodedBody,
          signal: AbortSignal.timeout(this.config.timeoutMs),
        });
        wait = retryAfterMs(response) ?? 0;
        const text = await readBounded(response, this.config.maxBodyBytes);
        if (!response.ok) {
          const rateLimited = (response.status === 400 || response.status === 403)
            && /rate[\s_-]*limit|too many requests|daily budget|quota exceeded/i.test(text);
          const retryable = response.status === 408 || response.status === 429 || response.status >= 500 || rateLimited;
          // Preserve up to 600 chars of redacted response body so agents can self-correct 4xx inputs.
          throw new UpstreamError(response.status, `${response.status} ${redactSecrets(text.slice(0, 600))}`, retryable);
        }
        let parsed: unknown = text;
        if (as === "json") {
          try {
            parsed = text.length === 0 ? null : JSON.parse(text) as unknown;
          } catch {
            const transient = /rate[\s_-]*limit|too many requests|service(?: temporarily)? unavailable|bad gateway|gateway time-?out/i.test(text);
            const snippet = redactSecrets(text.slice(0, 160).replace(/\s+/g, " ").trim());
            throw new UpstreamError(
              response.status,
              snippet ? `upstream response was not JSON: ${snippet}` : "upstream response was not JSON",
              transient,
            );
          }
        }
        this.breaker.recordSuccess(host);
        settled = true;
        const storedAt = Date.now();
        if (useCache) {
          let bytes = Buffer.byteLength(text, "utf8");
          try {
            bytes = await writeCache(file, parsed, this.config.cacheTtlMs) || bytes;
            maybeSweep(this.config);
          } catch (error) {
            warn("cache write failed", error);
          }
          this.memCache.set(cacheKey, parsed, storedAt, this.config.cacheTtlMs, bytes);
        }
        return { body: parsed, storedAt };
      } catch (error) {
        const wrapped = error instanceof UpstreamError
          ? error
          : new UpstreamError(null, error instanceof Error ? error.message : "upstream request failed", true);
        last = wrapped;
        if (!wrapped.retryable || attempt === this.config.retries) break;
        // Full-jitter exponential backoff with Retry-After as floor.
        const capMs = Math.min(10_000, 250 * 2 ** attempt);
        const jitterMs = Math.floor(Math.random() * capMs);
        await new Promise((resolve) => setTimeout(resolve, Math.max(jitterMs, wait)));
      }
    }
    const finalError = last ?? new UpstreamError(null, "upstream request failed", true);
    this.breaker.recordFailure(host, finalError.retryable);
    settled = true;
    throw finalError;
    } finally {
      if (!settled) this.breaker.recordFailure(host, true);
    }
  }
}
