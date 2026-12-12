import os from "node:os";
import path from "node:path";

export interface RuntimeConfig {
  timeoutMs: number;
  retries: number;
  rateLimitRps: number;
  /** Optional per-host RPS overrides (e.g. NCBI, AlphaFold, Semantic Scholar). */
  hostRateLimits?: Record<string, number>;
  cacheTtlMs: number;
  cacheDir: string;
  /** Upper bound for the on-disk cache; older files are removed first. */
  cacheMaxBytes?: number;
  /** Upper bound for in-memory LRU cache entries (0 disables). */
  memCacheEntries?: number;
  /** Upper bound for in-memory LRU cache estimated bytes. */
  memCacheMaxBytes?: number;
  /** Consecutive retryable failures before opening a per-host circuit breaker (0 disables). */
  circuitBreakerThreshold?: number;
  /** Milliseconds a tripped per-host circuit breaker stays open before probing. */
  circuitBreakerCooldownMs?: number;
  /** Coordinate rate limits across local processes sharing `cacheDir` via lease files. */
  crossProcessRateLimit?: boolean;
  /** Soft byte budget for serialized MCP tool output (0 disables). */
  maxToolOutputBytes?: number;
  userAgent: string;
  maxBodyBytes: number;
  gtexDataset: string;
  gtexGencode: string;
  gtexGenome: string;
  cellguideSnapshot: string;
}

export function defaultHostRateLimits(env: NodeJS.ProcessEnv = process.env): Record<string, number> {
  return {
    "eutils.ncbi.nlm.nih.gov": env.NCBI_API_KEY?.trim() ? 9 : 2.8,
    "api.semanticscholar.org": env.S2_API_KEY?.trim() ? 8 : 1,
    "alphafold.ebi.ac.uk": 1,
    "rest.ensembl.org": 10,
    "www.ebi.ac.uk": 5,
    "api.genome.ucsc.edu": 2,
    "jaspar.elixir.no": 3,
    "search.foldseek.com": 1,
  };
}

export function cacheDirFor(platform: NodeJS.Platform, env: NodeJS.ProcessEnv, home: string): string {
  if (env.PHI_OMICS_CACHE_DIR) return env.PHI_OMICS_CACHE_DIR;
  if (platform === "win32") {
    const base = env.LOCALAPPDATA || path.join(home, "AppData", "Local");
    return path.join(base, "phi-omics-mcp", "cache");
  }
  const base = env.XDG_CACHE_HOME || path.join(home, ".cache");
  return path.join(base, "phi-omics-mcp");
}

function integer(env: NodeJS.ProcessEnv, name: string, fallback: number): number {
  const raw = env[name];
  if (raw == null || raw === "") return fallback;
  const value = Number(raw);
  if (!Number.isFinite(value)) throw new Error(`${name} must be a number`);
  return value;
}

export function loadConfig(env: NodeJS.ProcessEnv = process.env): RuntimeConfig {
  return {
    timeoutMs: integer(env, "PHI_OMICS_TIMEOUT_MS", 30_000),
    retries: integer(env, "PHI_OMICS_RETRIES", 2),
    rateLimitRps: integer(env, "PHI_OMICS_RATE_LIMIT_RPS", 4),
    hostRateLimits: defaultHostRateLimits(env),
    cacheTtlMs: integer(env, "PHI_OMICS_CACHE_TTL_MS", 6 * 60 * 60 * 1000),
    cacheDir: cacheDirFor(process.platform, env, os.homedir()),
    cacheMaxBytes: integer(env, "PHI_OMICS_CACHE_MAX_BYTES", 500_000_000),
    memCacheEntries: integer(env, "PHI_OMICS_MEM_CACHE_ENTRIES", 256),
    memCacheMaxBytes: integer(env, "PHI_OMICS_MEM_CACHE_MAX_BYTES", 16_000_000),
    circuitBreakerThreshold: integer(env, "PHI_OMICS_CB_THRESHOLD", 5),
    circuitBreakerCooldownMs: integer(env, "PHI_OMICS_CB_COOLDOWN_MS", 30_000),
    crossProcessRateLimit: env.PHI_OMICS_CROSS_PROCESS_RL !== "0",
    maxToolOutputBytes: integer(env, "PHI_OMICS_MAX_TOOL_OUTPUT_BYTES", 64_000),
    userAgent: env.PHI_OMICS_USER_AGENT || "phi-omics-mcp/1.0 (+https://github.com/dxsbiocc/phi-packages)",
    maxBodyBytes: integer(env, "PHI_OMICS_MAX_BODY_BYTES", 8_000_000),
    gtexDataset: env.GTEX_DATASET || "gtex_v10",
    gtexGencode: env.GTEX_GENCODE || "v39",
    gtexGenome: env.GTEX_GENOME || "GRCh38/hg38",
    cellguideSnapshot: env.CELLGUIDE_SNAPSHOT || "1692975365",
  };
}
