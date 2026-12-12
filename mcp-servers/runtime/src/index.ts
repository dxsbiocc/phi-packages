export { cacheDirFor, defaultHostRateLimits, loadConfig, type RuntimeConfig } from "./config.js";
export { noteFetch, noteSkipped, oldestFetch, withCallContext, type CallContext } from "./context.js";
export {
  acquireCrossProcessSlot,
  CircuitBreaker,
  InputError,
  MemoryLruCache,
  sweepCache,
  UpstreamClient,
  UpstreamError,
  type JsonClient,
  type UpstreamRequest,
} from "./http.js";
export {
  applyPageProjection,
  asArray,
  asRecord,
  cellType,
  clipPageToBudget,
  compound,
  dataset,
  drugCombination,
  drugResponse,
  donor,
  expression,
  failure,
  guard,
  file,
  gene,
  isRecord,
  isValidatedResult,
  labels,
  locusOf,
  makePage,
  markValidatedResult,
  metabolite,
  numberOrNull,
  pageInfo,
  paging,
  projectEntity,
  protein,
  publication,
  sample,
  safeMap,
  sliceList,
  sourceOf,
  text,
  tissue,
  usagePage,
  variant,
  type PageProjectionOptions,
} from "./page.js";
export { redactSecrets, redactUrl } from "./redact.js";
export {
  createServerFromTools,
  helpText,
  InboundLimiter,
  readListenOptions,
  startHttp,
  startStdio,
  toolResult,
  withProvenance,
  type HttpMount,
  type OmicsTool,
  type ServerModule,
} from "./mcp.js";
import { loadConfig } from "./config.js";
import { UpstreamClient } from "./http.js";
import { helpText, readListenOptions, startHttp, startStdio, type ServerModule } from "./mcp.js";

export async function runModule(mod: ServerModule, bin: string, argv: string[] = process.argv.slice(2)): Promise<void> {
  const options = readListenOptions(argv);
  if (options.help) {
    process.stdout.write(helpText(bin, `${mod.name} ${mod.version}`));
    return;
  }
  const client = new UpstreamClient(loadConfig());
  if (!options.http) {
    startStdio(mod, client);
    return;
  }
  const listener = await startHttp([{ path: mod.mcpPath, module: mod }], options, client);
  process.stderr.write(`${mod.name} listening on http://${options.host}:${listener.port}${options.basePath}/health and ${mod.mcpPath}\n`);
}
