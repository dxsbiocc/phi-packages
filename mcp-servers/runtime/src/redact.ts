const QUICK_CHECK = /key|token|secret|pass|auth|bearer|basic|cred|:\/\//i;

const SECRET_PATTERNS: ReadonlyArray<[RegExp, string]> = [
  // Query-string credentials: ?api_key=..., &access_token=..., &secret=... (excludes page_token/keyword/author)
  [/([?&](?:api[_-]?key|apikey|access[_-]?token|auth[_-]?token|refresh[_-]?token|secret(?:[_-]?key)?|password|passwd)=)([^&\s'"`]+)/gi, "$1[REDACTED]"],
  // Explicit Authorization header with Bearer/Basic scheme (redacts even short tokens)
  [/(\bauthorization\s*[:=]\s*['"]?(?:Bearer|Basic)\s+)([^\s'",;}\]]+)/gi, "$1[REDACTED]"],
  // Standalone Bearer token
  [/\b(Bearer)\s+[A-Za-z0-9._\-+/=]{6,}/gi, "$1 [REDACTED]"],
  // Standalone Basic auth credential (case-sensitive "Basic" + Base64-like token with digits/symbols/mixed case so biomedical prose like "basic leucine zipper" or "Basic research" is never corrupted)
  [/\b(Basic)\s+(?=[A-Za-z0-9+/=]{8,}(?:[^A-Za-z]|$))(?=[A-Za-z0-9+/=]*(?:[0-9+/=]|[A-Z][a-z]+[A-Z]|[a-z]+[A-Z]))[A-Za-z0-9+/=]{8,}/g, "$1 [REDACTED]"],
  // Header or CLI flags: x-api-key: ..., authorization: ..., --api-key=..., --access-token=..., --secret=..., --password=...
  [/((?:\b(?:x-api-key|api-key|authorization)|(?:^|[\s([{,])--(?:api[-_]?key|access[-_]?token|auth[-_]?token|secret|password))\s*[:=]\s*)(?!\[REDACTED\]|(?:Bearer|Basic)\s+\[REDACTED\])(['"]?)([^\s'",;}\]]+)\2/gi, "$1$2[REDACTED]$2"],
  // Uppercase env-style assignments: NCBI_API_KEY=..., S2_API_KEY=..., AUTH_TOKEN=...
  [/\b([A-Z][A-Z0-9_]*(?:_API_KEY|_ACCESS_TOKEN|_AUTH_TOKEN|_SECRET|_PASSWORD|_PASSWD|_PRIVATE_KEY)|(?:API_KEY|ACCESS_TOKEN|AUTH_TOKEN|SECRET_KEY|PASSWORD|PASSWD))=('[^']*'|"[^"]*"|[^\s,;]+)/g, "$1=[REDACTED]"],
  // JSON string properties for genuine credential keys (excludes author, inchikey, keywords, next_page_token)
  [/("(?:x-api-key|api[_-]?key|apikey|access[_-]?token|auth[_-]?token|refresh[_-]?token|bearer[_-]?token|client[_-]?secret|secret(?:[_-]?key)?|private[_-]?key|password|passwd|authorization)"\s*:\s*")((?:\\.|[^"\\])+)(")/gi, "$1[REDACTED]$3"],
];

const EMBEDDED_URL_USERINFO = /(\b[a-z][a-z0-9+.-]*:\/\/)([^/?#\s'"]+)@/gi;

function stripUrlUserinfo(input: string): string {
  if (!input.includes("://") || !input.includes("@")) return input;
  return input.replace(EMBEDDED_URL_USERINFO, (_match, scheme: string, userinfo: string) => {
    const colon = userinfo.indexOf(":");
    return colon >= 0 ? `${scheme}${userinfo.slice(0, colon)}:[REDACTED]@` : `${scheme}[REDACTED]@`;
  });
}

/**
 * Redact API keys, bearer tokens, embedded URL userinfo, and secret query/header parameters
 * from logs and error text. Uses a zero-allocation fast path when no sensitive marker is present.
 */
export function redactSecrets(input: string): string {
  if (!input || !QUICK_CHECK.test(input)) return input;
  let out = stripUrlUserinfo(input);
  for (const [pattern, replacement] of SECRET_PATTERNS) {
    out = out.replace(pattern, replacement);
  }
  return out;
}

/** Redact sensitive query parameters and userinfo credentials from a URL string before logging or surfacing in errors. */
export function redactUrl(rawUrl: string): string {
  return redactSecrets(rawUrl);
}
