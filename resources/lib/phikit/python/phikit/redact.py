"""Secret redaction helpers isomorphic to mcp-servers/runtime/src/redact.ts.

Strips API keys, bearer/basic auth tokens, embedded URL userinfo, passwords,
and secret query/JSON/env values before writing diagnostics, stderr logs, or
error payloads while leaving benign biomedical prose and fields (author,
inchikey, keywords, next_page_token, "basic leucine zipper") intact.
"""
from __future__ import annotations

import re
from urllib.parse import parse_qsl, urlencode, urlsplit, urlunsplit

_QUICK_CHECK = re.compile(r"key|token|secret|pass|auth|bearer|basic|cred|://", re.IGNORECASE)

_EMBEDDED_URL_USERINFO = re.compile(r"(\b[a-z][a-z0-9+.-]*://)([^/?#\s'\"]+)@", re.IGNORECASE)

_PATTERNS: tuple[tuple[re.Pattern[str], str], ...] = (
    # 1. Query-string parameters: ?api_key=..., &access_token=..., &secret=...
    (
        re.compile(
            r"([?&](?:api[_-]?key|apikey|access[_-]?token|auth[_-]?token|refresh[_-]?token|secret(?:[_-]?key)?|password|passwd)=)([^&\s'\"`]+)",
            re.IGNORECASE,
        ),
        r"\1[REDACTED]",
    ),
    # 2. Explicit Authorization header with Bearer/Basic scheme (redacts even short tokens)
    (
        re.compile(
            r"(\bauthorization\s*[:=]\s*['\"]?(?:Bearer|Basic)\s+)([^\s'\",;}\]]+)",
            re.IGNORECASE,
        ),
        r"\1[REDACTED]",
    ),
    # 3. Standalone Bearer token
    (
        re.compile(r"\b(Bearer)\s+[A-Za-z0-9._\-+/=]{6,}", re.IGNORECASE),
        r"\1 [REDACTED]",
    ),
    # 4. Standalone Basic auth credential (case-sensitive "Basic" + Base64-like token so biomedical
    #    prose like "basic leucine zipper" or "Basic research" is never corrupted)
    (
        re.compile(
            r"\b(Basic)\s+(?=[A-Za-z0-9+/=]{8,}(?:[^A-Za-z]|$))(?=[A-Za-z0-9+/=]*(?:[0-9+/=]|[A-Z][a-z]+[A-Z]|[a-z]+[A-Z]))[A-Za-z0-9+/=]{8,}"
        ),
        r"\1 [REDACTED]",
    ),
    # 5. Header / CLI flag values: x-api-key: ..., Authorization: ..., --api-key=..., --access-token=..., --secret=..., --password=...
    (
        re.compile(
            r"((?:\b(?:x-api-key|api-key|authorization)|(?:^|[\s(\[{,])--(?:api[-_]?key|access[-_]?token|auth[-_]?token|secret|password))\s*[:=]\s*)(?!\[REDACTED\]|(?:Bearer|Basic)\s+\[REDACTED\])(['\"]?)([^\s'\",;}\]]+)\2",
            re.IGNORECASE,
        ),
        r"\1\2[REDACTED]\2",
    ),
    # 6. Uppercase env-var assignments: NCBI_API_KEY=..., OPENAI_API_KEY=...
    (
        re.compile(
            r"\b([A-Z][A-Z0-9_]*(?:_API_KEY|_ACCESS_TOKEN|_AUTH_TOKEN|_SECRET|_PASSWORD|_PASSWD|_PRIVATE_KEY)|(?:API_KEY|ACCESS_TOKEN|AUTH_TOKEN|SECRET_KEY|PASSWORD|PASSWD))=('[^']*'|\"[^\"]*\"|[^\s,;]+)"
        ),
        r"\1=[REDACTED]",
    ),
    # 7. JSON string properties with exact sensitive key names (handles escaped quotes)
    (
        re.compile(
            r'("(?:x-api-key|api[_-]?key|apikey|access[_-]?token|auth[_-]?token|refresh[_-]?token|bearer[_-]?token|client[_-]?secret|secret(?:[_-]?key)?|private[_-]?key|password|passwd|authorization)"\s*:\s*")((?:\\.|[^"\\])+)(")',
            re.IGNORECASE,
        ),
        r"\1[REDACTED]\3",
    ),
)

_SENSITIVE_KEY = re.compile(
    r"^(?:x-api-key|api[_-]?key|apikey|access[_-]?token|auth[_-]?token|refresh[_-]?token|bearer[_-]?token|client[_-]?secret|secret(?:[_-]?key)?|private[_-]?key|password|passwd|authorization)$",
    re.IGNORECASE,
)


def is_sensitive_key(name: str) -> bool:
    """Return True if a dict/JSON/query field name represents a credential."""
    return bool(name and _SENSITIVE_KEY.match(name))


def _strip_url_userinfo(text: str) -> str:
    if "://" not in text or "@" not in text:
        return text

    def _replace(match: re.Match[str]) -> str:
        scheme, userinfo = match.group(1), match.group(2)
        if ":" in userinfo:
            user, _ = userinfo.split(":", 1)
            return f"{scheme}{user}:[REDACTED]@"
        return f"{scheme}[REDACTED]@"

    return _EMBEDDED_URL_USERINFO.sub(_replace, text)


def redact_secrets(text: str) -> str:
    """Return text with sensitive credential values replaced by [REDACTED]."""
    if not text or not _QUICK_CHECK.search(text):
        return text
    out = _strip_url_userinfo(text)
    for pattern, replacement in _PATTERNS:
        out = pattern.sub(replacement, out)
    return out


def redact_url(raw_url: str) -> str:
    """Return URL with sensitive query parameters and userinfo credentials redacted."""
    if not raw_url:
        return raw_url
    try:
        parts = urlsplit(raw_url)
    except ValueError:
        return redact_secrets(raw_url)
    if not parts.scheme or not parts.netloc:
        return redact_secrets(raw_url)

    netloc = parts.netloc
    if "@" in netloc:
        userinfo, hostpart = netloc.rsplit("@", 1)
        if ":" in userinfo:
            user, _ = userinfo.split(":", 1)
            netloc = f"{user}:[REDACTED]@{hostpart}"
        else:
            netloc = f"[REDACTED]@{hostpart}"

    query = parts.query
    if query:
        pairs = parse_qsl(query, keep_blank_values=True)
        if any(is_sensitive_key(k) for k, _ in pairs):
            redacted_pairs = [
                (k, "[REDACTED]" if is_sensitive_key(k) else v)
                for k, v in pairs
            ]
            query = urlencode(redacted_pairs, doseq=True, safe="[]")

    rebuilt = urlunsplit((parts.scheme, netloc, parts.path, query, parts.fragment))
    return redact_secrets(rebuilt)
