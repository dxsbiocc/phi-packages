"""Secret redaction helpers isomorphic to mcp-servers/runtime/src/redact.ts.

Strips API keys, bearer/basic auth tokens, passwords, and secret query/JSON/env
values before writing diagnostics, stderr logs, or error payloads while leaving
benign biomedical fields (author, inchikey, keywords, next_page_token) intact.
"""
from __future__ import annotations

import re
from urllib.parse import parse_qsl, urlencode, urlsplit, urlunsplit

_QUICK_CHECK = re.compile(r"key|token|secret|pass|auth|bearer|basic|cred", re.IGNORECASE)

_PATTERNS: tuple[tuple[re.Pattern[str], str], ...] = (
    # 1. Query-string parameters: ?api_key=..., &access_token=..., &secret=...
    (
        re.compile(
            r"([?&](?:api[_-]?key|apikey|access[_-]?token|auth[_-]?token|refresh[_-]?token|secret(?:[_-]?key)?|password|passwd)=)([^&\s'\"`]+)",
            re.IGNORECASE,
        ),
        r"\1[REDACTED]",
    ),
    # 2. Auth header values: Bearer <token>, Basic <b64>
    (
        re.compile(r"\b(Bearer|Basic)\s+[A-Za-z0-9._\-+/=]{6,}", re.IGNORECASE),
        r"\1 [REDACTED]",
    ),
    # 3. Header / CLI flag values: x-api-key: ..., Authorization: ..., --api-key=...
    (
        re.compile(
            r"(\b(?:x-api-key|api-key|authorization|--(?:api[-_]?key|access[-_]?token|auth[-_]?token|secret|password))\s*[:=]\s*)(['\"]?)([^\s'\",;}\]]+)\2",
            re.IGNORECASE,
        ),
        r"\1\2[REDACTED]\2",
    ),
    # 4. Uppercase env-var assignments: NCBI_API_KEY=..., OPENAI_API_KEY=...
    (
        re.compile(
            r"\b([A-Z][A-Z0-9_]*(?:_API_KEY|_ACCESS_TOKEN|_AUTH_TOKEN|_SECRET|_PASSWORD|_PASSWD|_PRIVATE_KEY)|(?:API_KEY|ACCESS_TOKEN|AUTH_TOKEN|SECRET_KEY|PASSWORD|PASSWD))=('[^']*'|\"[^\"]*\"|[^\s,;]+)"
        ),
        r"\1=[REDACTED]",
    ),
    # 5. JSON string properties with exact sensitive key names
    (
        re.compile(
            r'("(?:x-api-key|api[_-]?key|apikey|access[_-]?token|auth[_-]?token|refresh[_-]?token|bearer[_-]?token|client[_-]?secret|secret(?:[_-]?key)?|private[_-]?key|password|passwd|authorization)"\s*:\s*")([^"]+)(")',
            re.IGNORECASE,
        ),
        r"\1[REDACTED]\3",
    ),
)

_SENSITIVE_QUERY_KEY = re.compile(
    r"^(?:api[_-]?key|apikey|access[_-]?token|auth[_-]?token|refresh[_-]?token|secret(?:[_-]?key)?|password|passwd)$",
    re.IGNORECASE,
)


def redact_secrets(text: str) -> str:
    """Return text with sensitive credential values replaced by [REDACTED]."""
    if not text or not _QUICK_CHECK.search(text):
        return text
    out = text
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
        redacted_pairs = [
            (k, "[REDACTED]" if _SENSITIVE_QUERY_KEY.match(k) else v)
            for k, v in pairs
        ]
        query = urlencode(redacted_pairs, doseq=True)

    rebuilt = urlunsplit((parts.scheme, netloc, parts.path, query, parts.fragment))
    return redact_secrets(rebuilt)
