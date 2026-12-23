"""Redaction helpers for logs, tracebacks, and persisted failure artifacts.

Zero-external-dependency module so lightweight CLI and recovery scripts can
strip API keys, bearer tokens, and email addresses before writing to disk or
logging without pulling in heavy SDK imports.
"""

from __future__ import annotations

import os
import re
from urllib.parse import quote, quote_plus

REDACTED = "<redacted>"
REDACTED_EMAIL = "<redacted-email>"

_QUERY_SECRET_RE = re.compile(
    r"([?&])(api[_-]?key|apikey|key|token|access[_-]?token|auth[_-]?token|"
    r"auth|secret|password|passwd|email|insttoken|x-api-key|subscription[_-]?key|sig)"
    r"=([^&\s'\"\]\)},;<>]+)",
    re.IGNORECASE,
)

_AUTH_HEADER_RE = re.compile(
    r"(authorization\s*[:=]\s*(?:bearer|basic|token)\s+)([^\s'\"`,;}\])<>]+)",
    re.IGNORECASE,
)

_BEARER_TOKEN_RE = re.compile(
    r"\b(bearer\s+)([A-Za-z0-9._~+/=-]{8,})",
    re.IGNORECASE,
)

_KV_SECRET_RE = re.compile(
    r"((?:['\"]?(?:api[_-]?key|apikey|x-api-key|ocp-apim-subscription-key|"
    r"x-els-apikey|x-els-insttoken|access[_-]?token|auth[_-]?token|"
    r"refresh[_-]?token|client[_-]?secret|ncbi_api_key|azure_ai_api_key|"
    r"openai_api_key|anthropic_api_key|elsevier_api_key|elsevier_insttoken|"
    r"wiley_api_key|springer_api_key|gvf_review_gold_token)['\"]?)"
    r"\s*[:=]\s*['\"]?)([^\s'\"`,;}\])&<>]+)",
    re.IGNORECASE,
)

_KEY_PREFIX_RE = re.compile(
    r"\b(?:sk-(?:ant-|proj-)?[A-Za-z0-9_-]{16,}|AIza[0-9A-Za-z_-]{20,})\b"
)

_EMAIL_RE = re.compile(r"\b[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[A-Za-z]{2,}\b")
_ENCODED_EMAIL_RE = re.compile(
    r"\b[A-Za-z0-9._+-]+%40[A-Za-z0-9.-]+\.[A-Za-z]{2,}\b",
    re.IGNORECASE,
)

_SENSITIVE_ENV_TOKENS = (
    "_KEY",
    "_TOKEN",
    "_SECRET",
    "_PASSWORD",
    "_PASSWD",
    "APIKEY",
    "INSTTOKEN",
    "CREDENTIAL",
)


def _active_env_secrets() -> list[tuple[str, str]]:
    """Return ``(literal_value, replacement)`` pairs for populated secret env vars."""
    pairs: list[tuple[str, str]] = []
    seen: set[str] = set()
    for name, raw_value in os.environ.items():
        if not raw_value:
            continue
        upper = name.upper()
        is_email = upper.endswith("_EMAIL") or upper == "EMAIL"
        is_secret = any(tok in upper for tok in _SENSITIVE_ENV_TOKENS)
        if not (is_email or is_secret):
            continue
        value = raw_value.strip()
        if len(value) < 6:
            continue
        replacement = REDACTED_EMAIL if is_email else REDACTED
        candidates = [value]
        q_raw = quote(value, safe="")
        q_plus = quote_plus(value)
        if q_raw != value:
            candidates.append(q_raw)
        if q_plus != value and q_plus != q_raw:
            candidates.append(q_plus)
        for cand in candidates:
            if cand and cand not in seen:
                seen.add(cand)
                pairs.append((cand, replacement))
    pairs.sort(key=lambda item: len(item[0]), reverse=True)
    return pairs


def redact_sensitive_text(text: str | None) -> str:
    """Strip API keys, tokens, credentials, and email addresses from *text*."""
    if not text:
        return ""
    out = str(text)
    for literal, replacement in _active_env_secrets():
        if literal in out:
            out = out.replace(literal, replacement)
    out = _QUERY_SECRET_RE.sub(rf"\1\2={REDACTED}", out)
    out = _AUTH_HEADER_RE.sub(rf"\1{REDACTED}", out)
    out = _BEARER_TOKEN_RE.sub(rf"\1{REDACTED}", out)
    out = _KV_SECRET_RE.sub(rf"\1{REDACTED}", out)
    out = _KEY_PREFIX_RE.sub(REDACTED, out)
    out = _EMAIL_RE.sub(REDACTED_EMAIL, out)
    out = _ENCODED_EMAIL_RE.sub(REDACTED_EMAIL, out)
    return out


def redact_exception(exc: BaseException) -> str:
    """Format an exception with sensitive values stripped, never empty."""
    detail = redact_sensitive_text(str(exc)).strip()
    name = type(exc).__name__
    return f"{name}: {detail}" if detail else name
