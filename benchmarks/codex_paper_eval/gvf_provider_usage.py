"""Observe individual non-streaming model HTTP requests made by the GVF benchmark."""

from __future__ import annotations

import json
import threading
import uuid
from contextlib import contextmanager
from pathlib import Path
from urllib.parse import urlsplit
from unittest.mock import patch

from utils.llm_trace import current_trace_context, infer_trace_context, utc_now


def usage_record(body):
    """Retain provider counters verbatim alongside comparable token counts."""
    data = body if isinstance(body, dict) else {}
    usage = data.get("usage") or data.get("usageMetadata") or {}
    usage = usage if isinstance(usage, dict) else {}
    prompt = usage.get(
        "prompt_tokens", usage.get("input_tokens", usage.get("promptTokenCount"))
    )
    output = usage.get(
        "completion_tokens",
        usage.get("output_tokens", usage.get("candidatesTokenCount")),
    )
    details = (
        usage.get("prompt_tokens_details") or usage.get("input_tokens_details") or {}
    )
    details = details if isinstance(details, dict) else {}
    cached = details.get("cached_tokens", usage.get("cachedContentTokenCount"))
    uncached = None
    if "cache_read_input_tokens" in usage or "cache_creation_input_tokens" in usage:
        # Anthropic input_tokens excludes both separate cache categories.
        cached = usage.get("cache_read_input_tokens", 0)
        if isinstance(prompt, int) and isinstance(cached, int):
            uncached = prompt
            written = usage.get("cache_creation_input_tokens") or 0
            prompt = prompt + cached + written if isinstance(written, int) else None
    elif isinstance(prompt, int) and isinstance(cached, int):
        uncached = prompt - cached
    return {
        "served_model": data.get("model", data.get("modelVersion")),
        "response_id": data.get("id", data.get("responseId")),
        "usage": usage,
        "input_tokens": prompt,
        "cached_input_tokens": cached,
        "uncached_input_tokens": uncached,
        "output_tokens": output,
        "provider_reported_cost": {
            k: v
            for source in (data, usage)
            for k, v in source.items()
            if k
            in {
                "cost",
                "cost_details",
                "cost_in_usd_ticks",
                "total_cost",
                "billed_amount",
            }
        },
    }


def model_endpoint(url: str) -> bool:
    path = urlsplit(url).path.lower().rstrip("/")
    return path.endswith(
        ("/chat/completions", "/responses", "/messages", ":generatecontent")
    )


@contextmanager
def record_provider_usage(path: Path):
    """Capture SDK-internal retries individually and preserve a start on interruption."""
    import httpx
    import requests

    lock = threading.Lock()
    path.touch(exist_ok=False)

    def append(row):
        row["at"] = utc_now()
        with lock, path.open("a") as handle:
            print(json.dumps(row, separators=(",", ":")), file=handle)

    def observe(method, url, read_request, send):
        if method != "POST" or not model_endpoint(url):
            return send()
        try:
            payload = json.loads(read_request())
        except (ValueError, TypeError, httpx.RequestNotRead):
            payload = {}
        if not isinstance(payload, dict):
            payload = {}
        ctx = current_trace_context()
        if not ctx.get("pmid") or not ctx.get("gene"):
            for key, value in infer_trace_context(payload).items():
                ctx.setdefault(key, value)
        base = {
            "physical_request_id": uuid.uuid4().hex,
            "gene": ctx.get("gene"),
            "pmid": ctx.get("pmid"),
            "operation": ctx.get("operation"),
            "provider_host": urlsplit(url).hostname,
            "requested_model": payload.get("model"),
        }
        append({**base, "event": "sent"})
        try:
            response = send()
            if isinstance(response, httpx.Response):
                response.read()
            try:
                body = response.json()
            except (ValueError, UnicodeDecodeError):
                body = {}
            ids = {
                k: response.headers[k]
                for k in (
                    "x-request-id",
                    "apim-request-id",
                    "request-id",
                    "x-ms-request-id",
                )
                if k in response.headers
            }
            append(
                {
                    **base,
                    "event": "response",
                    "status": response.status_code,
                    "request_ids": ids,
                    **usage_record(body),
                }
            )
            return response
        except Exception as exc:
            append(
                {**base, "event": "transport_error", "error_class": type(exc).__name__}
            )
            raise

    httpx_send = httpx.Client._send_single_request
    requests_send = requests.adapters.HTTPAdapter.send

    def send_httpx(client, request):
        return observe(
            request.method,
            str(request.url),
            lambda: request.content,
            lambda: httpx_send(client, request),
        )

    def send_requests(adapter, request, **kwargs):
        return observe(
            request.method,
            request.url,
            lambda: request.body,
            lambda: requests_send(adapter, request, **kwargs),
        )

    with (
        patch.object(httpx.Client, "_send_single_request", send_httpx),
        patch.object(requests.adapters.HTTPAdapter, "send", send_requests),
    ):
        yield
