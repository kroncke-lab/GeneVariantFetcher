#!/usr/bin/env python3
"""Smoke-test configured Azure LLM deployments with LiteLLM.

This is intentionally live-network and opt-in. It makes tiny JSON calls through
the same LiteLLM `azure_ai/<deployment>` route used by GVF, and sends one blank
image to the vision model through the figure reader's own call. It exits
non-zero if any configured deployment is missing, empty, or emits non-JSON.
"""

from __future__ import annotations

import argparse
import base64
import io
import json
import sys
import time
from typing import Iterable

import litellm
from PIL import Image

from config.settings import get_settings
from harvesting.figure_variant_reader import (
    _call_chat_completions,
    _call_responses_api,
    _uses_responses_api,
)
from utils.llm_utils import litellm_completion


REASONING_HINTS = (
    "kimi",
    "grok-4",
    "gpt-5",
    "gpt-6-astra",
    "gpt5",
    "deepseek",
    "o1",
    "o3",
)


def _unique(items: Iterable[str]) -> list[str]:
    seen: set[str] = set()
    out: list[str] = []
    for item in items:
        value = (item or "").strip()
        if not value or value in seen:
            continue
        seen.add(value)
        out.append(value)
    return out


def _configured_models(include_final: bool) -> list[str]:
    settings = get_settings()
    models: list[str] = [
        settings.get_tier2_model(),
        settings.get_table_router_model(),
        *settings.get_tier3_models(),
        *settings.get_tier3_adjudicator_models(),
        *settings.get_early_debate_models(),
    ]
    if include_final:
        models.extend(settings.get_final_adjudicator_models())
        models.append(settings.get_final_arbiter_model())
        models.append(settings.get_paper_final_check_model())
    return _unique(model for model in models if model.startswith("azure_ai/"))


def _configured_vision_model() -> str | None:
    """The figure reader's model when it is an Azure deployment, else None."""
    model = (get_settings().get_vision_model() or "").strip()
    return model if model.startswith("azure_ai/") else None


def _blank_image_data_url() -> str:
    """A small white PNG as a data URL: enough to exercise image input."""
    buffer = io.BytesIO()
    Image.new("RGB", (64, 64), "white").save(buffer, format="PNG")
    return "data:image/png;base64," + base64.b64encode(buffer.getvalue()).decode()


def _json_problem(content: str) -> str:
    """Why ``content`` is not the expected ``{"ok": true}`` JSON, or ""."""
    text = content.strip()
    if text.startswith("```"):
        text = text.strip("`").strip()
        if text.lower().startswith("json"):
            text = text[4:]
    try:
        parsed = json.loads(text)
    except json.JSONDecodeError as exc:
        return f"non-JSON response: {exc}; content={content[:200]!r}"
    if not isinstance(parsed, dict) or parsed.get("ok") is not True:
        return f"JSON missing ok=true: {parsed!r}"
    return ""


def _max_tokens_for(model: str, requested: int) -> int:
    if any(hint in model.lower() for hint in REASONING_HINTS):
        return max(requested, 8192)
    return requested


def _smoke_one(
    model: str, timeout: int, max_tokens: int, attempts: int
) -> tuple[bool, str]:
    last_detail = ""
    for attempt in range(1, attempts + 1):
        start = time.time()
        try:
            # temperature=0 is dropped for gpt-5.6-* (only default 1 allowed).
            response = litellm_completion(
                model=model,
                messages=[
                    {"role": "system", "content": "Return strict JSON only."},
                    {
                        "role": "user",
                        "content": 'Return exactly {"ok": true, "answer": 7}.',
                    },
                ],
                temperature=0,
                max_tokens=_max_tokens_for(model, max_tokens),
                response_format={"type": "json_object"},
                timeout=timeout,
            )
        except Exception as exc:  # noqa: BLE001
            last_detail = f"{type(exc).__name__}: {str(exc)[:500]}"
            continue

        content = response.choices[0].message.content or ""
        finish_reason = getattr(response.choices[0], "finish_reason", None)
        elapsed = time.time() - start
        if not content.strip():
            last_detail = (
                f"empty content finish_reason={finish_reason} "
                f"elapsed={elapsed:.2f}s attempt={attempt}/{attempts}"
            )
            continue
        last_detail = _json_problem(content)
        if last_detail:
            continue
        suffix = f" after {attempt} attempts" if attempt > 1 else ""
        return True, f"finish_reason={finish_reason} elapsed={elapsed:.2f}s{suffix}"
    return False, last_detail


def _smoke_vision(model: str, attempts: int) -> tuple[bool, str]:
    """Send one blank image the way the figure reader sends a figure.

    The reader calls gpt-5-family deployments through the Azure Responses API
    and the others through chat completions, with its own token and timeout
    settings, so a deployment that answers the text probe can still fail here.
    """
    responses_path = _uses_responses_api(model)
    call = _call_responses_api if responses_path else _call_chat_completions
    route = "responses_api" if responses_path else "chat_completions"
    data_url = _blank_image_data_url()
    prompt = (
        'The image is blank. Reply with JSON only, exactly {"ok": true, "answer": 7}.'
    )
    last_detail = ""
    for attempt in range(1, attempts + 1):
        start = time.time()
        try:
            content = call(data_url, model, prompt)
        except Exception as exc:  # noqa: BLE001
            last_detail = f"{type(exc).__name__}: {str(exc)[:500]}"
            continue
        elapsed = time.time() - start
        if not content.strip():
            last_detail = (
                f"empty content route={route} elapsed={elapsed:.2f}s "
                f"attempt={attempt}/{attempts}"
            )
            continue
        last_detail = _json_problem(content)
        if last_detail:
            continue
        suffix = f" after {attempt} attempts" if attempt > 1 else ""
        return True, f"route={route} elapsed={elapsed:.2f}s{suffix}"
    return False, last_detail


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "models",
        nargs="*",
        help=(
            "Optional explicit azure_ai/<deployment> model strings. Defaults to "
            "the configured Azure routine/debate models, plus an image call to "
            "the vision model when it is an Azure deployment."
        ),
    )
    parser.add_argument("--timeout", type=int, default=90)
    parser.add_argument("--max-tokens", type=int, default=1024)
    parser.add_argument("--attempts", type=int, default=3)
    parser.add_argument(
        "--include-final",
        action="store_true",
        help=(
            "Also include Azure-configured final-review models, including the "
            "independent per-paper final check."
        ),
    )
    args = parser.parse_args(argv)

    litellm.drop_params = True
    models = _unique(args.models or _configured_models(args.include_final))
    vision_model = None if args.models else _configured_vision_model()
    if not models and not vision_model:
        print("No Azure models configured to smoke-test.", file=sys.stderr)
        return 2

    failures = 0
    for model in models:
        ok, detail = _smoke_one(
            model,
            timeout=args.timeout,
            max_tokens=args.max_tokens,
            attempts=args.attempts,
        )
        status = "OK" if ok else "FAIL"
        print(f"{status} {model}: {detail}", flush=True)
        failures += 0 if ok else 1
    if vision_model:
        ok, detail = _smoke_vision(vision_model, attempts=args.attempts)
        status = "OK" if ok else "FAIL"
        print(f"{status} {vision_model} (vision): {detail}", flush=True)
        failures += 0 if ok else 1
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
