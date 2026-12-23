"""Oversized-image preparation and bounded transient-error retry for vision calls.

Addresses two operational failure modes observed in figure and pedigree vision
reads:
  1. Oversized journal plates exceeding provider vision patch limits (e.g.
     50,224 patches against a 30,000-patch ceiling) or unsupported raw formats
     (TIFF/BMP) / excessive byte payloads. Normal web-safe figures within bounds
     pass through byte-for-byte unchanged.
  2. Transient transport and provider errors (timeouts, connection resets,
     HTTP 408/429/5xx) on direct Responses API HTTP calls, with strictly
     bounded attempts, capped backoff, fail-fast on non-retryable 4xx errors,
     per-attempt LLM trace accounting, and credential redaction.
"""

from __future__ import annotations

import base64
import io
import logging
import math
import os
import time
from dataclasses import dataclass
from datetime import datetime, timezone
from email.utils import parsedate_to_datetime
from pathlib import Path
from typing import Any, Callable, Optional, TypeVar

import requests
from PIL import Image, ImageOps, UnidentifiedImageError

from utils.llm_trace import (
    OUTCOME_ERROR,
    last_llm_trace,
    note_llm_attempt,
    note_llm_outcome,
    record_trace_event,
)
from utils.redact import redact_exception

logger = logging.getLogger(__name__)

T = TypeVar("T")

# Conservative 16x16 patch grid keeps prepared images safely below the 30,000
# patch provider ceiling (20% headroom -> ~6.14M pixels, e.g. ~2480x2480 or
# ~3200x1920) while keeping mutation labels and pedigree symbols legible.
PATCH_SIZE_PX = 16
DEFAULT_MAX_VISION_PATCHES = 24_000
DEFAULT_MAX_VISION_EDGE_PX = 4096
DEFAULT_MAX_VISION_BYTES = 8 * 1024 * 1024  # 8 MiB raw -> ~10.7 MiB base64

_EXT_TO_MIME = {
    ".jpg": "image/jpeg",
    ".jpeg": "image/jpeg",
    ".png": "image/png",
    ".gif": "image/gif",
    ".webp": "image/webp",
    ".tiff": "image/tiff",
    ".tif": "image/tiff",
    ".bmp": "image/bmp",
}
_WEB_SAFE_VISION_MIMES = frozenset(
    {"image/png", "image/jpeg", "image/gif", "image/webp"}
)

VISION_TRANSIENT_HTTP_STATUSES = frozenset({408, 429, 500, 502, 503, 504})
DEFAULT_VISION_MAX_ATTEMPTS = 3
MIN_VISION_MAX_ATTEMPTS = 1
MAX_VISION_MAX_ATTEMPTS = 5
DEFAULT_VISION_RETRY_BASE_SECONDS = 0.5
DEFAULT_VISION_RETRY_MAX_DELAY_SECONDS = 15.0


@dataclass(frozen=True)
class PreparedVisionImage:
    """Result of preparing an on-disk image for a vision API request."""

    data_url: str
    mime_type: str
    original_size: Optional[tuple[int, int]]
    final_size: Optional[tuple[int, int]]
    original_bytes: int
    final_bytes: int
    estimated_patches_before: Optional[int]
    estimated_patches_after: Optional[int]
    resized: bool = False
    converted: bool = False


def estimate_vision_patches(
    width: int, height: int, patch_size: int = PATCH_SIZE_PX
) -> int:
    """Return conservative patch count ``ceil(w / p) * ceil(h / p)``."""
    if width <= 0 or height <= 0 or patch_size <= 0:
        raise ValueError("width, height, and patch_size must be positive")
    return math.ceil(width / patch_size) * math.ceil(height / patch_size)


def compute_bounded_dimensions(
    width: int,
    height: int,
    *,
    max_patches: int = DEFAULT_MAX_VISION_PATCHES,
    max_edge: int = DEFAULT_MAX_VISION_EDGE_PX,
    patch_size: int = PATCH_SIZE_PX,
) -> tuple[int, int]:
    """Scale ``(width, height)`` preserving aspect ratio to satisfy edge and patch caps."""
    if width <= 0 or height <= 0:
        raise ValueError("width and height must be positive")
    w, h = int(width), int(height)

    if max(w, h) > max_edge:
        edge_scale = max_edge / max(w, h)
        w = max(1, int(round(w * edge_scale)))
        h = max(1, int(round(h * edge_scale)))

    patches = estimate_vision_patches(w, h, patch_size)
    if patches > max_patches:
        patch_scale = math.sqrt(max_patches / patches)
        w = max(1, int(math.floor(w * patch_scale)))
        h = max(1, int(math.floor(h * patch_scale)))
        while estimate_vision_patches(w, h, patch_size) > max_patches and max(w, h) > 1:
            w = max(1, int(math.floor(w * 0.98)))
            h = max(1, int(math.floor(h * 0.98)))

    return w, h


def _to_rgb_white_bg(img: Image.Image) -> Image.Image:
    """Flatten alpha/palette/exotic modes onto a white RGB canvas for JPEG encoding."""
    if img.mode == "RGB":
        return img
    if img.mode in ("RGBA", "LA") or (img.mode == "P" and "transparency" in img.info):
        rgba = img.convert("RGBA")
        bg = Image.new("RGB", rgba.size, (255, 255, 255))
        bg.paste(rgba, mask=rgba.getchannel("A"))
        return bg
    return img.convert("RGB")


def _encode_png(img: Image.Image) -> bytes:
    """Encode an image as PNG, normalizing exotic pixel modes (e.g. CMYK, 16-bit)."""
    out = img
    if out.mode not in ("RGB", "RGBA", "L", "LA", "P", "1"):
        out = out.convert("RGBA" if "A" in out.mode else "RGB")
    buf = io.BytesIO()
    out.save(buf, format="PNG", optimize=True)
    return buf.getvalue()


def _encode_jpeg(img: Image.Image, *, quality: int = 90) -> bytes:
    rgb = _to_rgb_white_bg(img)
    buf = io.BytesIO()
    rgb.save(buf, format="JPEG", quality=quality, optimize=True)
    return buf.getvalue()


def prepare_vision_image(
    image_path: Path,
    *,
    max_patches: int = DEFAULT_MAX_VISION_PATCHES,
    max_edge: int = DEFAULT_MAX_VISION_EDGE_PX,
    max_bytes: int = DEFAULT_MAX_VISION_BYTES,
    patch_size: int = PATCH_SIZE_PX,
) -> PreparedVisionImage:
    """Prepare *image_path* for vision APIs, downscaling/converting only when needed.

    Images already in a web-safe format (PNG/JPEG/GIF/WEBP) and within patch,
    edge, and byte limits are returned untouched byte-for-byte. Non-decodable
    bytes (e.g. synthetic test stubs) also pass through with extension MIME.
    Decompression bombs raise ``ValueError`` cleanly.
    """
    raw_bytes = image_path.read_bytes()
    ext_mime = _EXT_TO_MIME.get(image_path.suffix.lower(), "image/png")

    try:
        opened = Image.open(io.BytesIO(raw_bytes))
        orig_w, orig_h = opened.size
    except Image.DecompressionBombError as exc:
        raise ValueError(
            f"Image {image_path.name} exceeds safe pixel decompression limit"
        ) from exc
    except (UnidentifiedImageError, OSError):
        b64 = base64.b64encode(raw_bytes).decode()
        return PreparedVisionImage(
            data_url=f"data:{ext_mime};base64,{b64}",
            mime_type=ext_mime,
            original_size=None,
            final_size=None,
            original_bytes=len(raw_bytes),
            final_bytes=len(raw_bytes),
            estimated_patches_before=None,
            estimated_patches_after=None,
            resized=False,
            converted=False,
        )

    orig_patches = estimate_vision_patches(orig_w, orig_h, patch_size)
    needs_resize = orig_patches > max_patches or max(orig_w, orig_h) > max_edge
    needs_convert = ext_mime not in _WEB_SAFE_VISION_MIMES
    needs_byte_shrink = len(raw_bytes) > max_bytes

    if not (needs_resize or needs_convert or needs_byte_shrink):
        opened.close()
        b64 = base64.b64encode(raw_bytes).decode()
        return PreparedVisionImage(
            data_url=f"data:{ext_mime};base64,{b64}",
            mime_type=ext_mime,
            original_size=(orig_w, orig_h),
            final_size=(orig_w, orig_h),
            original_bytes=len(raw_bytes),
            final_bytes=len(raw_bytes),
            estimated_patches_before=orig_patches,
            estimated_patches_after=orig_patches,
            resized=False,
            converted=False,
        )

    try:
        try:
            img = ImageOps.exif_transpose(opened)
        except Exception:
            img = opened
        img.load()
        cur_w, cur_h = img.size
        target_w, target_h = compute_bounded_dimensions(
            cur_w,
            cur_h,
            max_patches=max_patches,
            max_edge=max_edge,
            patch_size=patch_size,
        )
        resized = (target_w, target_h) != (cur_w, cur_h)
        if resized:
            img = img.resize((target_w, target_h), Image.Resampling.LANCZOS)

        # Prefer lossless PNG first for crisp mutation labels and pedigree lines.
        out_mime = "image/png"
        out_bytes = _encode_png(img)

        if len(out_bytes) > max_bytes:
            out_mime = "image/jpeg"
            for quality in (90, 82, 72):
                out_bytes = _encode_jpeg(img, quality=quality)
                if len(out_bytes) <= max_bytes:
                    break

        step = 0
        while len(out_bytes) > max_bytes and max(img.size) > 256 and step < 6:
            step += 1
            next_w = max(1, int(img.size[0] * 0.85))
            next_h = max(1, int(img.size[1] * 0.85))
            img = img.resize((next_w, next_h), Image.Resampling.LANCZOS)
            resized = True
            out_mime = "image/jpeg"
            out_bytes = _encode_jpeg(img, quality=82)

        final_w, final_h = img.size
        final_patches = estimate_vision_patches(final_w, final_h, patch_size)
    finally:
        opened.close()

    converted = out_mime != ext_mime
    logger.info(
        "Prepared vision image %s: %dx%d (~%d patches, %d bytes, %s) -> "
        "%dx%d (~%d patches, %d bytes, %s)",
        image_path.name,
        orig_w,
        orig_h,
        orig_patches,
        len(raw_bytes),
        ext_mime,
        final_w,
        final_h,
        final_patches,
        len(out_bytes),
        out_mime,
    )
    b64 = base64.b64encode(out_bytes).decode()
    return PreparedVisionImage(
        data_url=f"data:{out_mime};base64,{b64}",
        mime_type=out_mime,
        original_size=(orig_w, orig_h),
        final_size=(final_w, final_h),
        original_bytes=len(raw_bytes),
        final_bytes=len(out_bytes),
        estimated_patches_before=orig_patches,
        estimated_patches_after=final_patches,
        resized=resized,
        converted=converted,
    )


def image_to_data_url(
    image_path: Path,
    *,
    max_patches: int = DEFAULT_MAX_VISION_PATCHES,
    max_edge: int = DEFAULT_MAX_VISION_EDGE_PX,
    max_bytes: int = DEFAULT_MAX_VISION_BYTES,
    record_trace: bool = True,
) -> str:
    """Return a bounded base64 data URL for *image_path*, tracing any transform."""
    prepared = prepare_vision_image(
        image_path,
        max_patches=max_patches,
        max_edge=max_edge,
        max_bytes=max_bytes,
    )
    if record_trace and (prepared.resized or prepared.converted):
        record_trace_event(
            "vision_image_prepared",
            {
                "image": image_path.name,
                "original_size": list(prepared.original_size)
                if prepared.original_size
                else None,
                "final_size": list(prepared.final_size)
                if prepared.final_size
                else None,
                "estimated_patches_before": prepared.estimated_patches_before,
                "estimated_patches_after": prepared.estimated_patches_after,
                "original_bytes": prepared.original_bytes,
                "final_bytes": prepared.final_bytes,
                "mime_type": prepared.mime_type,
                "resized": prepared.resized,
                "converted": prepared.converted,
            },
        )
    return prepared.data_url


# ---------------------------------------------------------------------------
# Bounded transient-error retry for direct Responses API vision HTTP calls
# ---------------------------------------------------------------------------


class TransientVisionAPIError(RuntimeError):
    """Transient Responses API HTTP failure eligible for bounded retry."""

    def __init__(
        self,
        message: str,
        *,
        status_code: int,
        retry_after: Optional[str] = None,
    ) -> None:
        super().__init__(message)
        self.status_code = status_code
        self.retry_after = retry_after


def vision_max_attempts(max_attempts: Optional[int] = None) -> int:
    """Resolve bounded total vision attempts, hard-clamped to ``1..5``."""
    raw = max_attempts
    if raw is None:
        env_val = os.getenv("GVF_VISION_MAX_ATTEMPTS", "").strip()
        if env_val:
            try:
                raw = int(env_val)
            except ValueError:
                raw = DEFAULT_VISION_MAX_ATTEMPTS
        else:
            raw = DEFAULT_VISION_MAX_ATTEMPTS
    return max(MIN_VISION_MAX_ATTEMPTS, min(int(raw), MAX_VISION_MAX_ATTEMPTS))


def is_retryable_vision_http_status(status_code: int) -> bool:
    """Whether an HTTP status code from a vision endpoint is transiently retryable."""
    return int(status_code) in VISION_TRANSIENT_HTTP_STATUSES


def is_retryable_vision_exception(exc: BaseException) -> bool:
    """True only for bounded transient transport or 408/429/5xx vision errors."""
    if isinstance(exc, TransientVisionAPIError):
        return True
    if isinstance(
        exc,
        (
            requests.exceptions.Timeout,
            requests.exceptions.ConnectionError,
            requests.exceptions.ChunkedEncodingError,
        ),
    ):
        return True
    return False


def extract_retry_after_header(response: Any) -> Optional[str]:
    """Safely extract a scalar ``Retry-After`` header from a real or mock response."""
    headers = getattr(response, "headers", None)
    if headers is None or not hasattr(headers, "get"):
        return None
    raw = headers.get("Retry-After")
    if raw is None:
        raw = headers.get("retry-after")
    if isinstance(raw, (int, float)):
        return str(raw)
    if isinstance(raw, str) and raw.strip():
        return raw.strip()
    return None


def parse_retry_after_seconds(
    value: Optional[str],
    *,
    max_delay: float = DEFAULT_VISION_RETRY_MAX_DELAY_SECONDS,
) -> Optional[float]:
    """Parse ``Retry-After`` (seconds or HTTP-date), clamped to ``[0, max_delay]``."""
    if not value:
        return None
    text = str(value).strip()
    if not text:
        return None
    try:
        seconds = float(text)
    except ValueError:
        try:
            dt = parsedate_to_datetime(text)
        except (TypeError, ValueError):
            return None
        if dt is None:
            return None
        if dt.tzinfo is None:
            dt = dt.replace(tzinfo=timezone.utc)
        seconds = (dt - datetime.now(timezone.utc)).total_seconds()
    return max(0.0, min(seconds, max_delay))


def vision_retry_delay(
    attempt_index: int,
    *,
    retry_after: Optional[str] = None,
    base_seconds: float = DEFAULT_VISION_RETRY_BASE_SECONDS,
    max_delay: float = DEFAULT_VISION_RETRY_MAX_DELAY_SECONDS,
) -> float:
    """Compute bounded retry delay (attempt_index is 1-based failed attempt)."""
    parsed = parse_retry_after_seconds(retry_after, max_delay=max_delay)
    if parsed is not None:
        return parsed
    delay = base_seconds * (2 ** max(attempt_index - 1, 0))
    return max(0.0, min(delay, max_delay))


def run_bounded_vision_request(
    call_once: Callable[[], T],
    *,
    attempt_role: str,
    model: str,
    max_attempts: Optional[int] = None,
    base_seconds: float = DEFAULT_VISION_RETRY_BASE_SECONDS,
    max_delay: float = DEFAULT_VISION_RETRY_MAX_DELAY_SECONDS,
    sleep_fn: Optional[Callable[[float], None]] = None,
) -> T:
    """Run *call_once* with bounded retries on transient errors and trace accounting.

    Non-retryable errors (e.g. HTTP 400/401/403/404/422, invalid JSON) fail on
    attempt 1 without sleeping. Failed intermediate attempts are linked into the
    active LLM attempt ledger as ``OUTCOME_ERROR`` so every wire attempt remains
    auditable.
    """
    attempts = vision_max_attempts(max_attempts)
    sleeper = sleep_fn or time.sleep
    for attempt in range(1, attempts + 1):
        try:
            return call_once()
        except Exception as exc:
            if attempt >= attempts or not is_retryable_vision_exception(exc):
                raise
            retry_after = (
                exc.retry_after if isinstance(exc, TransientVisionAPIError) else None
            )
            status_code = (
                exc.status_code if isinstance(exc, TransientVisionAPIError) else None
            )
            delay = vision_retry_delay(
                attempt,
                retry_after=retry_after,
                base_seconds=base_seconds,
                max_delay=max_delay,
            )
            failed_trace_id = note_llm_attempt(last_llm_trace(), role=attempt_role)
            note_llm_outcome(failed_trace_id, OUTCOME_ERROR)
            safe_err = redact_exception(exc)
            record_trace_event(
                "vision_transient_retry",
                {
                    "attempt": attempt,
                    "max_attempts": attempts,
                    "delay_seconds": round(delay, 3),
                    "status_code": status_code,
                    "error": safe_err,
                    "model": model,
                    "role": attempt_role,
                },
            )
            logger.warning(
                "Vision Responses API transient error on attempt %d/%d (%s); "
                "retrying in %.2fs",
                attempt,
                attempts,
                safe_err,
                delay,
            )
            if delay > 0:
                sleeper(delay)
    raise AssertionError("unreachable")
