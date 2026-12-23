"""Offline synthetic regression tests for oversized-image preparation and
bounded transient-error retries across figure and pedigree vision readers.

All images, genes, PMIDs, keys, emails, and responses are invented.
"""

from __future__ import annotations

import base64
import io
import json
import random
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import pytest
import requests
from PIL import Image

import harvesting.figure_text_extractor as fte
import harvesting.figure_variant_reader as fvr
import pipeline.pedigree_extractor as pe
import utils.vision_image as vi
from utils.llm_trace import (
    TRACE_MANIFEST_NAME,
    configure_llm_tracing,
    reset_llm_tracing,
)

_SYNTH_KEY = "SYNTHVISIONKEY0123456789"
_SYNTH_EMAIL = "synth.vision@example.invalid"


@pytest.fixture(autouse=True)
def _reset_traces():
    reset_llm_tracing()
    yield
    reset_llm_tracing()


@pytest.fixture()
def _azure_env(monkeypatch):
    monkeypatch.setenv("AZURE_AI_API_BASE", "https://synth.example.invalid")
    monkeypatch.setenv("AZURE_AI_API_KEY", _SYNTH_KEY)


def _write_solid_image(path: Path, size: tuple[int, int], *, fmt: str = "PNG") -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    img = Image.new("RGB", size, color=(240, 244, 250))
    img.save(path, format=fmt)
    return path


def _decode_data_url(data_url: str) -> tuple[str, bytes, Image.Image]:
    header, b64 = data_url.split(",", 1)
    mime = header[len("data:") :].split(";")[0]
    raw = base64.b64decode(b64)
    return mime, raw, Image.open(io.BytesIO(raw))


def _http_resp(status_code: int, payload: dict | str, *, headers: dict | None = None):
    class _R:
        def __init__(self):
            self.status_code = status_code
            self._payload = payload
            self.headers = headers or {}
            self.text = (
                json.dumps(payload) if isinstance(payload, dict) else str(payload)
            )

        def json(self):
            if isinstance(self._payload, dict):
                return self._payload
            raise json.JSONDecodeError("bad", self.text, 0)

    return _R()


def _responses_envelope(text: str) -> dict:
    return {
        "id": "resp_synth_ok",
        "status": "completed",
        "output": [
            {
                "type": "message",
                "content": [{"type": "output_text", "text": text}],
            }
        ],
        "usage": {"input_tokens": 100, "output_tokens": 20, "total_tokens": 120},
    }


def _trace_events(trace_root: Path, event_type: str) -> list[dict]:
    out = []
    for path in sorted(trace_root.rglob("*.json")):
        if path.name == TRACE_MANIFEST_NAME:
            continue
        rec = json.loads(path.read_text(encoding="utf-8"))
        ev = rec.get("event") or {}
        if ev.get("type") == event_type:
            out.append(ev["data"])
    return out


# ---------------------------------------------------------------------------
# 1. Oversized image preparation, format conversion, and safety guards
# ---------------------------------------------------------------------------


def test_oversized_50k_patch_plate_is_downscaled_below_provider_patch_cap(
    tmp_path: Path,
):
    """4096x3140 (~50,432 16x16 patches, matching >50,224 observed failure) scales <= 24,000."""
    big = _write_solid_image(tmp_path / "giant_plate.png", (4096, 3140))

    prep = vi.prepare_vision_image(big)

    assert prep.resized is True
    assert prep.original_size == (4096, 3140)
    assert prep.estimated_patches_before == 50_432
    assert prep.estimated_patches_after is not None
    assert prep.estimated_patches_after <= vi.DEFAULT_MAX_VISION_PATCHES
    assert prep.estimated_patches_after < 30_000
    assert prep.final_size is not None
    # Aspect ratio preserved closely.
    orig_ratio = 4096 / 3140
    final_ratio = prep.final_size[0] / prep.final_size[1]
    assert abs(orig_ratio - final_ratio) / orig_ratio < 0.02

    mime, _raw, decoded = _decode_data_url(prep.data_url)
    assert mime == "image/png"
    assert decoded.size == prep.final_size
    decoded.close()


def test_extreme_aspect_strip_is_bounded_by_max_edge(tmp_path: Path):
    strip = _write_solid_image(tmp_path / "wide_strip.png", (6000, 200))

    prep = vi.prepare_vision_image(strip)

    assert prep.resized is True
    assert prep.final_size is not None
    assert max(prep.final_size) <= vi.DEFAULT_MAX_VISION_EDGE_PX
    assert prep.final_size[0] == 4096
    assert 130 <= prep.final_size[1] <= 145


def test_byte_budget_overflow_falls_back_to_jpeg_and_shrinks_within_cap(tmp_path: Path):
    """High-entropy image exceeding max_bytes switches to JPEG and fits under max_bytes."""
    rng = random.Random(42)
    img = Image.new("RGBA", (420, 420))
    # High-entropy pixel noise produces a large lossless PNG (~500 KB).
    img.frombytes(bytes(rng.getrandbits(8) for _ in range(420 * 420 * 4)))
    noisy = tmp_path / "noisy_rgba.png"
    img.save(noisy, format="PNG")
    assert noisy.stat().st_size > 100_000

    prep = vi.prepare_vision_image(noisy, max_bytes=35_000)

    assert prep.final_bytes <= 35_000
    assert prep.mime_type == "image/jpeg"
    assert prep.converted is True
    mime, raw, decoded = _decode_data_url(prep.data_url)
    assert mime == "image/jpeg"
    assert len(raw) == prep.final_bytes
    assert decoded.mode == "RGB"
    decoded.close()


@pytest.mark.parametrize("ext,fmt", [(".tiff", "TIFF"), (".bmp", "BMP")])
def test_non_web_formats_convert_to_png_for_vision_apis(
    tmp_path: Path, ext: str, fmt: str
):
    img_path = _write_solid_image(tmp_path / f"plate{ext}", (320, 240), fmt=fmt)

    prep = vi.prepare_vision_image(img_path)

    assert prep.converted is True
    assert prep.resized is False
    assert prep.mime_type == "image/png"
    assert prep.final_size == (320, 240)
    mime, _raw, decoded = _decode_data_url(prep.data_url)
    assert mime == "image/png"
    assert decoded.size == (320, 240)
    decoded.close()


def test_normal_image_and_mock_bytes_pass_through_and_bomb_fails_cleanly(
    tmp_path: Path, monkeypatch
):
    normal = _write_solid_image(tmp_path / "normal.png", (800, 600))
    raw_bytes = normal.read_bytes()
    prep = vi.prepare_vision_image(normal)
    assert prep.resized is False
    assert prep.converted is False
    assert (
        prep.data_url == f"data:image/png;base64,{base64.b64encode(raw_bytes).decode()}"
    )

    # Synthetic non-decodable stub bytes pass through safely.
    stub = tmp_path / "stub.png"
    stub.write_bytes(b"\x89PNG\r\n\x1a\nsynth-stub")
    stub_prep = vi.prepare_vision_image(stub)
    assert stub_prep.resized is False
    assert stub_prep.original_size is None
    assert stub_prep.mime_type == "image/png"

    # DecompressionBombError turns into a clean ValueError -> FigureReadResult.error.
    def raise_bomb(*a, **kw):
        raise Image.DecompressionBombError("Image size exceeds limit")

    monkeypatch.setattr(vi.Image, "open", raise_bomb)
    with pytest.raises(ValueError, match="safe pixel decompression limit"):
        vi.prepare_vision_image(normal)

    res = fvr._read_one(normal, "SYNTH1", "anthropic/claude-fixture", pmid="90000101")
    assert res.ok is False
    assert res.error and "safe pixel decompression limit" in res.error


# ---------------------------------------------------------------------------
# 2. End-to-end oversized image scaling across all three vision readers
# ---------------------------------------------------------------------------


def test_all_three_vision_readers_send_bounded_data_url_for_oversized_image(
    tmp_path: Path, monkeypatch, _azure_env
):
    trace_root = configure_llm_tracing(tmp_path / "traces", run_id="oversized-e2e")
    big = _write_solid_image(tmp_path / "big_fig.png", (4096, 3140))

    seen_urls: list[str] = []

    def fake_post_figure(url, headers, json, timeout):
        seen_urls.append(json["input"][0]["content"][1]["image_url"])
        return _http_resp(
            200, _responses_envelope('{"variants": [{"protein": "p.Arg34His"}]}')
        )

    monkeypatch.setattr(
        fte, "get_settings", lambda: SimpleNamespace(vision_reasoning_effort="low")
    )
    with patch.object(fte.requests, "post", side_effect=fake_post_figure):
        # 1) figure_variant_reader
        report = fvr.read_images(
            [big], "SYNTH1", pmid="90000101", model="azure_ai/gpt-5.6-sol"
        )
        assert report.per_figure[0].ok is True
        # 2) figure_text_extractor
        md = fte.extract_images_to_markdown(
            [big], model="azure_ai/gpt-5.6-sol", gene="SYNTH1", pmid="90000101"
        )
        assert "p.Arg34His" in md

    # 3) pedigree_extractor
    def fake_post_pedigree(url, headers, json, timeout):
        seen_urls.append(json["input"][0]["content"][1]["image_url"])
        return _http_resp(
            200,
            _responses_envelope(
                '{"legend": {"source": "none", "text": "", "entries": []}, "pedigrees": []}'
            ),
        )

    ext = pe.PedigreeExtractor.__new__(pe.PedigreeExtractor)
    ext.model = "azure_ai/gpt-5.6-sol"
    ext.gene = "SYNTH1"
    ext.pmid = "90000101"
    ext._last_vision_status = None
    ext._last_vision_error = None
    ext.last_failure = None
    ext.last_failure_detail = None

    with patch.object(pe.requests, "post", side_effect=fake_post_pedigree):
        ped = ext.extract_pedigree(big, caption="Pedigree")
        assert ped is not None

    assert len(seen_urls) == 3
    for data_url in seen_urls:
        _mime, _raw, decoded = _decode_data_url(data_url)
        assert (
            vi.estimate_vision_patches(*decoded.size) <= vi.DEFAULT_MAX_VISION_PATCHES
        )
        decoded.close()

    prepared_events = _trace_events(trace_root, "vision_image_prepared")
    assert len(prepared_events) == 3
    assert all(ev["resized"] is True for ev in prepared_events)


# ---------------------------------------------------------------------------
# 3. Bounded transient-error retry (recovery, exhaustion, fail-fast, redaction)
# ---------------------------------------------------------------------------


def test_figure_responses_api_retries_transient_timeout_and_429_with_retry_after_and_recovers(
    tmp_path: Path, monkeypatch, _azure_env
):
    trace_root = configure_llm_tracing(tmp_path / "traces", run_id="fig-retry-ok")
    monkeypatch.setattr(
        fte, "get_settings", lambda: SimpleNamespace(vision_reasoning_effort="low")
    )
    sleeps: list[float] = []
    monkeypatch.setattr(vi.time, "sleep", lambda s: sleeps.append(s))

    attempts = {"n": 0}

    def fake_post(url, headers, json, timeout):
        attempts["n"] += 1
        if attempts["n"] == 1:
            raise requests.exceptions.ReadTimeout(
                f"timed out url?api_key={_SYNTH_KEY}&email={_SYNTH_EMAIL}"
            )
        if attempts["n"] == 2:
            return _http_resp(
                429,
                f"rate limited api_key={_SYNTH_KEY}",
                headers={"Retry-After": "1.25"},
            )
        return _http_resp(
            200, _responses_envelope('{"variants": [{"protein": "p.Gly50Val"}]}')
        )

    img = _write_solid_image(tmp_path / "fig1.png", (64, 64))
    with patch.object(fte.requests, "post", side_effect=fake_post):
        report = fvr.read_images(
            [img], "SYNTH1", pmid="90000101", model="azure_ai/gpt-5.6-sol"
        )

    assert attempts["n"] == 3
    assert sleeps == [vi.DEFAULT_VISION_RETRY_BASE_SECONDS, 1.25]
    assert report.per_figure[0].ok is True
    assert [v["protein"] for v in report.distinct_variants] == ["p.Gly50Val"]

    retry_events = _trace_events(trace_root, "vision_transient_retry")
    assert len(retry_events) == 2
    assert retry_events[0]["attempt"] == 1
    assert retry_events[1]["status_code"] == 429
    # Credentials must never leak into retry trace events.
    blob = json.dumps(retry_events)
    assert _SYNTH_KEY not in blob
    assert _SYNTH_EMAIL not in blob

    (dec,) = _trace_events(trace_root, "figure_variant_read_decision")
    assert dec["decision_source"] == "variants_read"
    assert dec["accepted_response_trace_id"] is not None
    assert len(dec["failed_trace_ids"]) == 2


def test_pedigree_responses_api_retries_503_and_recovers_with_linked_traces(
    tmp_path: Path, monkeypatch, _azure_env
):
    trace_root = configure_llm_tracing(tmp_path / "traces", run_id="ped-retry-ok")
    sleeps: list[float] = []
    monkeypatch.setattr(vi.time, "sleep", lambda s: sleeps.append(s))

    attempts = {"n": 0}

    def fake_post(url, headers, json, timeout):
        attempts["n"] += 1
        if attempts["n"] == 1:
            return _http_resp(503, "service temporarily unavailable")
        return _http_resp(
            200,
            _responses_envelope(
                '{"legend": {"source": "none", "text": "", "entries": []}, "pedigrees": []}'
            ),
        )

    ext = pe.PedigreeExtractor.__new__(pe.PedigreeExtractor)
    ext.model = "azure_ai/gpt-5.6-sol"
    ext.gene = "SYNTH1"
    ext.pmid = "90000101"
    ext._last_vision_status = None
    ext._last_vision_error = None
    ext.last_failure = None
    ext.last_failure_detail = None

    img = _write_solid_image(tmp_path / "ped1.png", (64, 64))
    with patch.object(pe.requests, "post", side_effect=fake_post):
        result = ext.extract_pedigree(img, caption="Pedigree")

    assert result is not None
    assert attempts["n"] == 2
    assert sleeps == [vi.DEFAULT_VISION_RETRY_BASE_SECONDS]
    (dec,) = _trace_events(trace_root, "pedigree_extraction_decision")
    assert dec["decision_source"] == "model_extraction"
    assert dec["accepted_response_trace_id"] is not None
    assert len(dec["failed_trace_ids"]) == 1


@pytest.mark.parametrize("status_code", [400, 401, 403, 404, 422])
def test_non_retryable_4xx_fails_fast_on_attempt_1_with_zero_sleeps(
    tmp_path: Path, monkeypatch, _azure_env, status_code: int
):
    sleeps: list[float] = []
    monkeypatch.setattr(vi.time, "sleep", lambda s: sleeps.append(s))
    monkeypatch.setattr(
        fte, "get_settings", lambda: SimpleNamespace(vision_reasoning_effort="low")
    )

    fig_calls = {"n": 0}

    def fake_fig_post(url, headers, json, timeout):
        fig_calls["n"] += 1
        return _http_resp(status_code, f"non-retryable client error {status_code}")

    img = _write_solid_image(tmp_path / "fig.png", (64, 64))
    with patch.object(fte.requests, "post", side_effect=fake_fig_post):
        report = fvr.read_images(
            [img], "SYNTH1", pmid="90000101", model="azure_ai/gpt-5.6-sol"
        )
    assert fig_calls["n"] == 1
    assert sleeps == []
    assert report.per_figure[0].ok is False
    assert str(status_code) in (report.per_figure[0].error or "")

    ped_calls = {"n": 0}

    def fake_ped_post(url, headers, json, timeout):
        ped_calls["n"] += 1
        return _http_resp(status_code, f"non-retryable pedigree error {status_code}")

    with patch.object(pe.requests, "post", side_effect=fake_ped_post):
        status_out: dict[str, str | None] = {}
        out = pe._call_azure_responses_api_vision(
            deployment="gpt-5.6-sol",
            prompt="?",
            image_data_url="data:image/png;base64,AAAA",
            max_output_tokens=1024,
            status_out=status_out,
        )
    assert out is None
    assert ped_calls["n"] == 1
    assert sleeps == []
    assert status_out["status"] == "call_failed"


def test_retry_attempts_and_retry_after_are_strictly_bounded(
    tmp_path: Path, monkeypatch, _azure_env
):
    sleeps: list[float] = []
    monkeypatch.setattr(vi.time, "sleep", lambda s: sleeps.append(s))
    # Even an absurdly large env setting must clamp strictly to MAX_VISION_MAX_ATTEMPTS (5).
    monkeypatch.setenv("GVF_VISION_MAX_ATTEMPTS", "999")
    assert vi.vision_max_attempts() == vi.MAX_VISION_MAX_ATTEMPTS

    # Huge Retry-After must clamp strictly to DEFAULT_VISION_RETRY_MAX_DELAY_SECONDS.
    assert (
        vi.vision_retry_delay(1, retry_after="9999")
        == vi.DEFAULT_VISION_RETRY_MAX_DELAY_SECONDS
    )

    # Persistent timeout exhausts after exact bounded attempts (clamped to 2 here).
    monkeypatch.setenv("GVF_VISION_MAX_ATTEMPTS", "2")
    calls = {"n": 0}

    def always_timeout(url, headers, json, timeout):
        calls["n"] += 1
        raise requests.exceptions.ConnectionError("transient reset")

    with patch.object(pe.requests, "post", side_effect=always_timeout):
        status_out: dict[str, str | None] = {}
        out = pe._call_azure_responses_api_vision(
            deployment="gpt-5.6-sol",
            prompt="?",
            image_data_url="data:image/png;base64,AAAA",
            max_output_tokens=1024,
            status_out=status_out,
        )

    assert out is None
    assert calls["n"] == 2
    assert sleeps == [vi.DEFAULT_VISION_RETRY_BASE_SECONDS]
    assert status_out["status"] == "call_failed"
    assert "ConnectionError" in (status_out["error"] or "")

    # Lower bound clamps <= 0 to 1 attempt (no retry).
    monkeypatch.setenv("GVF_VISION_MAX_ATTEMPTS", "0")
    assert vi.vision_max_attempts() == 1
