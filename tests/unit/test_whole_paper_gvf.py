import hashlib
import json

import pytest

from benchmarks.codex_paper_eval.whole_paper_gvf import load_packets, trusted_rows


def test_packet_source_and_pair_bound_before_extraction(tmp_path):
    packet = tmp_path / "paper.md"
    packet.write_bytes(b"article text\n")
    manifest = tmp_path / "manifest.json"
    paper = {
        "gene": "SCN5A",
        "pmid": "1000001",
        "source": str(packet),
        "source_sha256": hashlib.sha256(packet.read_bytes()).hexdigest(),
    }
    manifest.write_text(json.dumps({"papers": [paper]}))
    assert load_packets(manifest)["SCN5A"][0]["source"] == packet
    manifest.write_text(json.dumps({"papers": [paper, paper]}))
    with pytest.raises(ValueError, match="Duplicate"):
        load_packets(manifest)
    packet.write_text("another source")
    with pytest.raises(ValueError, match="hash mismatch"):
        load_packets(manifest)


def test_projection_refuses_unverified_vf_enrichment(tmp_path, monkeypatch):
    from cli import gvf_run
    from pipeline import count_repair, steps

    class Migrated:
        success = True
        stats = {"successful": 0, "failed": 0}

    monkeypatch.setattr(steps, "migrate_to_sqlite", lambda *args: Migrated())
    monkeypatch.setattr(count_repair, "apply_count_repair", lambda *args, **kwargs: {})
    monkeypatch.setattr(
        gvf_run,
        "step_vf_enrich",
        lambda *args: {"enriched": True, "quarantined": False},
    )
    with pytest.raises(RuntimeError, match="VariantFeatures"):
        trusted_rows("SCN5A", [], tmp_path, tmp_path, tmp_path / "vf.sqlite3")


def test_replay_requires_matching_paper_hash_and_payload(tmp_path, monkeypatch):
    from litellm import ModelResponse
    from benchmarks.codex_paper_eval.gvf_request_replay import replay_requests
    from benchmarks.codex_paper_eval.whole_paper_gvf import digest, save
    from utils import llm_utils
    from utils.llm_trace import (
        build_trace_manifest,
        capture_llm_call,
        exported_trace_identity,
        llm_trace_scope,
    )

    monkeypatch.setenv("GVF_LLM_TRACE_ENABLED", "true")
    previous = tmp_path / "previous"
    previous.mkdir()
    traces = previous / "traces"
    kwargs = {
        "model": "test",
        "messages": [{"role": "user", "content": "frozen request"}],
    }
    model_result = ModelResponse(
        model="test", choices=[{"message": {"role": "assistant", "content": "saved"}}]
    )
    with (
        exported_trace_identity(traces, "test"),
        llm_trace_scope(gene="SCN5A", pmid="1234567"),
    ):
        capture_llm_call(
            provider="example",
            requested_model="test",
            resolved_model="test",
            request=kwargs,
            call=lambda: model_result,
        )
    build_trace_manifest(traces, run_id="test")
    predictions = previous / "predictions.json"
    save(
        predictions,
        {"papers": [{"gene": "SCN5A", "pmid": "1234567", "source_sha256": "abc"}]},
    )
    save(
        previous / "lock.json",
        {
            "predictions_sha256": digest(predictions),
            "trace_manifest_sha256": digest(traces / "trace_manifest.json"),
        },
    )
    monkeypatch.setattr(llm_utils, "completion", lambda **kwargs: "fresh")
    for hash_value, expected in [("abc", "saved"), ("def", "fresh")]:
        with (
            replay_requests(
                previous,
                {"SCN5A": [{"pmid": "1234567", "source_sha256": hash_value}]},
                tmp_path / "ledger.jsonl",
            ),
            llm_trace_scope(gene="SCN5A", pmid="1234567"),
        ):
            reply = llm_utils.completion(**kwargs)
            assert (
                reply if isinstance(reply, str) else reply.choices[0].message.content
            ) == expected
            assert llm_utils.completion(**{**kwargs, "temperature": 1}) == "fresh"
    assert llm_utils.completion(**kwargs) == "fresh"
