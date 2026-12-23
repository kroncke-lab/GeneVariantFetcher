"""Offline regression checks for the paper parity audit's receipt invariants."""

import importlib.util
import json
from pathlib import Path

import pytest

recipe_path = Path(__file__).with_name("audit_prompt_parity.py")
spec = importlib.util.spec_from_file_location("fulltext_prompt_parity", recipe_path)
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)


def test_record_failed_attempt_without_billing_it_as_zero(tmp_path, monkeypatch):
    root = tmp_path / "azure" / "primary" / "receipts" / "123"
    attempt = root / "attempt-example"
    attempt.mkdir(parents=True)
    binding = {
        "source_sha256": "s",
        "prompt_sha256": "p",
        "requested_model": audit.MODEL,
        "reasoning_effort": "max",
        "deployment": audit.MODEL,
        "max_output_tokens": 32000,
    }
    (attempt / "request.json").write_text(json.dumps(binding))
    (attempt / "error.json").write_text(json.dumps({"error_type": "APITimeoutError"}))
    monkeypatch.setattr(audit, "RUN", tmp_path)
    rows, selected = audit.azure_receipts("123", "KCNQ1", {"sha256": "s"}, "p", None)
    assert selected is None and rows[0]["total_tokens"] is None
    assert audit.totals(rows)["total_tokens"] == {
        "reported_sum": 0,
        "reporting_attempts": 0,
    }
    with pytest.raises(ValueError, match="differs from Codex"):
        audit.azure_receipts("123", "KCNQ1", {"sha256": "s"}, "different", None)


def test_provider_zero_is_known_and_token_details_are_subtotals():
    response = {
        "usage": {
            "input_tokens": 0,
            "output_tokens": 0,
            "total_tokens": 0,
            "input_tokens_details": {"cached_tokens": 0},
            "output_tokens_details": {"reasoning_tokens": 0},
        }
    }
    assert audit.totals([audit.read_usage(response)])["total_tokens"] == {
        "reported_sum": 0,
        "reporting_attempts": 1,
    }
    response["usage"].update(input_tokens=50, output_tokens=20, total_tokens=70)
    response["usage"]["output_tokens_details"]["reasoning_tokens"] = 15
    assert audit.read_usage(response)["total_tokens"] == 70
    response["usage"]["total_tokens"] = 85
    with pytest.raises(ValueError, match="do not reconcile"):
        audit.read_usage(response)


def test_seal_uses_request_order_across_caps_and_ignores_finish_order(tmp_path):
    import hashlib
    import os

    source = tmp_path / "paper.md"
    source.write_text("Clinical test fixture.\n")
    raw = source.read_bytes()
    gene, pmid = "KCNQ1", "123"
    info = {
        "gene": gene,
        "pmid": pmid,
        "source": str(source),
        "source_sha256": hashlib.sha256(raw).hexdigest(),
        "source_bytes": len(raw),
    }
    prompt_sha = hashlib.sha256(
        audit.render_prompt(gene, pmid, source, raw).encode()
    ).hexdigest()
    groups = [
        (1, 32000, "incomplete"),
        (2, 96000, "completed"),
        (3, 32000, "completed"),
    ]
    receipts = tmp_path / "receipts" / pmid
    for order, cap, status in groups:
        directory = receipts / f"attempt-{4 - order}"
        directory.mkdir(parents=True)
        binding = {
            "source_sha256": info["source_sha256"],
            "prompt_sha256": prompt_sha,
            "requested_model": audit.MODEL,
            "reasoning_effort": "max",
            "deployment": audit.MODEL,
            "max_output_tokens": cap,
        }
        request = directory / "request.json"
        request.write_text(json.dumps(binding))
        os.utime(request, ns=(order * 1_000_000_000, order * 1_000_000_000))
        raw_response = {
            "id": f"response_{order}",
            "model": audit.MODEL,
            "status": status,
            "reasoning": {"effort": "max"},
            "max_output_tokens": cap,
            "store": False,
            "truncation": "disabled",
            "tools": [],
            "previous_response_id": None,
            "output": [
                {
                    "type": "message",
                    "content": [
                        {
                            "type": "output_text",
                            "text": json.dumps(
                                {"gene": gene, "pmid": pmid, "variants": []}
                            ),
                        }
                    ],
                }
            ],
            "usage": {"input_tokens": 1, "output_tokens": 1, "total_tokens": 2},
        }
        response = directory / "response.json"
        response.write_text(json.dumps(raw_response))
        os.utime(
            response, ns=((100 - order) * 1_000_000_000, (100 - order) * 1_000_000_000)
        )
    result, attempts = audit.choose(info, receipts)
    assert result["response_id"] == "response_2"
    assert [a["selected"] for a in attempts] == [False, True, False]
    assert [a["valid"] for a in attempts] == [False, True, True]
    manifest = tmp_path / "manifest.json"
    manifest.write_text(json.dumps({"papers": [info]}))
    destination = tmp_path / "sealed"
    assert audit.seal(manifest, receipts.parent, destination)
    assert (
        json.loads((destination / "123.json").read_text())["response_id"]
        == "response_2"
    )
    assert audit.seal(manifest, receipts.parent, destination)
