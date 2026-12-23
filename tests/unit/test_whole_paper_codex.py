"""Offline checks for the isolated whole-paper Codex reader."""

import argparse
import json
import subprocess
from pathlib import Path

import pytest

from benchmarks.codex_paper_eval import whole_paper_codex as reader


def test_tool_event_invalidates_even_a_completed_read(tmp_path):
    trace = tmp_path / "events.jsonl"
    trace.write_text(
        json.dumps({"type": "thread.started", "thread_id": "example"})
        + "\n"
        + json.dumps({"type": "item.started", "item": {"type": "command_execution"}})
    )
    with pytest.raises(ValueError, match="Blinding check"):
        reader.read_response(trace)


def test_frozen_packet_resume_and_drift(tmp_path, monkeypatch):
    source_dir = tmp_path / "sources"
    source_dir.mkdir()
    source = source_dir / "paper.md"
    source.write_text("Beginning of paper\n\nSupplemental table.\n", encoding="utf-8")
    output = tmp_path / "out"
    output.mkdir()
    args = argparse.Namespace(
        output=output, source_root=source_dir, model="mock", effort="high", timeout=10
    )
    paper = {
        "gene": "KCNQ1",
        "pmid": "123",
        "source": str(source),
        "source_sha256": reader.digest(source.read_bytes()),
    }
    calls = []

    def fake_run(command, *, input, stdout, stderr, timeout):
        calls.append(command)
        assert not list(Path(command[command.index("-C") + 1]).iterdir())
        assert source.read_text() in input.decode()
        response = json.dumps({"gene": "KCNQ1", "pmid": "123", "variants": []})
        for event in (
            {"type": "thread.started", "thread_id": "local"},
            {"type": "turn.started"},
            {
                "type": "item.completed",
                "item": {"type": "agent_message", "text": response},
            },
            {"type": "turn.completed", "usage": {"input_tokens": 1234}},
        ):
            stdout.write(json.dumps(event).encode() + b"\n")
        return subprocess.CompletedProcess(command, 0)

    monkeypatch.setattr(reader.subprocess, "run", fake_run)
    reader.run_paper(paper, args, ["mock"], {})
    from benchmarks.codex_paper_eval.score_fulltext_panel import read_inputs

    predictions, _, outside = read_inputs([output], {"123": paper})
    assert predictions["123"]["source_sha256"] == paper["source_sha256"]
    assert outside == []
    assert (
        json.loads((output / "123.json").read_text())["run_provenance"]["request"][
            "source_sha256"
        ]
        == paper["source_sha256"]
    )
    assert "resumed" in reader.run_paper(paper, args, ["mock"], {})
    assert len(calls) == 1
    source.write_text("New source.\n")
    with pytest.raises(ValueError, match="digest mismatch"):
        reader.run_paper(paper, args, ["mock"], {})


@pytest.mark.parametrize("value", [-1, True, "3", 3.1])
def test_count_must_be_nonnegative_integer_or_null(value):
    row = {
        "variant": "p.X1Y",
        "evidence_quote": "quote",
        "source_location": "Results",
        "carriers": value,
        "affected": None,
        "unaffected": None,
    }
    source = json.dumps({"gene": "KCNQ1", "pmid": "123", "variants": [row]})
    with pytest.raises(ValueError, match="Invalid count"):
        reader.parse_response(source, "KCNQ1", "123")


@pytest.mark.parametrize(
    "location,valid",
    [({"table": "2", "column": 1}, True), ({}, False), ({"row": ""}, False)],
)
def test_response_validates_structured_source_location(location, valid):
    row = {
        "variant": "p.Arg11Cys",
        "evidence_quote": "R11C",
        "source_location": location,
        "carriers": None,
        "affected": None,
        "unaffected": None,
    }
    body = json.dumps({"gene": "KCNQ1", "pmid": "123", "variants": [row]})
    if valid:
        assert reader.parse_response(body, "KCNQ1", "123")["variants"] == [row]
    else:
        with pytest.raises(ValueError, match="source_location"):
            reader.parse_response(body, "KCNQ1", "123")
