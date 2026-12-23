"""Replay successful GVF calls from a locked run on identical paper inputs."""

from __future__ import annotations

import hashlib
import json
import threading
from collections import defaultdict, deque
from contextlib import contextmanager
from pathlib import Path


def _canonical(payload):
    return json.dumps(
        payload, sort_keys=True, separators=(",", ":"), ensure_ascii=False
    ).encode()


@contextmanager
def replay_requests(previous: Path, grouped: dict, output: Path):
    from litellm import ModelResponse
    from utils import llm_utils
    from utils.llm_trace import (
        current_trace_context,
        json_safe,
        validate_trace_manifest,
    )

    traces = previous / "traces"
    lock = json.loads((previous / "lock.json").read_text())
    manifest = traces / "trace_manifest.json"
    if (
        hashlib.sha256(manifest.read_bytes()).hexdigest()
        != lock["trace_manifest_sha256"]
    ):
        raise ValueError("Previous trace manifest does not match its lock")
    if validate_trace_manifest(traces, json.loads(manifest.read_text())):
        raise ValueError("Previous trace failed integrity verification")
    predictions = previous / "predictions.json"
    if (
        hashlib.sha256(predictions.read_bytes()).hexdigest()
        != lock["predictions_sha256"]
    ):
        raise ValueError("Previous predictions do not match their lock")
    previous_hashes = {
        (p["gene"], str(p["pmid"])): p["source_sha256"]
        for p in json.loads(predictions.read_text())["papers"]
    }
    eligible = {
        (gene, p["pmid"])
        for gene, papers in grouped.items()
        for p in papers
        if previous_hashes.get((gene, p["pmid"])) == p["source_sha256"]
    }
    cache = defaultdict(deque)
    for record in sorted(
        json.loads(manifest.read_text())["records"], key=lambda r: r["path"]
    ):
        if record.get("record_type") != "llm_call":
            continue
        filepath = traces / record["path"]
        event = json.loads(filepath.read_text())
        key = event["context"].get("gene"), str(event["context"].get("pmid"))
        if key in eligible and event["response"]["success"]:
            cache[key, _canonical(event["request"]["payload"])].append(
                (filepath, event["trace_id"])
            )

    live = llm_utils.completion
    mutex = threading.Lock()

    def request(**kwargs):
        key = current_trace_context()
        paper = key.get("gene"), str(key.get("pmid"))
        payload = _canonical(json_safe(kwargs))
        with mutex:
            entries = cache.get((paper, payload))
            match = entries.popleft() if entries else None
            with output.open("a") as handle:
                print(
                    json.dumps(
                        {
                            "gene": paper[0],
                            "pmid": paper[1],
                            "request_sha256": hashlib.sha256(payload).hexdigest(),
                            "source_trace_id": match[1] if match else None,
                            "mode": "replayed" if match else "live",
                        }
                    ),
                    file=handle,
                )
        if not match:
            return live(**kwargs)
        envelope = json.loads(match[0].read_text())["response"]["envelope"]
        return ModelResponse(**envelope)

    llm_utils.completion = request
    try:
        yield
    finally:
        llm_utils.completion = live
