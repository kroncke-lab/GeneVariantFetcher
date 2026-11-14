#!/usr/bin/env python3
"""Count output-cap cut-offs per stage and model from locked LLM traces.

A model that stops because it hit ``max_tokens`` (chat completions
``finish_reason == "length"``, Responses API ``status == "incomplete"`` with
``incomplete_details.reason == "max_output_tokens"``) may have dropped the end
of a large paper's extraction. This tool reads the per-call trace files a
locked run left under ``production_runs/<GENE>/<ts>/llm_traces/`` and tallies,
per run, stage and model: calls, cap cut-offs, empty outputs, transport
failures, and the requested output cap. It makes no LLM calls and rewrites
nothing.

Usage::

    scripts/recall_audit/trace_output_caps.py --run-dir <run> [--run-dir ...] \
        --out-dir docs/evidence/<dated>/
"""

from __future__ import annotations

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path
from typing import Any


def _call_record(trace_dir: Path, entry: dict[str, Any]) -> dict[str, Any] | None:
    path = trace_dir / str(entry.get("path") or "")
    if not path.is_file():
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def _finish(record: dict[str, Any]) -> tuple[str, int | None]:
    """Return (finish label, requested output cap) for one call record."""
    request = (record.get("request") or {}).get("payload") or {}
    body = request.get("body") if isinstance(request.get("body"), dict) else request
    cap = (
        body.get("max_tokens")
        or body.get("max_output_tokens")
        or body.get("max_completion_tokens")
    )
    response = record.get("response") or {}
    envelope = response.get("envelope") or {}
    if response.get("success") is False or response.get("error"):
        return "transport_error", cap
    choices = envelope.get("choices")
    if isinstance(choices, list) and choices:
        reason = str((choices[0] or {}).get("finish_reason") or "unknown")
        label = "cap_cutoff" if reason == "length" else reason
    else:
        status = str(envelope.get("status") or "unknown")
        details = envelope.get("incomplete_details") or {}
        if status == "incomplete" and details.get("reason") == "max_output_tokens":
            label = "cap_cutoff"
        elif status == "incomplete":
            label = f"incomplete:{details.get('reason') or 'unknown'}"
        else:
            label = status
    if not (response.get("output_text") or "").strip():
        label = f"{label}+empty_output"
    return label, cap


def tally(run_dir: Path) -> list[dict[str, Any]]:
    counts: dict[tuple[str, str, str], dict[str, Any]] = defaultdict(
        lambda: {
            "calls": 0,
            "cap_cutoff": 0,
            "empty_output": 0,
            "transport_error": 0,
            "caps": set(),
            "labels": defaultdict(int),
        }
    )
    for index in sorted(
        run_dir.glob("production_runs/*/*/llm_traces/trace_index.jsonl")
    ):
        trace_dir = index.parent
        for line in index.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            entry = json.loads(line)
            if entry.get("record_type") != "llm_call":
                continue
            context = entry.get("context") or {}
            record = _call_record(trace_dir, entry)
            if record is None:
                continue
            label, cap = _finish(record)
            key = (run_dir.name, str(context.get("stage")), str(context.get("model")))
            bucket = counts[key]
            bucket["calls"] += 1
            bucket["labels"][label] += 1
            if label.startswith("cap_cutoff"):
                bucket["cap_cutoff"] += 1
            if label.endswith("+empty_output"):
                bucket["empty_output"] += 1
            if label.startswith("transport_error"):
                bucket["transport_error"] += 1
            if cap is not None:
                bucket["caps"].add(int(cap))
    rows = []
    for (run, stage, model), bucket in sorted(counts.items()):
        rows.append(
            {
                "run": run,
                "stage": stage,
                "model": model,
                "calls": bucket["calls"],
                "cap_cutoff": bucket["cap_cutoff"],
                "empty_output": bucket["empty_output"],
                "transport_error": bucket["transport_error"],
                "requested_caps": "|".join(str(c) for c in sorted(bucket["caps"])),
                "finish_labels": "; ".join(
                    f"{k}={v}" for k, v in sorted(bucket["labels"].items())
                ),
            }
        )
    return rows


def render_md(rows: list[dict[str, Any]]) -> str:
    out = [
        "| run | stage | model | calls | cap cut-offs | empty outputs | transport errors | requested cap |",
        "| --- | --- | --- | ---: | ---: | ---: | ---: | --- |",
    ]
    for r in rows:
        out.append(
            f"| {r['run']} | {r['stage']} | {r['model']} | {r['calls']} | {r['cap_cutoff']} | "
            f"{r['empty_output']} | {r['transport_error']} | {r['requested_caps']} |"
        )
    return "\n".join(out) + "\n"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--run-dir", type=Path, action="append", required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()
    rows: list[dict[str, Any]] = []
    for run_dir in args.run_dir:
        rows.extend(tally(run_dir))
    args.out_dir.mkdir(parents=True, exist_ok=True)
    csv_path = args.out_dir / "output_caps.csv"
    with csv_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    (args.out_dir / "output_caps.md").write_text(render_md(rows), encoding="utf-8")
    print(render_md(rows))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
