#!/usr/bin/env python3
"""Measure how many figure-vision calls added an identity the text extract lacked.

Reads a locked run's per-call traces (``production_runs/<GENE>/<ts>/llm_traces``).
For every ``figure_variant_read`` call it parses the returned variant list and
compares each identity against every identity the same paper's
``paper_variant_extraction`` responses returned, using the benchmark matcher
(``run_eval.matches``) so spelling bridges count as "already known". It also
hashes the image file each call read, so byte-identical re-reads are counted.
No LLM calls; nothing is rewritten.

Usage::

    scripts/recall_audit/trace_vision_redundancy.py --run-dir <run> \
        --out-dir docs/evidence/<dated>/
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

REPO = Path(__file__).resolve().parents[2]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

RUN_EVAL_PATH = REPO / "benchmarks" / "codex_paper_eval" / "run_eval.py"
TEXT_ID_KEYS = (
    "protein_notation",
    "cdna_notation",
    "legacy_notation",
    "source_notation",
)
FIGURE_ID_KEYS = ("protein", "cdna", "variant", "notation")


def load_run_eval():
    spec = importlib.util.spec_from_file_location("gvf_run_eval", RUN_EVAL_PATH)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def _calls(run_dir: Path, stage: str):
    for index in sorted(
        run_dir.glob("production_runs/*/*/llm_traces/trace_index.jsonl")
    ):
        trace_dir = index.parent
        for line in index.read_text(encoding="utf-8").splitlines():
            if not line.strip():
                continue
            entry = json.loads(line)
            context = entry.get("context") or {}
            if entry.get("record_type") != "llm_call" or context.get("stage") != stage:
                continue
            path = trace_dir / str(entry.get("path") or "")
            if not path.is_file():
                continue
            try:
                record = json.loads(path.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                continue
            yield context, record


def _parsed_variants(record: dict[str, Any]) -> list[dict[str, Any]] | None:
    text = (record.get("response") or {}).get("output_text") or ""
    try:
        data = json.loads(text)
    except ValueError:
        return None
    variants = data.get("variants") if isinstance(data, dict) else None
    return [v for v in (variants or []) if isinstance(v, dict)]


def _ids(variant: dict[str, Any], keys: tuple[str, ...]) -> list[str]:
    out = []
    for key in keys:
        value = variant.get(key)
        if isinstance(value, str) and value.strip():
            out.append(value.strip())
    return out


def analyse(
    run_dir: Path, run_eval, gold_root: Path | None = None
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    gold_cache: dict[tuple[str, str], list[str]] = {}

    def gold_names(gene: str, pmid: str) -> list[str]:
        key = (gene, pmid)
        if key not in gold_cache:
            rows = run_eval.load_gold(gold_root, gene, pmid) if gold_root else []
            gold_cache[key] = [
                str(r.get("variant") or "") for r in rows if r.get("variant")
            ]
        return gold_cache[key]

    text_ids: dict[tuple[str, str], set[str]] = defaultdict(set)
    for context, record in _calls(run_dir, "paper_variant_extraction"):
        for variant in _parsed_variants(record) or []:
            text_ids[(context["gene"], context["pmid"])].update(
                _ids(variant, TEXT_ID_KEYS)
            )

    rows: list[dict[str, Any]] = []
    seen_hashes: dict[str, str] = {}
    for context, record in _calls(run_dir, "figure_variant_read"):
        gene, pmid = context["gene"], context["pmid"]
        response = record.get("response") or {}
        usage = response.get("usage") or {}
        image = Path(str(context.get("image_path") or ""))
        digest = ""
        if image.is_file():
            digest = hashlib.sha256(image.read_bytes()).hexdigest()
        duplicate_of = seen_hashes.get(digest, "") if digest else ""
        if digest and not duplicate_of:
            seen_hashes[digest] = str(image)
        if response.get("success") is False or response.get("error"):
            outcome = "transport_error"
            novel: list[str] = []
            n_ids = 0
        else:
            variants = _parsed_variants(record)
            if variants is None:
                outcome, novel, n_ids = "unparseable", [], 0
            else:
                ids = [i for v in variants for i in _ids(v, FIGURE_ID_KEYS)]
                n_ids = len(ids)
                known = text_ids.get((gene, pmid), set())
                novel = [
                    i
                    for i in ids
                    if not any(run_eval.matches(i, k, gene) for k in known)
                ]
                if not ids:
                    outcome = "empty"
                elif not novel:
                    outcome = "all_known"
                else:
                    outcome = "novel"
        gold = gold_names(gene, pmid) if gold_root else []
        novel_in_gold = [
            i for i in novel if any(run_eval.matches(i, g, gene) for g in gold)
        ]
        rows.append(
            {
                "gene": gene,
                "pmid": pmid,
                "image": image.name,
                "outcome": outcome,
                "figure_ids": n_ids,
                "novel_ids": len(novel),
                "novel_ids_in_gold": len(novel_in_gold),
                "novel_examples": "; ".join(novel[:5]),
                "duplicate_image": "yes" if duplicate_of else "",
                "input_tokens": usage.get("input_tokens")
                or usage.get("prompt_tokens")
                or 0,
                "output_tokens": usage.get("output_tokens")
                or usage.get("completion_tokens")
                or 0,
            }
        )
    outcomes = Counter(r["outcome"] for r in rows)
    summary = {
        "run": run_dir.name,
        "calls": len(rows),
        "outcomes": dict(outcomes),
        "calls_adding_no_identity": sum(
            1 for r in rows if r["outcome"] in ("empty", "all_known")
        ),
        "duplicate_image_calls": sum(1 for r in rows if r["duplicate_image"]),
        "novel_ids_total": sum(r["novel_ids"] for r in rows),
        "novel_ids_matching_gold": sum(r["novel_ids_in_gold"] for r in rows),
        "papers_with_novel_ids": len(
            {(r["gene"], r["pmid"]) for r in rows if r["outcome"] == "novel"}
        ),
        "papers_with_gold_matching_novel_ids": len(
            {(r["gene"], r["pmid"]) for r in rows if r["novel_ids_in_gold"]}
        ),
        "input_tokens": sum(r["input_tokens"] for r in rows),
        "output_tokens": sum(r["output_tokens"] for r in rows),
        "input_tokens_on_no_identity_calls": sum(
            r["input_tokens"] for r in rows if r["outcome"] in ("empty", "all_known")
        ),
        "input_tokens_on_duplicates": sum(
            r["input_tokens"] for r in rows if r["duplicate_image"]
        ),
    }
    return rows, summary


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--run-dir", type=Path, action="append", required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument(
        "--gold-root",
        type=Path,
        action="append",
        help="gold root for the matching --run-dir (same order); opened locks only",
    )
    args = ap.parse_args()
    run_eval = load_run_eval()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    summaries = []
    gold_roots = args.gold_root or []
    for i, run_dir in enumerate(args.run_dir):
        gold_root = gold_roots[i] if i < len(gold_roots) else None
        rows, summary = analyse(run_dir, run_eval, gold_root)
        summaries.append(summary)
        with (args.out_dir / f"vision_calls_{run_dir.name}.csv").open(
            "w", encoding="utf-8", newline=""
        ) as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
            writer.writeheader()
            writer.writerows(rows)
    (args.out_dir / "vision_redundancy.json").write_text(
        json.dumps(summaries, indent=2), encoding="utf-8"
    )
    for s in summaries:
        print(json.dumps(s, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
