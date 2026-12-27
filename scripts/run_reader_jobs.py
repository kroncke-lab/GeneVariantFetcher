#!/usr/bin/env python3
"""Send whole-paper reader jobs under a spend ceiling.

    .venv/bin/python scripts/run_reader_jobs.py JOBS.jsonl RUN_DIR \\
        --ceiling-usd 40 --dry-run
    .venv/bin/python scripts/run_reader_jobs.py JOBS.jsonl RUN_DIR \\
        --ceiling-usd 40

``JOBS.jsonl`` holds one (gene, PMID) job per line with ``source`` and
``source_sha256``: the output of ``scripts/build_reader_jobs.py`` or any
selection of its lines.  Results land in ``RUN_DIR/<GENE>/<PMID>.json``.

Before the first request every packet is checked against its digest and every
prompt is rendered; ``--dry-run`` stops there and prints the projection.  A
real run reserves each request's worst-case list price against the ceiling,
stops on unusable responses, rate limiting or a changed served model, and
writes ``ledger.json`` and ``RUN_STATUS.json``.  Running the same command again
resumes from the receipts and sends only what is not finished.

A request that times out leaves no usage on disk, so the ledger cannot price
it; the status file counts such attempts under ``attempt_kinds``.
"""

from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))
os.environ.setdefault("LITELLM_LOCAL_MODEL_COST_MAP", "True")

from pipeline import whole_paper_runner as runner  # noqa: E402
from pipeline.reader_release import verify_release  # noqa: E402
from utils.local_storage import external_path_state, external_volume_name  # noqa: E402

DEFAULT_RATES = REPO / "docs/evidence/fulltext_cardiac_effort_20261201/sol_rates.json"


def read_jobs(path: Path) -> list[dict]:
    text = path.read_text(encoding="utf-8")
    if path.suffix == ".jsonl":
        return [json.loads(line) for line in text.splitlines() if line.strip()]
    data = json.loads(text)
    return data.get("jobs") or data["papers"]


def main() -> int:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("jobs", type=Path)
    parser.add_argument("run_dir", type=Path)
    parser.add_argument(
        "--ceiling-usd",
        type=float,
        required=True,
        help="List-price spend this run folder may reach, earlier attempts included.",
    )
    parser.add_argument(
        "--dry-run", action="store_true", help="Check and project only."
    )
    parser.add_argument("--model", default="gpt-6.2-sol")
    parser.add_argument("--effort", default="max")
    parser.add_argument("--prompt-version", default="v1")
    parser.add_argument(
        "--require-freeze",
        action="store_true",
        help="Require a .freeze.json sidecar. A present sidecar is always checked.",
    )
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--rates", type=Path, default=DEFAULT_RATES)
    parser.add_argument(
        "--max-input-tokens",
        type=int,
        default=350_000,
        help="Jobs above this are held for their own batch and not sent.",
    )
    parser.add_argument("--tokens-per-minute", type=int, default=320_000)
    parser.add_argument(
        "--carrier-holdout",
        action="store_true",
        help="Final evaluation only. Require a frozen release and the complete reserved panel.",
    )
    args = parser.parse_args()
    if args.ceiling_usd <= 0 or args.workers < 1:
        parser.error("the ceiling and the worker count must be positive")

    if external_path_state("corpus") == "dangling":
        volume = external_volume_name("corpus") or "the corpus volume"
        print(
            f"corpus/ points at an unmounted volume. Mount '{volume}'.", file=sys.stderr
        )
        return 2
    rates_bytes = args.rates.read_bytes()
    rates = json.loads(rates_bytes)
    from utils.carrier_holdout import verify_panel

    jobs = read_jobs(args.jobs)
    verify_panel(jobs, test=args.carrier_holdout)
    planned = runner.prepare_jobs(jobs, prompt_version=args.prompt_version)
    verify_release(
        args.jobs,
        planned,
        {
            "model": args.model,
            "effort": args.effort,
            "prompt_version": args.prompt_version,
            "max_input_tokens": args.max_input_tokens,
            "rates_sha256": runner.sha256(rates_bytes),
        },
        require=args.require_freeze or args.carrier_holdout,
    )
    held = [j for j in planned if j["input_tokens"] > args.max_input_tokens]
    if args.carrier_holdout and held:
        raise ValueError("Cannot run a partial holdout. No requests were sent.")
    sendable = [j for j in planned if j["input_tokens"] <= args.max_input_tokens]
    bound = sum(
        runner.worst_case(j["input_tokens"], runner.FIRST_CAP, rates) for j in sendable
    )
    input_only = sum(
        runner.list_price(
            {"input_tokens": j["input_tokens"], "output_tokens": 0}, rates
        )
        for j in sendable
    )
    print(
        json.dumps(
            {
                "jobs": len(planned),
                "held_over_input_limit": [
                    {k: j[k] for k in ("gene", "pmid", "input_tokens")} for j in held
                ],
                "input_tokens": sum(j["input_tokens"] for j in sendable),
                "input_only_usd": round(input_only, 2),
                "worst_case_first_attempt_usd": round(bound, 2),
                "ceiling_usd": args.ceiling_usd,
            },
            indent=2,
        )
    )
    if args.dry_run:
        return 0

    from dotenv import load_dotenv
    from openai import OpenAI

    from benchmarks.codex_paper_eval import whole_paper_azure as azure

    load_dotenv(REPO / ".env")
    client = OpenAI(
        base_url=os.environ["AZURE_AI_API_BASE"],
        api_key=os.environ["AZURE_AI_API_KEY"],
        max_retries=0,
        timeout=1800,
    )
    with client:
        status = runner.run_jobs(
            planned,
            args.run_dir,
            ceiling_usd=args.ceiling_usd,
            rates=rates,
            extract=azure.extract,
            client=client,
            model=args.model,
            effort=args.effort,
            prompt_version=args.prompt_version,
            workers=args.workers,
            log=(lambda _: None) if args.carrier_holdout else print,
            max_input_tokens=args.max_input_tokens,
            tokens_per_minute=args.tokens_per_minute,
        )
    print(
        json.dumps({k: v for k, v in status.items() if k != "not_complete"}, indent=2)
    )
    return 0 if status["state"] == "complete" else 1


if __name__ == "__main__":
    raise SystemExit(main())
