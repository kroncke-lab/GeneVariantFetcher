"""Run paired source-only Azure reasoning arms, retaining original receipts and retry state."""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
import json
import os
from pathlib import Path
import time

from dotenv import load_dotenv
from openai import OpenAI

from . import whole_paper_azure as azure
from .whole_paper import PROMPT_GUIDANCE, requested_disease

EFFORTS = ("low", "medium", "high", "xhigh", "max")


def worker(
    client,
    root,
    paper,
    effort,
    guidance,
    contract,
    additional_transient_attempts=0,
    model="gpt-6.2-astra",
    prompt_version="v1",
    target_disease=None,
):
    pid = str(paper["pmid"])
    run_dir = root / effort
    run_dir.mkdir(parents=True, exist_ok=True)
    requests = run_dir / "receipts" / pid
    prior_requests = len(list(requests.glob("attempt-*/request.json")))
    retry_limit = max(4, prior_requests + additional_transient_attempts)
    for _ in range(max(5, additional_transient_attempts + 1)):
        successful = run_dir / f"{pid}.json"
        attempts = sorted(
            requests.glob("attempt-*/request.json"), key=lambda p: p.stat().st_mtime_ns
        )
        cap = 32000
        if successful.exists():
            cap = json.loads(successful.read_bytes())["request_binding"][
                "max_output_tokens"
            ]
        elif attempts:
            latest = attempts[-1]
            cap = json.loads(latest.read_bytes())["max_output_tokens"]
            response = latest.parent / "response.json"
            error = latest.parent / "error.json"
            if response.exists():
                raw = json.loads(response.read_bytes())
                if raw["status"] != "completed":
                    reason = (raw.get("incomplete_details") or {}).get("reason")
                    if reason != "max_output_tokens" or cap == 96000:
                        return f"incomplete: {reason}"
                    cap = 96000
                elif error.exists():
                    return "validation failure (provider response retained)"
            elif error.exists():
                problem = json.loads(error.read_bytes())
                if problem.get("status_code") not in (
                    408,
                    429,
                    500,
                    502,
                    503,
                    504,
                ) and problem["error_type"] not in (
                    "APIConnectionError",
                    "APITimeoutError",
                ):
                    return f"provider error: {problem['error_type']}"
                if len(attempts) >= retry_limit:
                    return "transient retries exhausted"
                time.sleep(min(60, 15 * len(attempts)))
            else:
                return "request without a terminal receipt"
        params = argparse.Namespace(
            run_dir=run_dir,
            model=model,
            deployment=None,
            effort=effort,
            max_output_tokens=cap,
            guidance=guidance,
            contract=contract,
            prompt_version=prompt_version,
            target_disease=target_disease,
        )
        try:
            azure.extract(client, paper, params)
            return "completed"
        except Exception:
            current_errors = {p.parent for p in requests.glob("attempt-*/error.json")}
            if successful.exists() or not current_errors.difference(
                p.parent for p in attempts
            ):
                raise
    return "attempt limit"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("run_dir", type=Path)
    parser.add_argument("--efforts", nargs="+", choices=EFFORTS, required=True)
    parser.add_argument(
        "--model", choices=("gpt-6.2-astra", "gpt-6.2-sol"), default="gpt-6.2-astra"
    )
    parser.add_argument("--workers", type=int, default=10)
    parser.add_argument("--prompt-version", choices=PROMPT_GUIDANCE, default="v1")
    parser.add_argument("--target-disease", help="Clinical endpoint label for v3")
    parser.add_argument("--size", choices=("normal", "large", "all"), default="all")
    parser.add_argument(
        "--additional-transient-attempts",
        type=int,
        default=0,
        help="Allow bounded extra attempts after resolving a transport or quota problem",
    )
    args = parser.parse_args()
    if args.additional_transient_attempts < 0 or args.workers < 1:
        parser.error("workers must be positive and additional attempts nonnegative")
    if (args.run_dir / "LOCK.json").exists():
        parser.error("run directory is locked")
    papers = json.loads(args.manifest.read_bytes())["papers"]
    if len({r["pmid"] for r in papers}) != len(papers) or len(set(args.efforts)) != len(
        args.efforts
    ):
        parser.error("duplicate PMIDs or efforts")
    jobs = [
        (r, e)
        for r in papers
        for e in args.efforts
        if args.size == "all"
        or ((r["source_bytes"] >= 800000) == (args.size == "large"))
    ]
    jobs.sort(
        key=lambda pair: sha256(
            f"GVF-think-v1|{pair[0]['pmid']}|{pair[1]}".encode()
        ).hexdigest()
    )
    guidance = PROMPT_GUIDANCE[args.prompt_version]
    for p, effort in jobs:
        src = azure.REPO / p["source"]
        body = src.read_bytes()
        if (
            sha256(body).hexdigest() != p["source_sha256"]
            or sha256(
                azure.render_prompt(
                    p["gene"],
                    p["pmid"],
                    src,
                    body,
                    guidance=guidance,
                    prompt_version=args.prompt_version,
                    target_disease=requested_disease(
                        p, args.prompt_version, args.target_disease
                    ),
                ).encode()
            ).hexdigest()
            != p["prompt_sha256"]
        ):
            raise ValueError(f"Frozen input changed: {p['pmid']}")
    load_dotenv(azure.REPO / ".env")
    client = OpenAI(
        base_url=os.environ["AZURE_AI_API_BASE"],
        api_key=os.environ["AZURE_AI_API_KEY"],
        timeout=1200,
        max_retries=2,
    )
    outcomes = []
    with ThreadPoolExecutor(args.workers) as pool:
        futures = {
            pool.submit(
                worker,
                client,
                args.run_dir,
                p,
                e,
                guidance,
                None,
                args.additional_transient_attempts,
                args.model,
                args.prompt_version,
                args.target_disease,
            ): (p, e)
            for p, e in jobs
        }
        for f in as_completed(futures):
            p, e = futures[f]
            try:
                status = f.result()
            except Exception as exc:
                status = f"failed: {type(exc).__name__}"
            print(p["pmid"], e, status, flush=True)
            outcomes.append({"pmid": p["pmid"], "effort": e, "status": status})
    args.run_dir.mkdir(parents=True, exist_ok=True)
    azure.save(
        args.run_dir / f"status-{args.manifest.stem}-{args.size}.json",
        {"outcomes": outcomes},
    )
    return any(r["status"] != "completed" for r in outcomes)


if __name__ == "__main__":
    raise SystemExit(main())
