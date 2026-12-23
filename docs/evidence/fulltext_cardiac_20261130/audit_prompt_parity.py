"""Audit the 63 paired user prompts and usage receipts for 62 cardiac papers and one BRCA2 review. Offline only.

Use --check for a read-only progress check. The default writes the final
receipt bundle only after every paper has one verified selected response.
No article text, response content, participant identifiers or credentials
are copied into the bundle.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
import tempfile
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(HERE))
from benchmarks.codex_paper_eval.whole_paper import parse_response, render_prompt
from seal_azure_receipts import choose, encoded, seal

RUN = ROOT / "validation_runs/fulltext52"
MANIFEST = HERE / "manifest.union.json"
MODEL = "gpt-6.2-astra"
USAGE = (
    "input_tokens",
    "cached_input_tokens",
    "cache_write_input_tokens",
    "output_tokens",
    "reasoning_tokens",
    "total_tokens",
)
PRICING_SOURCE = "https://techcommunity.microsoft.com/blog/azure-ai-foundry-blog/gpt-6-2-astra-and-gpt-6-2-sol-now-generally-available-in-microsoft-foundry/4574122"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def read(path):
    return json.loads(path.read_bytes())


def require(condition, message):
    if not condition:
        raise ValueError(message)


def codex_receipt(pmid, gene, source_info, prompt, locks):
    arm, locked = locks[pmid]
    saved_path = RUN / arm / f"{pmid}.json"
    work = RUN / arm / "runtime" / pmid
    saved = read(saved_path)
    run = saved["run_provenance"]
    raw = (work / "model-response.txt").read_bytes()
    log = (work / "stderr.log").read_bytes()
    header, sep, echo = log.partition(b"\nuser\n")
    prompt_sha = sha(prompt)
    require(
        sep and echo.startswith(prompt),
        "CLI transcript user bytes differ from rendered prompt",
    )
    before_reply, sep, rest = echo[len(prompt) :].partition(b"\ncodex\n")
    require(
        sep
        and all(
            re.match(
                rb"^\d{4}-\d{2}-\d{2}T\S+\s+(?:WARN|INFO|ERROR|DEBUG|TRACE) ", line
            )
            for line in before_reply.splitlines()
            if line.strip()
        ),
        "Unexpected pre-answer transcript content or tool event",
    )
    model = re.search(rb"^model: (.+)$", header, re.M)
    effort = re.search(rb"^reasoning effort: (.+)$", header, re.M)
    version = re.search(rb"^OpenAI Codex v(.+)$", header, re.M)
    session = re.search(rb"^session id: (.+)$", header, re.M)
    require(
        version and session and session[1].decode() == run["session"],
        "Incomplete or mismatched Codex runtime receipt",
    )
    tokens = re.search(rb"\ntokens used\n([\d,]+)\s*$", rest)
    require(model and effort and tokens, "Incomplete CLI header or usage receipt")
    require(
        model[1].decode() == saved["model"] == MODEL
        and effort[1].decode() == saved["reasoning_effort"] == "ultra",
        "CLI effective settings mismatch",
    )
    require(
        saved["source_files"] == [source_info]
        and locked["source_sha256"] == source_info["sha256"],
        "CLI source binding mismatch",
    )
    require(
        prompt_sha == run["prompt_sha256"] == locked["prompt_sha256"],
        "CLI prompt binding mismatch",
    )
    require(
        sha(raw) == run["raw_response_sha256"] == locked["raw_response_sha256"]
        and sha(saved_path.read_bytes()) == locked["result_sha256"],
        "CLI output differs from lock",
    )
    require(
        raw.strip() == (work / "stdout.log").read_bytes().strip(),
        "CLI raw response differs from stdout",
    )
    parsed = parse_response(raw.decode(), gene, pmid)
    require(
        all(saved.get(k) == v for k, v in parsed.items()),
        "CLI saved fields differ from raw response",
    )
    return {
        "codex_arm": arm,
        "codex_user_prompt_sha256": prompt_sha,
        "codex_model": MODEL,
        "codex_effort": "ultra",
        "codex_cli_version": version[1].decode(),
        "codex_session_id_sha256": sha(session[1]),
        "codex_cli_tokens_used": int(tokens[1].replace(b",", b"")),
        "codex_raw_response_sha256": sha(raw),
        "codex_transcript_sha256": sha(log),
        "codex_prediction_sha256": locked["result_sha256"],
    }


def read_usage(response):
    usage = response.get("usage") or {}
    inputs = usage.get("input_tokens_details") or {}
    outputs = usage.get("output_tokens_details") or {}
    values = dict(
        zip(
            USAGE,
            (
                usage.get("input_tokens"),
                inputs.get("cached_tokens"),
                inputs.get("cache_write_tokens"),
                usage.get("output_tokens"),
                outputs.get("reasoning_tokens"),
                usage.get("total_tokens"),
            ),
        )
    )
    require(
        all(v is None or (type(v) is int and v >= 0) for v in values.values()),
        "Invalid Azure token usage",
    )
    if all(
        values[k] is not None for k in ("input_tokens", "output_tokens", "total_tokens")
    ):
        require(
            values["input_tokens"] + values["output_tokens"] == values["total_tokens"],
            "Azure input and output tokens do not reconcile",
        )
    return values


def azure_receipts(pmid, gene, source_info, prompt_sha, prediction):
    rows = []
    selected = []
    previous_intervals = []
    root = RUN / "azure/primary/receipts" / pmid
    for ordinal, request_path in enumerate(
        sorted(
            root.glob("attempt-*/request.json"),
            key=lambda p: (p.stat().st_mtime_ns, p.parent.name),
        ),
        1,
    ):
        binding = read(request_path)
        require(
            binding["source_sha256"] == source_info["sha256"]
            and binding["prompt_sha256"] == prompt_sha,
            "Azure request differs from Codex/source prompt",
        )
        require(
            binding["requested_model"] == MODEL
            and binding["reasoning_effort"] == "max",
            "Unexpected Azure request settings",
        )
        folder = request_path.parent
        response_path, error_path = folder / "response.json", folder / "error.json"
        error = read(error_path) if error_path.exists() else {}
        start_ns = request_path.stat().st_mtime_ns
        overlap = any(
            prior == binding and (end is None or start_ns < end)
            for prior, end in previous_intervals
        )
        terminal = response_path if response_path.exists() else error_path
        previous_intervals.append(
            (binding, terminal.stat().st_mtime_ns if terminal.exists() else None)
        )
        row = {
            "gene": gene,
            "pmid": pmid,
            "attempt": ordinal,
            "attempt_dir": folder.name,
            "overlaps_earlier_identical_request": overlap,
            "local_request_utc": datetime.fromtimestamp(
                request_path.stat().st_mtime, timezone.utc
            ).isoformat(),
            "request_sha256": sha(request_path.read_bytes()),
            "user_prompt_sha256": prompt_sha,
            "requested_model": MODEL,
            "deployment": binding["deployment"],
            "requested_effort": binding["reasoning_effort"],
            "output_cap": binding["max_output_tokens"],
            "response_sha256": None,
            "response_id_sha256": None,
            "served_model": None,
            "served_effort": None,
            "response_status": "error_without_response"
            if error
            else "request_without_response",
            "response_cache_retention": None,
            "incomplete_reason": None,
            "selected": False,
            "local_error_type": error.get("error_type"),
            "http_status": error.get("status_code"),
            **dict.fromkeys(USAGE),
        }
        if response_path.exists():
            response = read(response_path)
            require(
                response.get("store") is False
                and response.get("truncation") == "disabled"
                and response.get("tools") == []
                and response.get("previous_response_id") is None
                and all(
                    part["type"] in {"message", "reasoning"}
                    for part in response.get("output", [])
                ),
                "Azure response is not an independent, tool-free, untruncated request",
            )
            served_model = response.get("model") or ""
            served_effort = (response.get("reasoning") or {}).get("effort")
            require(
                re.fullmatch(re.escape(MODEL) + r"(?:-20\d\d-\d\d-\d\d)?", served_model)
                and served_effort == "max",
                "Unexpected Azure response settings",
            )
            require(
                response.get("max_output_tokens") == binding["max_output_tokens"],
                "Azure output cap mismatch",
            )
            use = prediction is not None and prediction["response_id"] == response["id"]
            row.update(
                response_cache_retention=response.get("prompt_cache_retention"),
                response_sha256=sha(response_path.read_bytes()),
                response_id_sha256=sha(response["id"].encode()),
                served_model=served_model,
                served_effort=served_effort,
                response_status=response["status"],
                incomplete_reason=(response.get("incomplete_details") or {}).get(
                    "reason"
                ),
                selected=use,
                **read_usage(response),
            )
            if use:
                require(
                    response["status"] == "completed"
                    and prediction["model"] == served_model
                    and prediction["usage"] == response.get("usage")
                    and prediction["request_binding"] == binding,
                    "Selected Azure result differs from its completed receipt",
                )
                require(
                    prediction["provider"] == "azure_openai_responses"
                    and prediction["source_files"] == [source_info],
                    "Selected Azure result has wrong source/provider",
                )
                text = "".join(
                    c["text"]
                    for i in response.get("output", [])
                    if i.get("type") == "message"
                    for c in i.get("content", [])
                    if c.get("type") == "output_text"
                )
                parsed = parse_response(text, gene, pmid)
                require(
                    all(prediction.get(k) == v for k, v in parsed.items()),
                    "Azure saved extraction differs from selected response",
                )
                require(
                    row["total_tokens"] is not None,
                    "Selected Azure result lacks token receipt",
                )
                selected.append(row)
        rows.append(row)
    if prediction is not None:
        require(
            len(selected) == 1,
            "No unique raw receipt for the selected Azure prediction",
        )
    return rows, selected[0] if selected else None


def totals(rows):
    return {
        field: {
            "reported_sum": sum(r[field] for r in rows if r[field] is not None),
            "reporting_attempts": sum(r[field] is not None for r in rows),
        }
        for field in USAGE
    }


def list_cost(row, cache_write_rate=10):
    """Global Standard short-context USD at a stated price per million cache writes."""
    inputs, cached, writes, output = (
        row[k]
        for k in (
            "input_tokens",
            "cached_input_tokens",
            "cache_write_input_tokens",
            "output_tokens",
        )
    )
    if None in (inputs, cached, writes, output):
        return None
    require(
        inputs <= 272000 and inputs >= cached + writes,
        "Azure usage outside short-context price basis",
    )
    return (
        (inputs - cached - writes) * 8
        + cached * 0.40
        + writes * cache_write_rate
        + output * 40
    ) / 1_000_000


def priced(rows):
    costs = [list_cost(r) for r in rows]
    premium = [list_cost(r, 20) for r in rows]
    return {
        "estimated_usd_at_default_write_rate": round(
            sum(c for c in costs if c is not None), 6
        ),
        "estimated_usd_at_12h_write_rate": round(
            sum(c for c in premium if c is not None), 6
        ),
        "priced_attempts": sum(c is not None for c in costs),
        "unknown_attempts": sum(c is None for c in costs),
    }


def audit():
    packets = read(MANIFEST)["papers"]
    deployment = read(HERE / "azure_deployment.json")
    require(
        deployment["model"] == MODEL and deployment["sku"] == "GlobalStandard",
        "Deployment does not match the Global Standard price basis",
    )
    require(
        len(packets) == len({p["pmid"] for p in packets}) == 63,
        "Expected the fixed 63-paper union",
    )
    locks = {}
    lock_shas = {}
    for arm in ("astra", "astra_strict"):
        path = RUN / arm / "runtime/predictions.lock.json"
        lock_shas[arm] = sha(path.read_bytes())
        for row in read(path)["papers"]:
            require(row["pmid"] not in locks, "Duplicate Codex paper across locks")
            locks[row["pmid"]] = arm, row
    papers = []
    attempts = []
    pending = []
    azure_dir = RUN / "azure/sealed_primary"
    seal_file = azure_dir / "LOCK.json"
    sealed = read(seal_file) if seal_file.exists() else None
    for item in packets:
        gene, pmid = item["gene"], item["pmid"]
        try:
            source_path = ROOT / item["source"]
            source = source_path.read_bytes()
            info = {"path": item["source"], "sha256": sha(source), "bytes": len(source)}
            require(
                (info["sha256"], info["bytes"])
                == (item["source_sha256"], item["source_bytes"]),
                "Source differs from manifest",
            )
            prompt = render_prompt(gene, pmid, source_path, source).encode()
            codex = codex_receipt(pmid, gene, info, prompt, locks)
            path = azure_dir / f"{pmid}.json"
            expected, local_attempts = choose(
                item, RUN / "azure/primary/receipts" / pmid
            )
            if sealed is None:
                pred = expected
            else:
                pred = read(path)
                require(
                    pred == expected
                    and sealed["papers"][pmid]["attempts"] == local_attempts
                    and sha(path.read_bytes())
                    == sealed["papers"][pmid]["prediction_sha256"],
                    "Canonical seal differs from independently ordered original receipts",
                )
            dispositions = {
                a["attempt_dir"]: (
                    "selected"
                    if a["selected"]
                    else "unused_valid_duplicate"
                    if a["valid"]
                    else a["status"]
                )
                for a in local_attempts
            }
            runs, selected = azure_receipts(pmid, gene, info, sha(prompt), pred)
            for run in runs:
                run["seal_disposition"] = dispositions[run["attempt_dir"]]
                run["estimated_list_cost_usd_at_default_write_rate"] = list_cost(run)
                run["estimated_list_cost_usd_at_12h_write_rate"] = list_cost(run, 20)
            attempts.extend(runs)
            if selected is None or any(
                a["status"] == "request_in_flight" for a in local_attempts
            ):
                pending.append(pmid)
                continue
            papers.append(
                {
                    "gene": gene,
                    "pmid": pmid,
                    "source_bytes": len(source),
                    "source_sha256": sha(source),
                    "user_prompt_bytes": len(prompt),
                    "recomputed_user_prompt_sha256": sha(prompt),
                    **codex,
                    "azure_user_prompt_sha256": selected["user_prompt_sha256"],
                    "azure_model": selected["served_model"],
                    "azure_effort": selected["served_effort"],
                    "azure_recorded_attempts": len(runs),
                    "azure_output_caps_in_request_order": " / ".join(
                        str(r["output_cap"]) for r in runs
                    ),
                    "azure_selected_cap": selected["output_cap"],
                    "azure_selected_response_sha256": selected["response_sha256"],
                    "azure_prediction_sha256": sha(encoded(pred)),
                    **{f"azure_selected_{k}": selected[k] for k in USAGE},
                    "azure_all_reported_total_tokens": sum(
                        r["total_tokens"] for r in runs if r["total_tokens"] is not None
                    ),
                    "azure_attempts_without_token_totals": sum(
                        r["total_tokens"] is None for r in runs
                    ),
                }
            )
        except (ValueError, KeyError, OSError) as exc:
            raise ValueError(f"PMID {pmid}: {exc}") from exc
    summary = {
        "union_manifest_sha256": sha(MANIFEST.read_bytes()),
        "union_papers_by_gene": dict(Counter(p["gene"] for p in packets)),
        "canonical_azure_seal_sha256": sha(seal_file.read_bytes()) if sealed else None,
        "codex_lock_sha256": lock_shas,
        "requested": len(packets),
        "verified_codex_transcripts": len(packets),
        "complete_pairs": len(papers),
        "pending_pmids": pending,
        "recorded_azure_attempts": len(attempts),
        "attempt_statuses": dict(Counter(a["response_status"] for a in attempts)),
        "selected_azure_models": dict(Counter(r["azure_model"] for r in papers)),
        "selected_azure_efforts": dict(Counter(r["azure_effort"] for r in papers)),
        "paired_codex_effective_models": dict(
            Counter(r["codex_model"] for r in papers)
        ),
        "paired_codex_effective_efforts": dict(
            Counter(r["codex_effort"] for r in papers)
        ),
        "selected_azure_caps": dict(
            Counter(str(r["azure_selected_cap"]) for r in papers)
        ),
        "unselected_completed_azure_receipts": sum(
            a["response_status"] == "completed" and not a["selected"] for a in attempts
        ),
        "provider_incomplete_reasons": dict(
            Counter(a["incomplete_reason"] for a in attempts if a["incomplete_reason"])
        ),
        "output_caps": dict(Counter(str(a["output_cap"]) for a in attempts)),
        "cap_changes": {
            r["pmid"]: r["azure_output_caps_in_request_order"]
            for r in papers
            if len(set(r["azure_output_caps_in_request_order"].split(" / "))) > 1
        },
        "azure_all_observed_usage": totals(attempts),
        "azure_selected_usage": totals([a for a in attempts if a["selected"]]),
        "unused_valid_duplicate_count": sum(
            a["seal_disposition"] == "unused_valid_duplicate" for a in attempts
        ),
        "unused_valid_duplicate_azure_usage": totals(
            [a for a in attempts if a["seal_disposition"] == "unused_valid_duplicate"]
        ),
        "provider_incomplete_azure_usage": totals(
            [a for a in attempts if a["response_status"] == "incomplete"]
        ),
        "duplicate_billed_usd": None,
        "overlapping_identical_requests": sum(
            a["overlaps_earlier_identical_request"] for a in attempts
        ),
        "unused_overlapping_identical_requests": sum(
            a["overlaps_earlier_identical_request"] and not a["selected"]
            for a in attempts
        ),
        "azure_estimated_list_cost_usd": {
            "all_attempts": priced(attempts),
            "selected": priced([a for a in attempts if a["selected"]]),
            "all_unselected": priced([a for a in attempts if not a["selected"]]),
            "unused_valid_duplicates": priced(
                [
                    a
                    for a in attempts
                    if a["seal_disposition"] == "unused_valid_duplicate"
                ]
            ),
            "unused_overlapping_identical_requests": priced(
                [
                    a
                    for a in attempts
                    if a["overlaps_earlier_identical_request"] and not a["selected"]
                ]
            ),
            "provider_incomplete": priced(
                [a for a in attempts if a["response_status"] == "incomplete"]
            ),
        },
        "duplicate_cost_basis": {
            "source": PRICING_SOURCE,
            "as_of": "2026-11-30",
            "sku": "GlobalStandard",
            "currency": "USD",
            "per_million": {
                "ordinary_input": 8,
                "cache_read": 0.40,
                "default_30min_cache_write": 10,
                "opt_in_12h_cache_write": 20,
                "output_including_reasoning": 40,
            },
            "ordinary_input": "input_tokens minus cached_tokens minus cache_write_tokens",
            "interpretation": "Estimated public list cost for observed short-context usage. The request did not opt into a write TTL. Receipts report a cache-retention label, rather than an invoice meter. Both published write-rate scenarios are shown. Actual billed USD and account discounts are unavailable. Unused overlapping requests and unused valid duplicates are overlapping categories.",
        },
        "codex_cli_tokens_used_for_complete_pairs": sum(
            r["codex_cli_tokens_used"] for r in papers
        ),
        "interpretation": [
            "Parity covers the explicitly submitted user prompt only. Codex includes a runtime instruction envelope. Azure stores a pre-request digest rather than a provider echo of its user prompt.",
            "Codex model and effort come from the effective CLI header; the CLI token total is unsplit. Azure model, effort and usage come from each provider response; reasoning is a subset of output, and cached input is a subset of input.",
            "Attempts count locally recorded Responses API invocations, including validation failures. SDK-level transport retries are not individually receipted. A missing receipt is unknown; an explicit provider-returned zero is retained.",
            "Output caps are recorded in local request-file chronology. An increase after a filtered response does not establish that the old cap caused it. An accepted cached receipt may retain an earlier local validation error.",
        ],
    }
    return papers, attempts, summary


def main():
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument(
        "--check",
        action="store_true",
        help="Check available receipts in memory; never publish.",
    )
    options = args.parse_args()
    if not options.check and not seal():
        return 2
    papers, attempts, summary = audit()
    print(
        f"{summary['verified_codex_transcripts']} Codex transcripts verified; {len(papers)}/63 paired Azure results; {len(attempts)} recorded Azure attempts"
    )
    if options.check:
        return 0
    if summary["pending_pmids"]:
        print(
            "No files published. Pending PMIDs: " + ", ".join(summary["pending_pmids"])
        )
        return 2
    destination = HERE / "prompt_parity"
    with tempfile.TemporaryDirectory(dir=HERE) as scratch:
        work = Path(scratch)
        for name, rows in (("papers.csv", papers), ("azure_attempts.csv", attempts)):
            with (work / name).open("w", newline="", encoding="utf-8") as out:
                writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)
        summary["files_sha256"] = {
            f.name: sha(f.read_bytes()) for f in work.glob("*.csv")
        }
        (work / "summary.json").write_text(
            json.dumps(summary, indent=2, ensure_ascii=False) + "\n"
        )
        destination.mkdir(exist_ok=True)
        for name in ("papers.csv", "azure_attempts.csv", "summary.json"):
            (work / name).replace(destination / name)
    print(f"Published complete receipts to {destination}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
