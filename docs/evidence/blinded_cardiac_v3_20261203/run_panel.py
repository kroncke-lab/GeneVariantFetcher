"""Run the locked, paired cardiac reader panel or replay its trusted exports offline."""

import argparse
import fcntl
import json
import os
import sys
import tempfile
import time
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))
os.environ.setdefault("LITELLM_LOCAL_MODEL_COST_MAP", "True")

from dotenv import load_dotenv
from openai import OpenAI

from benchmarks.codex_paper_eval import whole_paper_azure as azure
from utils.local_storage import recorded_storage_path

MANIFEST = HERE / "manifest.json"
RUN = REPO / "validation_runs/blinded_cardiac_v3_20261203"
RATES = HERE.parent / "fulltext_cardiac_effort_20261201/sol_rates.json"
ARMS = ("v2", "v3")
MODEL = "gpt-6.2-sol"
CAP = 32000
# The exact rendered empty packet in the December 2 pilot_manifest.json comparator.
V2_ANCHOR = "6c8d3a273b75450dbcf444647ee0da5c1aea8b182e64f3f4dc5284a16114eb9f"


def read(path):
    return json.loads(path.read_bytes())


def expected_binding(paper, arm):
    return {
        "source_sha256": paper["source_sha256"],
        "prompt_sha256": paper[f"{arm}_prompt_sha256"],
        "requested_model": MODEL,
        "deployment": MODEL,
        "reasoning_effort": "max",
        "max_output_tokens": CAP,
        "prompt_version": arm,
        **({"target_disease": paper["target_disease"]} if arm == "v3" else {}),
    }


def preflight():
    anchor = azure.render_reader_prompt(
        "GENE", "00000000", Path("DUMMY.md"), b"", prompt_version="v2"
    )
    if azure.sha(anchor.encode()) != V2_ANCHOR:
        raise ValueError("V2 differs from the frozen December 2 comparator")
    manifest = MANIFEST.read_bytes()
    papers = json.loads(manifest)["papers"]
    if (
        len(papers) != 16
        or len({str(p["pmid"]) for p in papers}) != 16
        or Counter(p["gene"] for p in papers)
        != Counter(dict.fromkeys(("KCNH2", "KCNQ1", "RYR2", "SCN5A"), 4))
    ):
        raise ValueError("Expected 16 distinct paper IDs, four per cardiac gene")
    # Blind ordering depends only on the publication ID. Alternate the leading arm
    # by ordered pair to balance possible cache/order effects.
    papers.sort(key=lambda p: azure.sha(f"panel-order-v1|{p['pmid']}".encode()))
    jobs = []
    for i, paper in enumerate(papers):
        source = recorded_storage_path(REPO / paper["source"])
        packet = source.read_bytes()
        if azure.sha(packet) != paper["source_sha256"]:
            raise ValueError(f"Changed packet: {paper['pmid']}")
        for arm in ARMS if i % 2 == 0 else reversed(ARMS):
            binding = expected_binding(paper, arm)
            prompt = azure.render_reader_prompt(
                paper["gene"],
                str(paper["pmid"]),
                source,
                packet,
                prompt_version=arm,
                target_disease=binding.get("target_disease"),
            )
            if azure.sha(prompt.encode()) != binding["prompt_sha256"]:
                raise ValueError(f"Changed {arm} prompt: {paper['pmid']}")
            jobs.append((arm, paper))
    return jobs, {
        "manifest_sha256": azure.sha(manifest),
        "rate_card_sha256": azure.sha(RATES.read_bytes()),
        "v2_anchor_sha256": V2_ANCHOR,
        "model": MODEL,
        "deployment": MODEL,
        "effort": "max",
        "max_output_tokens": CAP,
        "max_retries": 0,
        "schedule": [
            {"arm": a, "gene": p["gene"], "pmid": str(p["pmid"])} for a, p in jobs
        ],
    }


def cost(usage, rates):
    if not usage:
        return None
    inp, out = usage["input_tokens"], usage["output_tokens"]
    cached = (usage.get("input_tokens_details") or {}).get("cached_tokens") or 0
    tier = "long_meters" if inp >= rates["long_context_min_input_tokens"] else "meters"
    m = rates[tier]
    common = (
        cached * m["cache_read"]["usd_per_million"]
        + out * m["output"]["usd_per_million"]
    )
    return {
        "metered_usd": ((inp - cached) * m["input"]["usd_per_million"] + common) / 1e6,
        "fresh_cache_write_usd": (
            (inp - cached) * m["cache_write"]["usd_per_million"] + common
        )
        / 1e6,
    }


def receipt_paths(arm, paper):
    root = RUN / arm
    pmid = str(paper["pmid"])
    return root / f"{pmid}.json", root / "receipts" / pmid


def job_status(arm, paper, rates):
    saved, receipts = receipt_paths(arm, paper)
    attempts = list(receipts.glob("attempt-*/request.json"))
    entry = {
        "arm": arm,
        "gene": paper["gene"],
        "pmid": str(paper["pmid"]),
        "status": "unstarted",
        "attempts": len(attempts),
        "usage": None,
        "cost": None,
    }
    if len(attempts) > 1:
        raise ValueError(f"Attempt ceiling exceeded: {arm} {paper['pmid']}")
    if attempts:
        attempt = attempts[0].parent
        if read(attempts[0]) != expected_binding(paper, arm):
            raise ValueError(f"Unexpected request: {attempt}")
        entry["status"] = "attempt_without_terminal_receipt"
        if (attempt / "response.json").exists():
            raw = read(attempt / "response.json")
            entry.update(
                status="response_pending_validation",
                response_id=raw.get("id"),
                model=raw.get("model"),
                provider_status=raw.get("status"),
                usage=raw.get("usage"),
                cost=cost(raw.get("usage"), rates),
            )
        if (attempt / "error.json").exists():
            entry.update(status="failed", error=read(attempt / "error.json"))
    if saved.exists():
        azure.checked_resume(
            saved,
            receipts,
            expected_binding(paper, arm),
            paper["gene"],
            str(paper["pmid"]),
            prompt_version=arm,
        )
        entry["status"] = "complete"
    return entry


def infer(jobs, plan, workers):
    rates = read(RATES)
    states = {(a, str(p["pmid"])): job_status(a, p, rates) for a, p in jobs}

    def ledger():
        records = list(states.values())
        azure.save(
            RUN / "ledger.json",
            {
                **{k: v for k, v in plan.items() if k != "schedule"},
                "jobs": records,
                "attempts": sum(r["attempts"] for r in records),
                "costed_attempts": sum(r["cost"] is not None for r in records),
                "metered_usd": sum(
                    r["cost"]["metered_usd"] for r in records if r["cost"]
                ),
                "status_counts": dict(Counter(r["status"] for r in records)),
            },
        )

    ledger()
    load_dotenv(REPO / ".env")
    client = OpenAI(
        base_url=os.environ["AZURE_AI_API_BASE"],
        api_key=os.environ["AZURE_AI_API_KEY"],
        max_retries=0,
        timeout=1200,
    )

    def run(arm, paper):
        key = arm, str(paper["pmid"])
        prior = states[key]
        if prior["status"] in ("complete", "failed"):
            return prior
        # An interrupted accepted response can be rebuilt from its receipt. An
        # ambiguous or failed attempt can never dispatch an additional API call.
        params = SimpleNamespace(
            run_dir=RUN / arm,
            model=MODEL,
            deployment=MODEL,
            effort="max",
            max_output_tokens=CAP,
            prompt_version=arm,
            target_disease=None,
            guidance=None,
            contract=None,
            receipt_only=bool(prior["attempts"]),
            expected_prompt_sha256=paper[f"{arm}_prompt_sha256"],
        )
        started = time.monotonic()
        try:
            azure.extract(client, paper, params)
        except Exception as exc:
            item = job_status(arm, paper, rates)
            item.update(status="failed", failure_type=type(exc).__name__)
        else:
            item = job_status(arm, paper, rates)
        item["elapsed_seconds"] = round(time.monotonic() - started, 3)
        return item

    with client, ThreadPoolExecutor(workers) as pool:
        pending = {pool.submit(run, a, p): (a, str(p["pmid"])) for a, p in jobs}
        for future in as_completed(pending):
            key = pending[future]
            states[key] = future.result()
            ledger()
            print(*key, states[key]["status"], flush=True)
    return any(r["status"] != "complete" for r in states.values())


def export(jobs):
    from pipeline.whole_paper_adapter import (
        adapt_whole_paper_result,
        load_and_gate_gene,
    )
    from utils.gene_metadata import default_variantfeatures_db_path

    vf_db = default_variantfeatures_db_path()
    if vf_db is None or not vf_db.is_file():
        raise ValueError("Trusted export requires the local VariantFeatures database")
    groups = defaultdict(list)
    missing = []
    for arm, paper in jobs:
        saved, receipts = receipt_paths(arm, paper)
        pmid, gene = str(paper["pmid"]), paper["gene"]
        if not saved.is_file():
            missing.append({"arm": arm, "gene": gene, "pmid": pmid})
            continue
        result = read(saved)
        binding = expected_binding(paper, arm)
        if (
            result.get("provider") != "azure_openai_responses"
            or result.get("request_binding") != binding
        ):
            raise ValueError(f"Unexpected result: {saved}")
        azure.checked_resume(
            saved, receipts, binding, gene, pmid, prompt_version=arm, saved=result
        )
        source = recorded_storage_path(REPO / paper["source"])
        doc, audit = adapt_whole_paper_result(
            result, source_path=source, disease=paper["target_disease"]
        )
        groups[arm, gene].append((pmid, doc, audit, binding))
    fresh = Path(tempfile.mkdtemp(prefix="gated-", dir=RUN))
    staged = fresh / "trusted"
    staged.mkdir()
    summary = []
    gene_checks = []
    for (arm, gene), papers in groups.items():
        gated = load_and_gate_gene(
            gene, [p[1] for p in papers], fresh / arm / gene, vf_db=vf_db
        )
        if (
            not gated["idempotency"]["idempotent"]
            or not gated["trust_audit"]["all_masked_have_rules"]
        ):
            raise ValueError(f"Database integrity check failed: {arm} {gene}")
        gene_checks.append(
            {
                "arm": arm,
                "gene": gene,
                "database": str(gated["db_path"]),
                "idempotency": gated["idempotency"],
                "trust_audit": gated["trust_audit"],
            }
        )
        dest = staged / arm
        dest.mkdir(parents=True, exist_ok=True)
        for pmid, _, audit, binding in papers:
            rows = gated["post_trust_rows"][pmid]
            azure.save(
                dest / f"{pmid}.json",
                {
                    "gene": gene,
                    "pmid": pmid,
                    "variants": rows,
                    "adapter_audit": audit,
                    "trust_audit": gated["trust_audit"],
                    "request_binding": binding,
                },
            )
            summary.append(
                {"arm": arm, "gene": gene, "pmid": pmid, "trusted_rows": len(rows)}
            )
    status = {
        "db_directory": str(fresh),
        "gene_checks": gene_checks,
        "exported": summary,
        "missing": missing,
    }
    azure.save(staged / "status.json", status)
    # Publish the entire projection together; an old successful PMID must not
    # survive if a later verified replay lacks that paper.
    link = RUN / f".{fresh.name}-trusted"
    link.symlink_to(staged.relative_to(RUN), target_is_directory=True)
    link.replace(RUN / "trusted")
    azure.save(RUN / "export_status.json", status)
    print(f"Exported {len(summary)}/{len(jobs)} completed paper-arms", flush=True)
    return bool(missing)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("action", choices=("preflight", "infer", "export"))
    cli.add_argument("--workers", type=int, default=3, choices=range(1, 5))
    args = cli.parse_args()
    jobs, plan = preflight()
    if args.action == "preflight":
        print(
            f"Verified {len(jobs)} prompt hashes, 16 packets and frozen V2 comparator"
        )
        return False
    RUN.mkdir(parents=True, exist_ok=True)
    with (RUN / "panel.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        frozen = RUN / "run_plan.json"
        if frozen.exists() and read(frozen) != plan:
            raise ValueError("Run directory contains a different locked plan")
        if not frozen.exists():
            if args.action == "export" or any(
                item.name != "panel.lock" for item in RUN.iterdir()
            ):
                raise ValueError("Run directory lacks a matching plan")
            azure.save(frozen, plan)
        return (
            infer(jobs, plan, args.workers) if args.action == "infer" else export(jobs)
        )


if __name__ == "__main__":
    raise SystemExit(main())
