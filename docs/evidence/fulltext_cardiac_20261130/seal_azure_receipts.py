"""Seal existing whole-paper Azure receipts without provider calls or adjudication.

The first valid provider receipt in request-start order wins, independent of
response arrival order and extracted values. The source, prompt and returned
settings must match. The original run directories are never modified.
"""

from __future__ import annotations

import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))
from benchmarks.codex_paper_eval.whole_paper import parse_response, render_prompt

MODEL = "gpt-6.2-astra"
EFFORT = "max"
MANIFEST = HERE / "manifest.union.json"
RUN = ROOT / "validation_runs/fulltext52/azure"


def digest(raw):
    return sha256(raw).hexdigest()


def encoded(value):
    return (json.dumps(value, indent=2, ensure_ascii=False) + "\n").encode()


def require(value, message):
    if not value:
        raise ValueError(message)


def choose(paper, receipt_dir):
    pmid, gene = paper["pmid"], paper["gene"]
    source_path = ROOT / paper["source"]
    source = source_path.read_bytes()
    source_info = {
        "path": paper["source"],
        "sha256": digest(source),
        "bytes": len(source),
    }
    require(
        paper["source_sha256"] == source_info["sha256"]
        and paper["source_bytes"] == len(source),
        f"{pmid}: source changed",
    )
    prompt_hash = digest(render_prompt(gene, pmid, source_path, source).encode())
    requests = sorted(
        receipt_dir.glob("attempt-*/request.json"),
        key=lambda p: (p.stat().st_mtime_ns, p.parent.name),
    )
    selected = None
    attempts = []
    for request_path in requests:
        request_raw = request_path.read_bytes()
        request = json.loads(request_raw)
        folder = request_path.parent
        require(
            request["source_sha256"] == paper["source_sha256"]
            and request["prompt_sha256"] == prompt_hash
            and request["requested_model"] == MODEL
            and request["reasoning_effort"] == EFFORT,
            f"{pmid}: unexpected request binding",
        )
        item = {
            "attempt_dir": folder.name,
            "request_mtime_ns": request_path.stat().st_mtime_ns,
            "request_sha256": digest(request_raw),
            "response_sha256": None,
            "valid": False,
            "selected": False,
        }
        response_path = folder / "response.json"
        if response_path.exists():
            response_raw = response_path.read_bytes()
            response = json.loads(response_raw)
            item["response_sha256"] = digest(response_raw)
            if response["status"] != "completed":
                item["status"] = "provider_" + response["status"]
            elif not (
                re.fullmatch(
                    re.escape(MODEL) + r"(?:-20\d\d-\d\d-\d\d)?",
                    response.get("model") or "",
                )
                and (response.get("reasoning") or {}).get("effort") == EFFORT
                and response.get("max_output_tokens") == request["max_output_tokens"]
                and response.get("tools") == []
                and response.get("store") is False
                and response.get("truncation") == "disabled"
                and response.get("previous_response_id") is None
                and all(
                    i["type"] in {"message", "reasoning"}
                    for i in response.get("output", [])
                )
            ):
                item["status"] = "unexpected_response_settings"
            else:
                text = "".join(
                    c["text"]
                    for i in response.get("output", [])
                    if i.get("type") == "message"
                    for c in i.get("content", [])
                    if c.get("type") == "output_text"
                )
                try:
                    parsed = parse_response(text, gene, pmid)
                except (TypeError, ValueError, KeyError):
                    item["status"] = "invalid_response_schema"
                else:
                    item.update(status="valid_completed", valid=True)
                    if selected is None:
                        item["selected"] = True
                        selected = {
                            **parsed,
                            "gene": gene,
                            "pmid": pmid,
                            "request_binding": request,
                            "model": response["model"],
                            "provider": "azure_openai_responses",
                            "response_id": response["id"],
                            "usage": response.get("usage"),
                            "source_files": [source_info],
                        }
        elif (folder / "error.json").exists():
            item["status"] = "terminal_error_without_response"
        else:
            item["status"] = "request_in_flight"
        attempts.append(item)
    return selected, attempts


def seal(manifest=MANIFEST, receipts=None, destination=None, check=False):
    receipts = receipts or RUN / "primary/receipts"
    destination = destination or RUN / "sealed_primary"
    raw_manifest = manifest.read_bytes()
    papers = json.loads(raw_manifest)["papers"]
    require(
        len(papers) == len({p["pmid"] for p in papers}), "Duplicate PMIDs in manifest"
    )
    prepared = {}
    evidence = {}
    waiting = []
    for paper in papers:
        pmid = paper["pmid"]
        result, attempts = choose(paper, receipts / pmid)
        if result is None or any(a["status"] == "request_in_flight" for a in attempts):
            waiting.append(pmid)
        if result is not None:
            prepared[pmid] = encoded(result)
        evidence[pmid] = {
            "gene": paper["gene"],
            "attempts": attempts,
            "prediction_sha256": digest(prepared[pmid]) if pmid in prepared else None,
        }
    lock = {
        "selection_rule": "Earliest-started valid receipt by request.json mtime_ns, then attempt directory filename; wait for all recorded requests to be terminal. Uses no reference labels, outcomes or adjudication.",
        "manifest_sha256": digest(raw_manifest),
        "papers": evidence,
    }
    print(
        f"{len(prepared)}/{len(papers)} have a valid response; {len(waiting)} pending completion or terminal receipts",
        flush=True,
    )
    if waiting:
        if not check:
            print("No canonical predictions published. Pending: " + ", ".join(waiting))
        return False
    if check:
        return True
    destination.parent.mkdir(exist_ok=True, parents=True)
    files = {f"{pmid}.json": raw for pmid, raw in prepared.items()}
    files["LOCK.json"] = encoded(lock)
    with TemporaryDirectory(dir=destination.parent) as scratch:
        staged = Path(scratch) / "bundle"
        staged.mkdir()
        for name, raw in files.items():
            (staged / name).write_bytes(raw)
        if not destination.exists():
            try:
                staged.rename(destination)
            except OSError:
                if not destination.is_dir():
                    raise
        require(
            set(p.name for p in destination.glob("*.json")) == set(files)
            and all(
                (destination / name).read_bytes() == raw for name, raw in files.items()
            ),
            "Existing canonical seal differs from current receipts",
        )
    print(
        f"Sealed {len(prepared)} predictions in {destination}: {digest(files['LOCK.json'])}"
    )
    return True


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check",
        action="store_true",
        help="Check raw receipts in memory and write nothing.",
    )
    args = parser.parse_args()
    complete = seal(check=args.check)
    raise SystemExit(0 if complete or args.check else 2)
