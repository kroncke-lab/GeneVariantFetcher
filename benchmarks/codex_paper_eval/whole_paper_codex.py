"""Run an independent Codex reader over hash-locked, full-text paper packets.

Run from the repository root with
`python -m benchmarks.codex_paper_eval.whole_paper_codex --help`.
The caller supplies the binary, model and effort. The reader receives only
the shared prompt and one frozen source per turn.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import fcntl
import hashlib
import json
import re
import subprocess
import tempfile
from pathlib import Path

from utils.local_storage import recorded_storage_path
from .whole_paper import (
    PROMPT_GUIDANCE,
    REPO,
    parse_response,
    render_prompt,
    requested_disease,
)


def digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def write_json(path: Path, value: dict) -> None:
    with tempfile.NamedTemporaryFile(
        mode="w", encoding="utf-8", dir=path.parent, delete=False
    ) as handle:
        json.dump(value, handle, indent=2, ensure_ascii=False)
        handle.write("\n")
    Path(handle.name).replace(path)


def codex_args(binary: str, model: str, effort: str) -> list[str]:
    return [
        binary,
        "exec",
        "--ephemeral",
        "--ignore-user-config",
        "--ignore-rules",
        "--skip-git-repo-check",
        "-s",
        "read-only",
        "--color",
        "never",
        "-m",
        model,
        "-c",
        f"model_reasoning_effort={json.dumps(effort)}",
        "-c",
        "project_doc_max_bytes=0",
        "-c",
        'web_search="disabled"',
        "--disable",
        "apps",
        "--disable",
        "shell_tool",
        "--disable",
        "unified_exec",
        "--disable",
        "browser_use",
        "--disable",
        "multi_agent",
    ]


def verify_runtime(args: list[str], model: str, effort: str, output: Path) -> dict:
    """Non-JSON CLI output reports effective model and effort after configuration."""
    with tempfile.TemporaryDirectory(dir=output) as workdir:
        result = subprocess.run(
            [*args, "-C", workdir, "-"],
            input="Reply with the word ready. Use no tools.",
            text=True,
            capture_output=True,
            timeout=120,
        )
    header = result.stderr.partition("\nuser\n")[0]
    probe = {
        "exit_code": result.returncode,
        "header": header,
        "reply": result.stdout.strip(),
    }
    write_json(output / "runtime_probe.json", probe)
    if (
        result.returncode
        or not re.search(rf"^model: {re.escape(model)}$", header, re.M)
        or not re.search(rf"^reasoning effort: {re.escape(effort)}$", header, re.M)
        or result.stdout.strip().lower().rstrip(".") != "ready"
    ):
        raise ValueError(
            f"Effective CLI settings or probe failed. See {output / 'runtime_probe.json'}"
        )
    return {"model": model, "reasoning_effort": effort, "cli_header": header}


def read_response(trace: Path) -> tuple[str, dict]:
    """Reject failed turns and unexpected item types, including reads and tool calls."""
    final, thread, usage = None, None, None
    for line in trace.read_text(encoding="utf-8").splitlines():
        event = json.loads(line)
        if not isinstance(event, dict):
            raise ValueError("Expected a CLI event object")
        kind = event["type"]
        if kind == "thread.started":
            thread = event["thread_id"]
        elif kind in ("item.started", "item.updated", "item.completed"):
            item = event["item"]
            if item["type"] not in ("agent_message", "reasoning"):
                raise ValueError(f"Blinding check rejected {item['type']} item")
            if kind == "item.completed" and item["type"] == "agent_message":
                final = item["text"]
        elif kind == "turn.completed":
            usage = event["usage"]
        elif kind != "turn.started":
            raise ValueError(f"Unexpected CLI event {kind}")
    if not final or not thread or usage is None:
        raise ValueError("Incomplete standalone CLI turn")
    return final, {"session": thread, "usage": usage}


def run_paper(
    paper: dict, args: argparse.Namespace, command: list[str], probe: dict
) -> str:
    gene, pmid = paper["gene"], str(paper["pmid"])
    source = recorded_storage_path(REPO / paper["source"])
    if not source.resolve().is_relative_to(args.source_root.resolve()):
        raise ValueError(f"{pmid} source lies outside the permitted source directory")
    raw = source.read_bytes()
    source_hash = digest(raw)
    if source_hash != paper["source_sha256"]:
        raise ValueError(f"{pmid} frozen source digest mismatch")
    version = getattr(args, "prompt_version", "v1")
    disease = requested_disease(paper, version, getattr(args, "target_disease", None))
    prompt = render_prompt(
        gene, pmid, source, raw, prompt_version=version, target_disease=disease
    )
    request = {
        "gene": gene,
        "pmid": pmid,
        "source": paper["source"],
        "source_sha256": source_hash,
        "source_bytes": len(raw),
        "prompt_sha256": digest(prompt.encode("utf-8")),
        "model": args.model,
        "reasoning_effort": args.effort,
    }
    if version != "v1":
        request["prompt_version"] = version
    if disease:
        request["target_disease"] = disease.strip()
    work = args.output / "runtime" / pmid
    work.mkdir(parents=True, exist_ok=True)
    dest = args.output / f"{pmid}.json"
    with (work / "lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        if dest.exists():
            existing = json.loads(dest.read_text(encoding="utf-8"))
            provenance = existing.get("run_provenance", {})
            if provenance.get("request") != request:
                raise ValueError(
                    f"{pmid} existing prediction belongs to a different request"
                )
            trace = work / provenance["attempt"] / "events.jsonl"
            if digest(trace.read_bytes()) != provenance["events_sha256"]:
                raise ValueError(
                    f"{pmid} saved event trace differs from the completed turn"
                )
            original, _ = read_response(trace)
            expected = parse_response(
                original, gene, pmid, prompt_version=version, target_disease=disease
            )
            if any(existing.get(key) != value for key, value in expected.items()):
                raise ValueError(
                    f"{pmid} saved prediction differs from its raw response"
                )
            if "source_sha256" not in existing:
                existing["source_sha256"] = source_hash
                write_json(dest, existing)
            elif existing["source_sha256"] != source_hash:
                raise ValueError(
                    f"{pmid} saved prediction has a different source digest"
                )
            return f"{pmid} resumed from matching completed response"
        attempt = Path(tempfile.mkdtemp(prefix="attempt-", dir=work))
        write_json(attempt / "request.json", request)
        trace = attempt / "events.jsonl"
        try:
            with (
                tempfile.TemporaryDirectory(dir=attempt) as isolated,
                trace.open("wb") as events,
                (attempt / "stderr.log").open("wb") as errors,
            ):
                proc = subprocess.run(
                    [*command, "--json", "-C", isolated, "-"],
                    input=prompt.encode("utf-8"),
                    stdout=events,
                    stderr=errors,
                    timeout=args.timeout,
                )
            if proc.returncode:
                raise ValueError(f"CLI exit {proc.returncode}")
            response, turn = read_response(trace)
            result = parse_response(
                response, gene, pmid, prompt_version=version, target_disease=disease
            )
            result["source_sha256"] = source_hash
            result["run_provenance"] = {
                "request": request,
                "runtime_probe": probe,
                **turn,
                "attempt": attempt.name,
                "response_sha256": digest(response.encode("utf-8")),
                "events_sha256": digest(trace.read_bytes()),
            }
            result["completion_status"] = "whole_packet_response"
            write_json(dest, result)
        except (
            OSError,
            ValueError,
            KeyError,
            TypeError,
            subprocess.TimeoutExpired,
        ) as error:
            write_json(
                attempt / "failure.json", {"request": request, "error": str(error)}
            )
            raise
    return f"{pmid} returned {len(result['variants'])} variants"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--source-root", type=Path, default=REPO / "corpus")
    parser.add_argument("--cli", default="codex")
    parser.add_argument("--model", required=True)
    parser.add_argument("--effort", required=True)
    parser.add_argument("--prompt-version", choices=PROMPT_GUIDANCE, default="v1")
    parser.add_argument("--target-disease", help="Clinical endpoint label for v3")
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--timeout", type=int, default=3600, help="Seconds per paper")
    args = parser.parse_args()
    manifest_bytes = args.manifest.read_bytes()
    papers = json.loads(manifest_bytes)["papers"]
    pmids = [str(paper["pmid"]) for paper in papers]
    if len(set(pmids)) != len(pmids) or not all(
        re.fullmatch(r"[0-9]+", pmid) for pmid in pmids
    ):
        parser.error("Expected distinct numeric PMIDs")
    if not papers or args.workers < 1 or args.timeout < 1:
        parser.error("Supply a non-empty manifest and positive workers/timeout")
    try:
        for paper in papers:
            requested_disease(paper, args.prompt_version, args.target_disease)
    except ValueError as exc:
        parser.error(str(exc))
    args.output.mkdir(parents=True, exist_ok=True)
    command = codex_args(args.cli, args.model, args.effort)
    probe = verify_runtime(command, args.model, args.effort, args.output)
    failures = {}
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(run_paper, p, args, command, probe): p for p in papers}
        for future in concurrent.futures.as_completed(futures):
            pmid = str(futures[future]["pmid"])
            try:
                print(future.result(), flush=True)
            except (
                OSError,
                ValueError,
                KeyError,
                TypeError,
                subprocess.TimeoutExpired,
            ) as error:
                failures[pmid] = str(error)
                print(f"{pmid} failed: {error}", flush=True)
    write_json(
        args.output / "run_status.json",
        {
            "manifest_sha256": digest(manifest_bytes),
            "requested": len(papers),
            "completed": len(papers) - len(failures),
            "failures": failures,
        },
    )
    return int(bool(failures))


if __name__ == "__main__":
    raise SystemExit(main())
