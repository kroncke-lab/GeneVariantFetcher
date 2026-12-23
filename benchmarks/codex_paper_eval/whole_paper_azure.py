"""Read frozen full-text packets via Azure Responses, one independent call per PMID.

Run from the checkout with python -m benchmarks.codex_paper_eval.whole_paper_azure.
A failed or incomplete response stays in receipts and is never scored as an empty paper.
"""

import argparse
import fcntl
import hashlib
import json
import os
import re
import tempfile
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

from dotenv import load_dotenv
from openai import OpenAI
from openai.types.responses import Response

from utils.local_storage import recorded_storage_path
from . import structured_azure
from .whole_paper import (
    CLINICAL_VERSIONS,
    GUIDANCE,
    GUIDANCE_V2,
    PROMPT_GUIDANCE,
    REPO,
    parse_response,
    render_prompt,
    requested_disease,
)


def sha(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def save(path: Path, value: dict) -> None:
    with tempfile.NamedTemporaryFile("w", dir=path.parent, delete=False) as handle:
        json.dump(value, handle, ensure_ascii=False, indent=2)
        handle.write("\n")
        pending = Path(handle.name)
    pending.replace(path)


def validate_response(
    response,
    gene: str,
    pmid: str,
    model: str,
    effort: str,
    *,
    prompt_version: str = "v1",
    target_disease: str | None = None,
    structured: bool = False,
) -> dict:
    if response.status != "completed":
        raise ValueError(f"incomplete response ({response.status})")
    if not re.fullmatch(
        re.escape(model) + r"(?:-20\d{2}-\d{2}-\d{2})?", response.model
    ):
        raise ValueError(f"unexpected served model {response.model}")
    if getattr(response.reasoning, "effort", None) != effort:
        raise ValueError("returned reasoning effort differs from request")
    parser = structured_azure.decode if structured else parse_response
    return parser(
        response.output_text,
        gene,
        pmid,
        prompt_version=prompt_version,
        target_disease=target_disease,
    )


def checked_resume(
    output, receipts, binding, gene, pmid, *, prompt_version: str = "v1", saved=None
):
    if saved is None:
        saved = json.loads(output.read_text())
    if saved.get("request_binding") != binding:
        raise ValueError(f"{pmid}: existing result used a different request")
    for file in receipts.glob("attempt-*/response.json"):
        raw = json.loads(file.read_text())
        if raw.get("id") != saved.get("response_id"):
            continue
        if json.loads((file.parent / "request.json").read_text()) != binding:
            raise ValueError(f"{pmid}: original request binding differs")
        if (raw.get("reasoning") or {}).get("effort") != binding["reasoning_effort"]:
            raise ValueError(
                f"{pmid}: completed response used a different reasoning effort"
            )
        if not re.fullmatch(
            re.escape(binding["requested_model"]) + r"(?:-20\d{2}-\d{2}-\d{2})?",
            raw.get("model") or "",
        ):
            raise ValueError(f"{pmid}: completed response used a different model")
        text = "".join(
            content["text"]
            for item in raw.get("output", [])
            if item.get("type") == "message"
            for content in item.get("content", [])
            if content.get("type") == "output_text"
        )
        parser = (
            structured_azure.decode
            if "wire_schema_sha256" in binding
            else parse_response
        )
        expected = parser(
            text,
            gene,
            pmid,
            prompt_version=prompt_version,
            target_disease=binding.get("target_disease"),
        )
        if (
            raw.get("status") != "completed"
            or raw.get("model") != saved.get("model")
            or (prompt_version == "v3" and raw.get("usage") != saved.get("usage"))
            or any(saved.get(key) != value for key, value in expected.items())
        ):
            raise ValueError(
                f"{pmid}: saved result differs from its completed response"
            )
        return "resumed"
    raise ValueError(f"{pmid}: missing original response receipt")


def extract(client, paper, args):
    gene, pmid = paper["gene"], str(paper["pmid"])
    if not pmid.isascii() or not pmid.isdigit():
        raise ValueError("Expected a numeric PMID")
    receipts = args.run_dir / "receipts" / pmid
    receipts.mkdir(exist_ok=True, parents=True)
    with (receipts / "lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        return extract_locked(client, paper, args, gene, pmid, receipts)


def render_reader_prompt(
    gene,
    pmid,
    source,
    raw,
    *,
    prompt_version,
    target_disease=None,
    structured_output=False,
    guidance=None,
    contract=None,
):
    if structured_output:
        if guidance is None:
            guidance = (
                GUIDANCE
                if prompt_version == "v1"
                else PROMPT_GUIDANCE[prompt_version]
                if prompt_version in CLINICAL_VERSIONS
                else GUIDANCE_V2
            )
        wire_guidance = {
            "v1": structured_azure.WIRE_GUIDANCE,
            "v2": structured_azure.WIRE_GUIDANCE_V2,
            **dict.fromkeys(CLINICAL_VERSIONS, structured_azure.WIRE_GUIDANCE_V2),
            "v2_clinical_comprehensive": structured_azure.WIRE_GUIDANCE_V2_COMPREHENSIVE,
            "v3": structured_azure.WIRE_GUIDANCE_V3,
        }
        guidance += wire_guidance[prompt_version]
    return render_prompt(
        gene,
        pmid,
        source,
        raw,
        guidance=guidance,
        contract=contract,
        prompt_version=prompt_version,
        target_disease=target_disease,
    )


def extract_locked(client, paper, args, gene, pmid, receipts):
    source = recorded_storage_path(REPO / paper["source"])
    raw = source.read_bytes()
    if sha(raw) != paper["source_sha256"]:
        raise ValueError(f"{pmid}: source digest mismatch")
    prompt_version = getattr(args, "prompt_version", "v1")
    disease = requested_disease(
        paper, prompt_version, getattr(args, "target_disease", None)
    )
    structured = getattr(args, "structured_output", False)
    prompt = render_reader_prompt(
        gene,
        pmid,
        source,
        raw,
        prompt_version=prompt_version,
        target_disease=disease,
        structured_output=structured,
        guidance=args.guidance,
        contract=args.contract,
    )
    binding = {
        "source_sha256": sha(raw),
        "prompt_sha256": sha(prompt.encode()),
        "requested_model": args.model,
        "deployment": args.deployment or args.model,
        "reasoning_effort": args.effort,
        "max_output_tokens": args.max_output_tokens,
    }
    frozen_prompt = getattr(args, "expected_prompt_sha256", None)
    if frozen_prompt is not None and binding["prompt_sha256"] != frozen_prompt:
        raise ValueError(f"{pmid}: rendered prompt differs from the frozen request")
    if prompt_version != "v1":
        binding["prompt_version"] = prompt_version
    if disease:
        binding["target_disease"] = disease.strip()
    if structured:
        schema = structured_azure.FORMATS[prompt_version]
        binding["wire_schema_sha256"] = sha(json.dumps(schema, sort_keys=True).encode())
    output = args.run_dir / f"{pmid}.json"
    if output.is_file():
        return checked_resume(
            output, receipts, binding, gene, pmid, prompt_version=prompt_version
        )
    # A response can have reached disk just before interruption or an older
    # parser may have rejected a valid structured locator. Revalidate its bytes.
    accepted = []
    for file in receipts.glob("attempt-*/response.json"):
        if json.loads((file.parent / "request.json").read_text()) != binding:
            continue
        try:
            cached = Response.model_validate_json(file.read_bytes())
            parsed = validate_response(
                cached,
                gene,
                pmid,
                args.model,
                args.effort,
                prompt_version=prompt_version,
                target_disease=disease,
                structured=structured,
            )
        except ValueError:
            continue
        accepted.append((cached, parsed))
    if len(accepted) > 1:
        raise ValueError(f"{pmid}: multiple completed receipts match the same request")
    if accepted:
        response, result = accepted[0]
    else:
        if getattr(args, "receipt_only", False):
            raise ValueError(
                f"{pmid}: no valid completed response in existing attempts"
            )
        response, result = request_paper(
            client, prompt, binding, receipts, gene, pmid, args
        )
    result.update(
        gene=gene,
        pmid=pmid,
        request_binding=binding,
        model=response.model,
        provider="azure_openai_responses",
        response_id=response.id,
        usage=response.usage.model_dump() if response.usage else None,
        source_files=[
            {
                "path": paper["source"],
                "sha256": binding["source_sha256"],
                "bytes": len(raw),
            }
        ],
    )
    save(output, result)
    return f"{len(result['variants'])} variants"


def request_paper(client, prompt, binding, receipts, gene, pmid, args):
    # Retain failed attempts, including the provider's incomplete_details, for audit.
    attempt = Path(tempfile.mkdtemp(prefix="attempt-", dir=receipts))
    save(attempt / "request.json", binding)
    try:
        response = client.responses.create(
            model=binding["deployment"],
            input=prompt,
            reasoning={"effort": args.effort},
            store=False,
            truncation="disabled",
            max_output_tokens=args.max_output_tokens,
            **(
                {
                    "text": {
                        "format": structured_azure.FORMATS[
                            binding.get("prompt_version", "v1")
                        ]
                    }
                }
                if "wire_schema_sha256" in binding
                else {}
            ),
        )
        save(attempt / "response.json", response.model_dump(mode="json"))
        prompt_version = getattr(args, "prompt_version", "v1")
        result = validate_response(
            response,
            gene,
            pmid,
            args.model,
            args.effort,
            prompt_version=prompt_version,
            target_disease=binding.get("target_disease"),
            structured="wire_schema_sha256" in binding,
        )
    except Exception as exc:
        # Provider error text may contain submitted paper data. Record only identifiers.
        save(
            attempt / "error.json",
            {
                "error_type": type(exc).__name__,
                "status_code": getattr(exc, "status_code", None),
                "code": getattr(exc, "code", None),
                "request_id": getattr(exc, "request_id", None),
                "validation": str(exc) if isinstance(exc, ValueError) else None,
            },
        )
        raise
    return response, result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("run_dir", type=Path)
    parser.add_argument("--model", default="gpt-6.2-astra")
    parser.add_argument(
        "--deployment", help="Azure deployment alias when different from model name"
    )
    parser.add_argument("--effort", default="max")
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--max-output-tokens", type=int, default=32000)
    parser.add_argument(
        "--guidance-file",
        type=Path,
        help="Optional extraction instructions for a separately labelled endpoint",
    )
    parser.add_argument(
        "--contract-file",
        type=Path,
        help="Alternate evidence contract for a separately labelled diagnostic",
    )
    parser.add_argument(
        "--prompt-version",
        choices=PROMPT_GUIDANCE,
        default="v1",
        help="v1 matches frozen 150-paper hashes; v2 enforces enum fields; v3 captures endpoint-specific clinical evidence",
    )
    parser.add_argument(
        "--target-disease",
        help="Clinical endpoint label for v3 (also accepted per manifest paper)",
    )
    parser.add_argument(
        "--structured-output",
        action="store_true",
        help="Request the matching typed wire schema",
    )
    args = parser.parse_args()
    args.contract = (
        args.contract_file.read_text(encoding="utf-8") if args.contract_file else None
    )
    args.guidance = (
        args.guidance_file.read_text(encoding="utf-8") if args.guidance_file else None
    )
    papers = json.loads(args.manifest.read_text())["papers"]
    if len({str(p["pmid"]) for p in papers}) != len(papers):
        parser.error("manifest requires one target per unique PMID")
    try:
        for paper in papers:
            requested_disease(paper, args.prompt_version, args.target_disease)
    except ValueError as exc:
        parser.error(str(exc))
    args.run_dir.mkdir(exist_ok=True, parents=True)
    if (args.run_dir / "LOCK.json").exists():
        parser.error("run directory is locked")
    load_dotenv(REPO / ".env")
    client = OpenAI(
        base_url=os.environ["AZURE_AI_API_BASE"],
        api_key=os.environ["AZURE_AI_API_KEY"],
        timeout=1200,
        max_retries=2,
    )
    failures = []
    with ThreadPoolExecutor(args.workers) as pool:
        futures = {pool.submit(extract, client, paper, args): paper for paper in papers}
        for future in as_completed(futures):
            pmid = futures[future]["pmid"]
            try:
                print(pmid, future.result(), flush=True)
            except Exception as exc:
                failures.append(pmid)
                print(pmid, type(exc).__name__, flush=True)
    return bool(failures)


if __name__ == "__main__":
    raise SystemExit(main())
