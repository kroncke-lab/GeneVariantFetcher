"""Post hoc test of enforced serialization on the four observed catalog validation failures."""

from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
import json
import os
from pathlib import Path
import sys

from dotenv import load_dotenv
from openai import OpenAI
from openai.types.responses import Response

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))
from benchmarks.codex_paper_eval import whole_paper_azure as az
from benchmarks.codex_paper_eval.structured_azure import decode, FORMAT, WIRE_GUIDANCE

JOBS = (
    ("full", "low", "15840476"),
    ("full", "low", "28404607"),
    ("full", "medium", "28404607"),
    ("trim", "medium", "32893267"),
)


def read(path):
    return json.loads(path.read_bytes())


def run(client, kind, effort, pid):
    manifest = "trim_manifest.json" if kind == "trim" else "all150.json"
    p = next(r for r in read(HERE / manifest)["papers"] if r["pmid"] == pid)
    source = ROOT / p["source"]
    body = source.read_bytes()
    assert sha256(body).hexdigest() == p["source_sha256"]
    original = az.render_prompt(p["gene"], pid, source, body)
    assert sha256(original.encode()).hexdigest() == p["prompt_sha256"]
    prompt = original + "\n" + WIRE_GUIDANCE
    folder = (
        ROOT / "validation_runs/fulltext_effort150/typed_fallback" / kind / effort / pid
    )
    folder.mkdir(parents=True, exist_ok=True)
    binding = dict(
        model="gpt-6.2-astra",
        effort=effort,
        gene=p["gene"],
        pmid=pid,
        original=p["prompt_sha256"],
        prompt_sha256=az.sha(prompt.encode()),
        schema_sha256=az.sha(json.dumps(FORMAT, sort_keys=True).encode()),
    )
    if (folder / "request.json").exists() and read(folder / "request.json") != binding:
        raise ValueError("Typed request changed")
    az.save(folder / "request.json", binding)
    for cap in [32000, 96000]:
        path = folder / f"response-{cap}.json"
        if not path.exists():
            resp = client.responses.create(
                model=binding["model"],
                input=prompt,
                text={"format": FORMAT},
                reasoning={"effort": effort},
                max_output_tokens=cap,
                store=False,
                truncation="disabled",
            )
            az.save(path, resp.model_dump(mode="json", by_alias=True))
        resp = Response.model_validate(read(path), by_alias=True, by_name=True)
        if (
            resp.status == "incomplete"
            and resp.incomplete_details.reason == "max_output_tokens"
            and cap == 32000
        ):
            continue
        assert (
            resp.model.startswith(binding["model"])
            and resp.reasoning.effort == effort
            and resp.status == "completed"
        )
        result = decode(resp.output_text, p["gene"], pid)
        az.save(folder / "parsed.json", result)
        return len(result["variants"])
    raise ValueError("No completed response")


def main():
    load_dotenv(ROOT / ".env")
    c = OpenAI(
        base_url=os.environ["AZURE_AI_API_BASE"],
        api_key=os.environ["AZURE_AI_API_KEY"],
        timeout=1200,
        max_retries=2,
    )
    errors = []
    with ThreadPoolExecutor(4) as pool:
        futures = {pool.submit(run, c, *j): j for j in JOBS}
        for f in as_completed(futures):
            try:
                print(futures[f], f.result(), flush=True)
            except Exception as exc:
                print(futures[f], type(exc).__name__, str(exc)[:320], flush=True)
                errors.append(futures[f])
    return bool(errors)


if __name__ == "__main__":
    raise SystemExit(main())
