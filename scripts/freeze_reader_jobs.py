"""Freeze a JSONL reader manifest, its code and scoring dependencies without a model call.

Pass --dependencies to include additional repo-relative input paths, one per
line, optionally preceded by an older sha256sum digest. This builds a NEW
snapshot of current bytes. Keep old manifests with their runs.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))
os.environ.setdefault("LITELLM_LOCAL_MODEL_COST_MAP", "True")

from pipeline import whole_paper_runner as runner  # noqa: E402
from pipeline.reader_release import digest, release_path, release_record  # noqa: E402
from scripts.run_reader_jobs import DEFAULT_RATES, read_jobs  # noqa: E402


def dependencies(extra: list[Path]) -> dict[str, str]:
    names = {
        "scripts/run_reader_jobs.py",
        "scripts/score_reader_jobs.py",
        "benchmarks/carrier_holdout/v1.json",
        "scripts/freeze_reader_jobs.py",
        "scripts/build_reader_jobs.py",
        "docs/EXTRACTION_CONTRACT.md",
        "benchmarks/codex_paper_eval/run_eval.py",
        "benchmarks/codex_paper_eval/db_to_predictions.py",
        "benchmarks/codex_paper_eval/whole_paper.py",
        "benchmarks/codex_paper_eval/whole_paper_azure.py",
        "benchmarks/codex_paper_eval/phenotype_context.py",
        "benchmarks/codex_paper_eval/score_fulltext_panel.py",
    }
    for folder in ("config", "utils", "pipeline", "harvesting", "cli"):
        names.update(
            str(path.relative_to(REPO)) for path in (REPO / folder).rglob("*.py")
        )
    for path in extra:
        for line in path.read_text().splitlines():
            if not line.strip() or line.startswith("#"):
                continue
            name = re.sub(r"^[0-9a-fA-F]{64}\s+\*?", "", line).strip()
            if not name or Path(name).is_absolute() or ".." in Path(name).parts:
                raise ValueError(f"Expected a checkout-relative dependency: {name}")
            names.add(name)
    return {name: digest(REPO / name) for name in sorted(names)}


def freeze(
    path: Path,
    version: str,
    files: dict,
    *,
    model: str = "gpt-6.2-sol",
    effort: str = "max",
    rates: Path = DEFAULT_RATES,
    limit: int = 350_000,
    carrier_holdout: bool = False,
) -> dict:
    from utils.carrier_holdout import verify_panel

    jobs = read_jobs(path)
    verify_panel(jobs, test=carrier_holdout)
    plan = runner.prepare_jobs(jobs, prompt_version=version)
    if carrier_holdout and any(j["input_tokens"] > limit for j in plan):
        raise ValueError("Complete holdout exceeds the selected input limit")
    if not plan:
        raise ValueError("No jobs to freeze")
    settings = dict(
        model=model,
        effort=effort,
        prompt_version=version,
        max_input_tokens=limit,
        rates_sha256=digest(rates),
    )
    release = release_record(path, plan, settings, files)
    with release_path(path).open("x", encoding="utf-8") as stream:
        json.dump(release, stream, indent=2, sort_keys=True)
        stream.write("\n")
    return {
        "jobs": len(plan),
        "held": sum(j["input_tokens"] > limit for j in plan),
        "tokens": sum(j["input_tokens"] for j in plan),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("jobs", type=Path)
    parser.add_argument("--prompt-version", default="v1")
    parser.add_argument("--dependencies", action="append", type=Path, default=[])
    parser.add_argument("--model", default="gpt-6.2-sol")
    parser.add_argument("--effort", default="max")
    parser.add_argument("--max-input-tokens", type=int, default=350_000)
    parser.add_argument("--rates", type=Path, default=DEFAULT_RATES)
    parser.add_argument(
        "--carrier-holdout",
        action="store_true",
        help="Freeze only the complete reserved evaluation.",
    )
    args = parser.parse_args()
    print(
        json.dumps(
            freeze(
                args.jobs,
                args.prompt_version,
                dependencies(args.dependencies),
                model=args.model,
                effort=args.effort,
                rates=args.rates,
                carrier_holdout=args.carrier_holdout,
                limit=args.max_input_tokens,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
