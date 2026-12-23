"""Create and verify a sidecar for a whole-paper reader job list, offline.

The sidecar records hashes of the evaluation code as well as the rendered
prompts. A change to the scoring rules can otherwise go unnoticed when
reusing responses. This detects accidental drift, not malicious tampering.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

from pipeline.whole_paper_runner import REPO


def digest(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def release_path(jobs: Path) -> Path:
    return jobs.with_name(jobs.name + ".freeze.json")


def release_record(jobs: Path, plan: list[dict], settings: dict, files: dict) -> dict:
    return {
        "schema": 1,
        "job_list_sha256": digest(jobs),
        "parameters": settings,
        "dependencies": files,
        "requests": [
            {
                k: item[k]
                for k in (
                    "gene",
                    "pmid",
                    "source_sha256",
                    "prompt_sha256",
                    "input_tokens",
                )
            }
            for item in plan
        ],
    }


def verify_release(
    jobs: Path,
    plan: list[dict],
    settings: dict,
    *,
    require: bool = False,
    root: Path = REPO,
) -> None:
    """Fail before client creation on a changed sidecar, plan or dependency."""
    path = release_path(jobs)
    if not path.exists():
        if require:
            raise ValueError(f"Missing frozen job manifest: {path}")
        return
    saved = json.loads(path.read_text(encoding="utf-8"))
    listed = saved.get("dependencies")
    if not isinstance(listed, dict) or not listed:
        raise ValueError(f"Incomplete dependency manifest: {path}")
    changed = []
    for name, expected in listed.items():
        if not name or Path(name).is_absolute() or ".." in Path(name).parts:
            raise ValueError(f"Expected a checkout-relative dependency: {name}")
        source = root / name
        if not source.is_file() or digest(source) != expected:
            changed.append(name)
    if changed:
        raise ValueError(f"Frozen dependencies changed: {', '.join(changed)}")
    current = release_record(jobs, plan, settings, listed)
    fields = [key for key, value in current.items() if saved.get(key) != value]
    if fields:
        raise ValueError(f"Frozen job manifest differs: {', '.join(fields)}")
