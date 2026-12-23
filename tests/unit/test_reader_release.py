"""Ensure a locked reader list fails before any provider call."""

import json
import pytest
from pipeline.reader_release import digest, release_path, release_record, verify_release


def test_missing_lock_opt_in(tmp_path):
    path = tmp_path / "file.jsonl"
    verify_release(path, [], {})
    with pytest.raises(ValueError, match="Missing"):
        verify_release(path, [], {}, require=True)


@pytest.mark.parametrize(
    "change", ["settings", "dependencies", "requests", "jobs", "path"]
)
def test_check_release(tmp_path, change):
    path = tmp_path / "file.jsonl"
    path.write_text("input\n")
    evaluator = tmp_path / "scorer.py"
    evaluator.write_text("rule")
    plan = [
        dict(
            pmid="1",
            gene="A",
            input_tokens=1,
            source_sha256="source",
            prompt_sha256="p",
        )
    ]
    config = {"prompt_version": "v1", "effort": "max"}
    freeze = release_record(path, plan, config, {"scorer.py": digest(evaluator)})
    release_path(path).write_text(json.dumps(freeze))
    verify_release(path, plan, config, root=tmp_path)
    if change == "dependencies":
        evaluator.write_text("new rule")
    elif change == "settings":
        config["effort"] = "low"
    elif change == "requests":
        plan[0]["prompt_sha256"] = "another"
    elif change == "jobs":
        path.write_text("different input\n")
    else:
        freeze["dependencies"] = {"../scorer.py": "bad"}
        release_path(path).write_text(json.dumps(freeze))
    with pytest.raises(ValueError):
        verify_release(path, plan, config, root=tmp_path)
