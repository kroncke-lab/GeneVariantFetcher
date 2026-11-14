"""Building the dashboard never syncs live review gold unless asked to.

The default ``--score`` step shells out to run_recall_suite.py, whose own
default syncs Azure review gold (a network call that rewrites the local gold
cache) whenever GVF_REVIEW_GOLD_TOKEN is set. A reporting command keeps that
side effect behind an explicit flag.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

import cli.dashboard as dashboard


def _capture_scorer(monkeypatch) -> list[list[str]]:
    commands: list[list[str]] = []

    def fake_run(cmd, capture_output, text, timeout):
        commands.append(cmd)
        out = Path(cmd[cmd.index("--outdir") + 1])
        (out / "summary.json").write_text(json.dumps({"gene_results": []}))

    monkeypatch.setattr(dashboard.subprocess, "run", fake_run)
    return commands


@pytest.mark.parametrize("opt_in, mode", [(False, "off"), (True, "auto")])
def test_score_genes_sets_the_review_gold_sync_mode(
    tmp_path, monkeypatch, opt_in, mode
):
    db = tmp_path / "KCNH2.db"
    db.write_bytes(b"")
    commands = _capture_scorer(monkeypatch)

    dashboard.score_genes(["KCNH2"], {"KCNH2": db}, review_gold_sync=opt_in)

    (cmd,) = commands
    assert cmd[cmd.index("--review-gold-sync") + 1] == mode


def test_dashboard_command_defaults_to_no_sync(tmp_path, monkeypatch):
    from typer.testing import CliRunner

    import cli

    seen: dict = {}

    def fake_generate(**kwargs):
        seen.update(kwargs)
        return {"genes": 0, "paper_pages": 0}

    monkeypatch.setattr(dashboard, "generate_dashboard", fake_generate)
    corpus = tmp_path / "corpus"
    corpus.mkdir()

    result = CliRunner().invoke(cli.app, ["dashboard", "--corpus", str(corpus)])

    assert result.exit_code == 0, result.output
    assert seen["review_gold_sync"] is False
