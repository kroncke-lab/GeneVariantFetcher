"""refresh_recall scores against the gold directory it was given."""

from __future__ import annotations

from pathlib import Path

import pytest

from scripts import refresh_recall


@pytest.mark.parametrize("given", ["package", "normalized"])
def test_score_passes_the_gold_package_root(tmp_path, monkeypatch, given):
    package = tmp_path / "my_gold"
    gold_dir = package / "normalized" if given == "normalized" else package
    commands: list[list[str]] = []

    def fake_run(cmd, cwd, check):
        commands.append(cmd)

    monkeypatch.setattr(refresh_recall.subprocess, "run", fake_run)

    refresh_recall._score("KCNQ1", tmp_path / "KCNQ1.db", gold_dir, tmp_path / "out")

    (cmd,) = commands
    assert Path(cmd[cmd.index("--gold-dir") + 1]) == package
