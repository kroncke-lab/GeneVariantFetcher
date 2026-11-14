"""A recovery-layer driver run with a failed child step must not exit 0."""

from __future__ import annotations

import json
import sys
from types import SimpleNamespace

import pytest

from scripts import refresh_run_db
from scripts.recall_recovery import run_all_layers


def _driver(tmp_path, monkeypatch, failing: set[str], *extra: str) -> int:
    db = tmp_path / "GENE.db"
    db.write_bytes(b"")

    def fake_run(cmd, capture_output, text):
        script = cmd[1].rsplit("/", 1)[-1]
        if script in failing:
            return SimpleNamespace(returncode=1, stdout="", stderr="boom")
        return SimpleNamespace(returncode=0, stdout='{"added": 1}', stderr="")

    monkeypatch.setattr(run_all_layers.subprocess, "run", fake_run)
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "run_all_layers.py",
            "--gene",
            "GENE",
            "--db",
            str(db),
            "--outdir",
            str(tmp_path / "out"),
            "--skip",
            "figures",
            *extra,
        ],
    )
    return run_all_layers.main()


def test_clean_driver_run_exits_zero(tmp_path, monkeypatch):
    assert _driver(tmp_path, monkeypatch, set()) == 0
    summary = json.loads((tmp_path / "out" / "progression.json").read_text())
    assert summary["failures"] == []


def test_failed_layer_exits_nonzero_and_is_listed(tmp_path, monkeypatch):
    rc = _driver(tmp_path, monkeypatch, {"ingest_clinvar.py"})

    assert rc == run_all_layers.EXIT_LAYER_FAILURES
    summary = json.loads((tmp_path / "out" / "progression.json").read_text())
    assert summary["failures"] == ["clinvar layer: ingest_clinvar.py exited 1"]
    # The rest of the pass still ran and its progression was written.
    assert [row["layer"] for row in summary["progression"]] == [
        "0_baseline",
        "1_clinvar",
        "2_pubtator",
    ]
    assert (tmp_path / "out" / "progression.csv").is_file()


def test_unknown_layer_skip_is_rejected(tmp_path, monkeypatch):
    with pytest.raises(SystemExit):
        _driver(tmp_path, monkeypatch, set(), "--skip", "clinvr")


def test_refresh_keeps_partial_layer_results(tmp_path, monkeypatch):
    outdir = tmp_path / "layers"

    def fake_run(cmd, capture_output, text):
        outdir.mkdir(parents=True, exist_ok=True)
        (outdir / "progression.json").write_text(
            json.dumps({"failures": ["figures layer: x exited 1"]}), encoding="utf-8"
        )
        return SimpleNamespace(
            returncode=run_all_layers.EXIT_LAYER_FAILURES, stdout="", stderr=""
        )

    monkeypatch.setattr(refresh_run_db.subprocess, "run", fake_run)

    summary = refresh_run_db.run_recovery_layers(
        gene="GENE",
        db=tmp_path / "GENE.db",
        run_dir=tmp_path,
        gold=None,
        outdir=outdir,
        skip_layers=[],
        dry_run=False,
    )

    assert summary["failures"] == ["figures layer: x exited 1"]


def test_refresh_still_raises_when_the_driver_crashes(tmp_path, monkeypatch):
    monkeypatch.setattr(
        refresh_run_db.subprocess,
        "run",
        lambda cmd, capture_output, text: SimpleNamespace(
            returncode=1, stdout="", stderr="Traceback"
        ),
    )

    with pytest.raises(RuntimeError, match="Traceback"):
        refresh_run_db.run_recovery_layers(
            gene="GENE",
            db=tmp_path / "GENE.db",
            run_dir=tmp_path,
            gold=None,
            outdir=tmp_path / "layers",
            skip_layers=[],
            dry_run=False,
        )


def test_refresh_incomplete_reasons_cover_imports_and_layers():
    reasons = refresh_run_db.refresh_incomplete_reasons(
        {"failed": 2, "total_files": 30, "output_db": "/run/GENE.refresh.db"},
        {"failures": ["pubtator layer: ingest_pubtator.py exited 1"]},
    )

    assert reasons == [
        "DB rebuild: 2 of 30 extraction file(s) failed to import; "
        "/run/GENE.refresh.db is missing those papers",
        "recovery layers: pubtator layer: ingest_pubtator.py exited 1",
    ]
    assert refresh_run_db.refresh_incomplete_reasons({"failed": 0}, None) == []
