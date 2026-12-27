"""Use synthetic identities. Do not turn held-out cases into fixtures."""

import json
import runpy
from pathlib import Path

import pytest

from utils import carrier_holdout as hold
from pipeline.whole_paper_jobs import build_jobs

ROOT = Path(__file__).resolve().parents[2]


def test_frozen_carrier_coverage():
    verify = runpy.run_path(str(ROOT / "benchmarks/carrier_holdout/verify.py"))[
        "verify"
    ]
    info = verify()
    assert info["held_out"]["carrier_observations"] == 993
    assert info["universe"]["carrier_observations"] == 18552
    assert len(hold.tokens()) == info["held_out"]["papers"] == 286


def test_scoping_precedes_acquisition_and_crosses_genes(tmp_path, monkeypatch):
    monkeypatch.setattr(hold, "tokens", lambda: {hold.digest(b"cardiac-v1/111")})
    assert all(hold.held_out(p) for p in ["111", 111, 111.0, "PMID: 111", " 00111 "])
    assert not hold.held_out("1111")
    (tmp_path / "INDEX.json").write_text(
        json.dumps({"genes": {g: {"111": {}, "222": {}} for g in ["KCNH2", "RYR2"]}})
    )
    for gene in ("KCNH2", "RYR2"):
        (tmp_path / gene).mkdir()
    result = build_jobs(tmp_path, include_pmid=lambda p: not hold.held_out(p))
    assert result.summary["outside_evaluation_scope"] == 2
    assert [r["pmid"] for r in result.acquisition] == ["222", "222"]
    (tmp_path / "KCNH2" / "00111").mkdir()
    result = build_jobs(tmp_path, include_pmid=lambda p: not hold.held_out(p))
    assert result.summary["outside_evaluation_scope"] == 3
    assert [r["pmid"] for r in result.acquisition] == ["222", "222"]
    with pytest.raises(ValueError, match="Reserved"):
        hold.verify_panel([{"pmid": "222"}, {"pmid": "111"}], test=False)


def test_test_scoring_requires_every_job_and_original_source(monkeypatch):
    jobs = [
        dict(gene="KCNQ1", pmid="1", source_sha256="a"),
        dict(gene="RYR2", pmid="1", source_sha256="b"),
    ]
    manifest = dict(
        jobs_sha256=hold.signature([("KCNQ1", "1"), ("RYR2", "1")]),
        sources_sha256=hold.signature([("KCNQ1", "1", "a"), ("RYR2", "1", "b")]),
    )
    monkeypatch.setattr(hold, "manifest", lambda: manifest)
    hold.verify_panel(jobs[::-1], test=True)
    for invalid in [
        [],
        jobs[:1],
        jobs + jobs,
        [jobs[0], dict(jobs[1], pmid="2")],
        [jobs[0], dict(jobs[1], source_sha256="c")],
    ]:
        with pytest.raises(ValueError):
            hold.verify_panel(invalid, test=True)


def test_pins_fail_closed(tmp_path, monkeypatch):
    path = tmp_path / "changed.json"
    path.write_text("{}")
    with pytest.raises(ValueError, match="reference changed"):
        hold.check_gold("KCNQ1", path)
    monkeypatch.setattr(hold, "MANIFEST", path)
    with pytest.raises(ValueError, match="manifest changed"):
        hold.manifest.__wrapped__()


def test_prior_benchmark_blocks_reserved_manifests_before_source_access(
    tmp_path, monkeypatch
):
    from types import SimpleNamespace
    from benchmarks.codex_paper_eval import run_eval

    monkeypatch.setattr(hold, "tokens", lambda: {hold.digest(b"cardiac-v1/111")})
    monkeypatch.setattr(
        run_eval, "read_paper_manifest", lambda path: [("KCNQ1", "111")]
    )
    args = SimpleNamespace(
        seed=42,
        runs_dir=tmp_path,
        run_id="sample",
        paper_manifest=tmp_path / "plan.tsv",
    )
    with pytest.raises(SystemExit, match="Reserved"):
        run_eval.command_prepare(args)
    assert not (tmp_path / "sample").exists()
