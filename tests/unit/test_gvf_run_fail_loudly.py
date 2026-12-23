"""An unattended gvf-run never reports an incomplete result as success.

Offline: the network/LLM boundaries (doctor, extraction, recovery subprocesses)
are replaced, and the orchestrator's own bookkeeping is asserted — the exit
code, RUN_STATUS.json, RUN_REPORT.md and the closing summary block.
"""

from __future__ import annotations

import csv
import json
import os
import re
import sqlite3
from pathlib import Path
from types import SimpleNamespace

import pytest

import cli.gvf_run as gvf_run

# Skips that keep a wiring run hermetic: no source QC subprocess, no layer
# subprocess, no live final check, no PubMed metadata backfill.
QUIET = ["layers", "source-qc", "paper-final-check", "metadata-backfill"]


@pytest.fixture(autouse=True)
def _hermetic(monkeypatch):
    monkeypatch.setenv("GVF_PREFLIGHT_SKIP", "1")
    monkeypatch.setattr(gvf_run, "doctor", _ok_doctor)
    monkeypatch.setattr(
        gvf_run, "step_paper_final_check_gate", lambda db: {"skipped": "fixture"}
    )
    monkeypatch.setattr(
        gvf_run,
        "step_corpus_sync",
        lambda run_dir, stage_warnings=None, gene=None: None,
    )
    monkeypatch.setattr(gvf_run, "step_trust_gate", lambda db: {"trusted": 0})
    monkeypatch.setattr(gvf_run, "step_count_repair", lambda db, rules=None: {})


def _ok_doctor() -> dict:
    return {
        "ok": True,
        "required": {"NCBI_EMAIL": True},
        "recommended": {},
        "llm_providers": {"ANTHROPIC_API_KEY": True},
        "unlocks": {"ELSEVIER_INSTTOKEN": True},
        "ncbi_reachable": True,
    }


def _make_db(path: Path, papers: int) -> None:
    connection = sqlite3.connect(path)
    connection.execute("CREATE TABLE papers (pmid TEXT PRIMARY KEY)")
    connection.executemany(
        "INSERT INTO papers VALUES (?)", [(str(i),) for i in range(papers)]
    )
    connection.commit()
    connection.close()


def _extract_writing(summary: dict | None, papers_in_db: int = 2):
    """A step_extract stand-in that leaves a DB and a workflow summary."""

    def fake_extract(*, gene, output_dir, **_kwargs):
        run_dir = Path(output_dir) / gene / "run1"
        run_dir.mkdir(parents=True, exist_ok=True)
        _make_db(run_dir / f"{gene}.db", papers_in_db)
        if summary is not None:
            (run_dir / f"{gene}_workflow_summary.json").write_text(
                json.dumps(summary), encoding="utf-8"
            )
        return run_dir

    return fake_extract


def _run(tmp_path: Path, **kwargs) -> tuple[int, Path]:
    output = tmp_path / "out"
    rc = gvf_run.run_gvf_pipeline(
        gene="TESTGENE",
        email="x@example.com",
        output=output,
        corpus_sync=False,
        **{"source_recovery": False, "skip": list(QUIET), **kwargs},
    )
    return rc, output / "TESTGENE" / "run1"


def _status(run_dir: Path) -> dict:
    return json.loads((run_dir / "RUN_STATUS.json").read_text(encoding="utf-8"))


# --- B3: unknown --skip tokens ---------------------------------------------


def test_unknown_skip_token_stops_before_any_work(tmp_path, monkeypatch, caplog):
    monkeypatch.setattr(
        gvf_run, "doctor", lambda: pytest.fail("doctor ran despite a bad token")
    )
    monkeypatch.setattr(
        gvf_run,
        "step_extract",
        lambda **kw: pytest.fail("extraction ran despite a bad token"),
    )

    rc = gvf_run.run_gvf_pipeline(
        gene="TESTGENE",
        email="x@example.com",
        output=tmp_path / "out",
        skip=["trustgate", "layers"],
    )

    assert rc == 2
    assert not (tmp_path / "out").exists()
    message = " ".join(record.getMessage() for record in caplog.records)
    assert "trustgate" in message
    assert "trust-gate" in message  # the valid tokens are listed


def test_every_skip_token_the_pipeline_checks_is_registered():
    source = Path(gvf_run.__file__).read_text(encoding="utf-8")
    checked = set(re.findall(r'"([a-z-]+)" (?:not )?in skip', source))
    assert checked == set(gvf_run.SKIP_TOKENS)


def test_cli_help_lists_the_registered_skip_tokens():
    import typer.main

    import cli

    command = typer.main.get_command(cli.app).commands["gvf-run"]
    skip_help = next(param.help for param in command.params if param.name == "skip")
    for token in gvf_run.SKIP_TOKENS:
        assert token in skip_help
    assert "Unknown tokens are ignored" not in skip_help


# --- B1: recovery-layer child failures ---------------------------------------


def test_step_layers_records_each_failed_layer_and_keeps_progression(
    tmp_path, monkeypatch
):
    outdir = tmp_path / "layers"

    def fake_run(cmd, capture_output, text):
        outdir.mkdir(parents=True, exist_ok=True)
        (outdir / "progression.json").write_text(
            json.dumps(
                {
                    "progression": [{"layer": "0_baseline"}],
                    "failures": ["clinvar layer: ingest_clinvar.py exited 1"],
                }
            ),
            encoding="utf-8",
        )
        return SimpleNamespace(returncode=3, stdout="", stderr="")

    monkeypatch.setattr(gvf_run.subprocess, "run", fake_run)
    failures: list[str] = []

    out = gvf_run.step_layers(
        gene="TESTGENE",
        db=tmp_path / "TESTGENE.db",
        run_dir=tmp_path,
        gold=None,
        outdir=outdir,
        with_v12=None,
        stage_failures=failures,
    )

    assert out == outdir / "progression.csv"
    assert failures == ["recovery layers: clinvar layer: ingest_clinvar.py exited 1"]


def test_layer_exit_code_matches_the_driver():
    from scripts.recall_recovery import run_all_layers
    from scripts import refresh_run_db

    assert run_all_layers.EXIT_LAYER_FAILURES == gvf_run.EXIT_CHILD_INCOMPLETE
    assert refresh_run_db.EXIT_INCOMPLETE == gvf_run.EXIT_CHILD_INCOMPLETE


def test_source_recovery_adopts_incomplete_refresh_and_records_layer_failures(
    tmp_path, monkeypatch
):
    run_dir = tmp_path / "run"
    source_qc = run_dir / "source_qc"
    source_qc.mkdir(parents=True)
    (source_qc / "source_acquisition_worklist.csv").write_text(
        "gene,pmid,action,route\n", encoding="utf-8"
    )
    (source_qc / "source_override.csv").write_text(
        "gene,pmid,action,route,available_context_path\n"
        f"GENE,1,refresh_replay,existing,{run_dir / '1_FULL_CONTEXT.md'}\n",
        encoding="utf-8",
    )
    refreshed = run_dir / "GENE.refresh_x.db"

    def fake_run(cmd, capture_output, text):
        rendered = " ".join(str(part) for part in cmd)
        if "summarize_acquisition_outcome.py" in rendered:
            Path(cmd[cmd.index("--out") + 1]).write_text("{}", encoding="utf-8")
            Path(cmd[cmd.index("--source-override-out") + 1]).write_text(
                "gene,pmid,action,route,available_context_path\n", encoding="utf-8"
            )
            return SimpleNamespace(returncode=0, stdout="", stderr="")
        if "refresh_run_db.py" in rendered:
            refresh_dir = run_dir / "refresh_x"
            refresh_dir.mkdir()
            (refresh_dir / "refresh_summary.json").write_text(
                json.dumps(
                    {
                        "active_db": str(refreshed),
                        "recovery": {"failures": ["pubtator layer: exited 1"]},
                        "incomplete": ["recovery layers: pubtator layer: exited 1"],
                    }
                ),
                encoding="utf-8",
            )
            return SimpleNamespace(returncode=3, stdout="", stderr="")
        return SimpleNamespace(returncode=0, stdout="", stderr="")

    monkeypatch.setattr(gvf_run.subprocess, "run", fake_run)
    failures: list[str] = []

    result = gvf_run.step_source_recovery(
        gene="GENE",
        run_dir=run_dir,
        source_qc_dir=source_qc,
        gold=None,
        run_recovery_layers=True,
        timeout_s=1,
        stage_failures=failures,
    )

    assert result.active_db == refreshed  # the re-extraction work is kept
    assert failures == [
        "source-recovery refresh recovery layers: pubtator layer: exited 1"
    ]


def test_partial_supplement_sets_are_counted_from_this_runs_report(tmp_path):
    from scripts.fetch_linked_supplements import PARTIAL_SET_ROUTE

    report = tmp_path / "linked_supplement_report.csv"
    report.write_text(
        "gene,pmid,route\nKCNQ1,1,europepmc_archive\n"
        f"KCNQ1,2,{PARTIAL_SET_ROUTE}\nKCNQ1,3,{PARTIAL_SET_ROUTE}\n",
        encoding="utf-8",
    )

    assert gvf_run._partial_supplement_sets(report, since=0.0) == 2
    # A report left over from an earlier run is not this run's result.
    assert gvf_run._partial_supplement_sets(report, since=float("inf")) == 0
    assert gvf_run._partial_supplement_sets(tmp_path / "missing.csv", 0.0) == 0


def test_refresh_without_summary_is_a_stage_failure(tmp_path, monkeypatch):
    run_dir = tmp_path / "run"
    source_qc = run_dir / "source_qc"
    source_qc.mkdir(parents=True)
    (source_qc / "source_acquisition_worklist.csv").write_text(
        "gene,pmid,action,route\n", encoding="utf-8"
    )
    (source_qc / "source_override.csv").write_text(
        "gene,pmid,action,route,available_context_path\n"
        f"GENE,1,refresh_replay,existing,{run_dir / '1_FULL_CONTEXT.md'}\n",
        encoding="utf-8",
    )

    def fake_run(cmd, capture_output, text):
        rendered = " ".join(str(part) for part in cmd)
        if "summarize_acquisition_outcome.py" in rendered:
            Path(cmd[cmd.index("--out") + 1]).write_text("{}", encoding="utf-8")
            Path(cmd[cmd.index("--source-override-out") + 1]).write_text(
                "gene,pmid,action,route,available_context_path\n", encoding="utf-8"
            )
        return SimpleNamespace(returncode=0, stdout="", stderr="")

    monkeypatch.setattr(gvf_run.subprocess, "run", fake_run)
    failures: list[str] = []

    gvf_run.step_source_recovery(
        gene="GENE",
        run_dir=run_dir,
        source_qc_dir=source_qc,
        gold=None,
        run_recovery_layers=True,
        timeout_s=1,
        stage_failures=failures,
    )

    assert any("without a refresh_summary.json" in f for f in failures)


# --- B2: failed SQLite imports -----------------------------------------------


def test_failed_imports_fail_the_run_and_are_counted(tmp_path, monkeypatch):
    monkeypatch.setattr(
        gvf_run,
        "step_extract",
        _extract_writing(
            {
                "statistics": {"pmids_discovered": 5, "papers_extracted": 4},
                "database_migration": {"successful": 2, "failed": 2, "total_files": 4},
            }
        ),
    )

    rc, run_dir = _run(tmp_path)

    assert rc == gvf_run.EXIT_STAGE_WARNINGS
    status = _status(run_dir)
    assert any(
        "2 of 4 extraction file(s) failed" in failure
        for failure in status["stage_failures"]
    )
    assert status["summary"]["papers"]["import_failed"] == 2
    assert status["summary"]["papers"]["in_database"] == 2


def test_import_record_follows_the_db_a_refresh_rebuilt(tmp_path):
    run_dir = tmp_path / "run"
    refresh_dir = run_dir / "refresh_1"
    refresh_dir.mkdir(parents=True)
    refreshed = run_dir / "GENE.refresh_1.db"
    (run_dir / "GENE_workflow_summary.json").write_text(
        json.dumps({"database_migration": {"failed": 0, "total_files": 9}}),
        encoding="utf-8",
    )
    (refresh_dir / "refresh_summary.json").write_text(
        json.dumps(
            {"db_rebuild": {"output_db": str(refreshed), "failed": 1, "total_files": 9}}
        ),
        encoding="utf-8",
    )

    assert gvf_run._db_import_failure(run_dir, "GENE", run_dir / "GENE.db") is None
    message = gvf_run._db_import_failure(run_dir, "GENE", refreshed)
    assert message and "1 of 9 extraction file(s) failed" in message


def test_a_crashed_full_coverage_batch_import_fails_the_run(tmp_path, monkeypatch):
    """A batch import that crashed records 0 failed files and an error."""
    workflow_extract = _extract_writing(
        {
            "statistics": {"papers_extracted": 2},
            "database_migration": {"successful": 2, "failed": 0, "total_files": 2},
        }
    )

    def extract_then_crashed_batch(**kwargs):
        run_dir = workflow_extract(**kwargs)
        priority = run_dir / "extraction_priority" / "priority_extraction_summary.json"
        priority.parent.mkdir()
        priority.write_text(
            json.dumps(
                {
                    "stats": {
                        "migration_successful": 0,
                        "migration_failed": 0,
                        "migration_error": "database is locked",
                    }
                }
            ),
            encoding="utf-8",
        )
        summary = run_dir / "TESTGENE_workflow_summary.json"
        os.utime(summary, (1, 1))  # the batch import is the newer record
        return run_dir

    monkeypatch.setattr(gvf_run, "step_extract", extract_then_crashed_batch)

    rc, run_dir = _run(tmp_path)

    status = _status(run_dir)
    assert rc == gvf_run.EXIT_STAGE_WARNINGS
    assert any(
        "SQLite import of a full-coverage batch failed (database is locked)" in f
        for f in status["stage_failures"]
    )
    assert status["summary"]["papers"]["import_failed"] == 1


# --- Full-coverage walk: stops and batch imports -----------------------------


def _full_coverage_run(tmp_path, monkeypatch, walk, extract=None):
    monkeypatch.setattr(gvf_run, "step_extract", extract or _extract_writing(None))
    monkeypatch.setattr(gvf_run, "step_full_coverage_walk", walk)
    return _run(
        tmp_path,
        full_coverage=True,
        extraction_model="azure_ai/gpt-5.4",
        carrier_guard=False,
        vf_enrich=False,
    )


def _walk_leaving(batch_results, newest_import, stopped="taper"):
    """A walk stand-in whose newest batch left ``newest_import`` as its import
    stats, as scripts/run_priority_extraction.py records them."""

    def fake_walk(*, gene, run_dir, **_kwargs):
        priority = run_dir / "extraction_priority" / "priority_extraction_summary.json"
        priority.parent.mkdir(exist_ok=True)
        priority.write_text(json.dumps({"stats": newest_import}), encoding="utf-8")
        os.utime(run_dir / f"{gene}_workflow_summary.json", (1, 1))
        return {"walked": True, "stopped": stopped, "batch_results": batch_results}

    return fake_walk


_SEED = {
    "statistics": {"papers_extracted": 2},
    "database_migration": {"successful": 2, "failed": 0, "total_files": 2},
}


def test_a_walk_stopped_by_a_failed_batch_fails_the_run(tmp_path, monkeypatch):
    rc, run_dir = _full_coverage_run(
        tmp_path,
        monkeypatch,
        lambda **_kwargs: {
            "walked": True,
            "stopped": "error",
            "batch_results": [{"offset": 1000, "returncode": 3}],
        },
    )

    assert rc == gvf_run.EXIT_STAGE_WARNINGS
    status = _status(run_dir)
    assert any(
        "full-coverage walk stopped on a failed priority-extraction batch "
        "(offset 1000): that batch's papers were not extracted or not imported, "
        "and the papers ranked after it were not extracted" in f
        for f in status["stage_failures"]
    )
    assert not any("full-coverage walk" in w for w in status["stage_warnings"])


def test_a_walk_that_raised_fails_the_run(tmp_path, monkeypatch):
    def broken_walk(**_kwargs):
        raise OSError("No space left on device")

    rc, run_dir = _full_coverage_run(tmp_path, monkeypatch, broken_walk)

    assert rc == gvf_run.EXIT_STAGE_WARNINGS
    assert any(
        "full-coverage walk failed: No space left on device" in f
        for f in _status(run_dir)["stage_failures"]
    )


def test_a_walk_with_no_candidates_stays_a_warning(tmp_path, monkeypatch):
    rc, run_dir = _full_coverage_run(
        tmp_path,
        monkeypatch,
        lambda **_kwargs: {"walked": False, "reason": "no_candidates"},
    )

    assert rc == 0
    status = _status(run_dir)
    assert status["stage_failures"] == []
    assert "full-coverage walk did not run (no_candidates)" in status["stage_warnings"]


def test_a_partial_import_in_the_walks_newest_batch_fails_the_run(
    tmp_path, monkeypatch
):
    """Every batch re-imports the whole extraction directory, so a file that
    keeps failing is counted in the newest batch's import too."""
    walk = _walk_leaving(
        [
            {"offset": 1000, "returncode": 3, "import_incomplete": True},
            {"offset": 2000, "returncode": 3, "import_incomplete": True},
        ],
        {"migration_successful": 9, "migration_failed": 1},
    )

    rc, run_dir = _full_coverage_run(
        tmp_path, monkeypatch, walk, extract=_extract_writing(_SEED)
    )

    assert rc == gvf_run.EXIT_STAGE_WARNINGS
    status = _status(run_dir)
    assert any(
        "SQLite import: 1 of 10 extraction file(s) failed" in f
        for f in status["stage_failures"]
    )
    assert status["summary"]["papers"]["import_failed"] == 1


def test_a_partial_batch_import_a_later_batch_reimported_is_a_warning(
    tmp_path, monkeypatch
):
    """A later batch's import of every extraction file succeeded, so the
    database holds the papers; the earlier partial import stays on record."""
    walk = _walk_leaving(
        [
            {"offset": 1000, "returncode": 3, "import_incomplete": True},
            {"offset": 2000, "returncode": 0, "import_incomplete": False},
        ],
        {"migration_successful": 10, "migration_failed": 0},
    )

    rc, run_dir = _full_coverage_run(
        tmp_path, monkeypatch, walk, extract=_extract_writing(_SEED)
    )

    assert rc == 0
    status = _status(run_dir)
    assert status["stage_failures"] == []
    assert status["summary"]["papers"]["import_failed"] == 0
    assert any(
        "partial in 1 batch(es) (offset 1000)" in w for w in status["stage_warnings"]
    )


def _walk_with_counts(*counts, stopped="candidate_cap"):
    """A walk stand-in whose batches all exited 0 and recorded ``(papers
    extracted, papers whose extraction failed)``."""
    return lambda **_kwargs: {
        "walked": True,
        "stopped": stopped,
        "batch_results": [
            {
                "offset": 1000 * index,
                "returncode": 0,
                "import_incomplete": False,
                "papers_extracted": extracted,
                "papers_extraction_failed": failed,
            }
            for index, (extracted, failed) in enumerate(counts, start=1)
        ],
    }


def test_a_walk_whose_every_paper_failed_extraction_fails_the_run(
    tmp_path, monkeypatch
):
    """Papers that fail one by one leave every batch exiting 0 and the walk
    running to its cap, so only the batches' counts carry the failure."""
    rc, run_dir = _full_coverage_run(
        tmp_path, monkeypatch, _walk_with_counts((0, 4), (0, 3))
    )

    assert rc == gvf_run.EXIT_STAGE_WARNINGS
    status = _status(run_dir)
    assert any(
        "full-coverage walk: extraction failed for all 7 paper(s)" in f
        and "TESTGENE_priority_extraction.log" in f
        for f in status["stage_failures"]
    )


def test_some_walk_papers_failing_extraction_is_a_counted_warning(
    tmp_path, monkeypatch
):
    rc, run_dir = _full_coverage_run(
        tmp_path, monkeypatch, _walk_with_counts((9, 1), (10, 0), (None, None))
    )

    assert rc == 0
    status = _status(run_dir)
    assert status["stage_failures"] == []
    assert any(
        "full-coverage walk: extraction failed for 1 of 20 paper(s)" in w
        for w in status["stage_warnings"]
    )


def test_a_walk_with_no_failed_papers_adds_no_extraction_line(tmp_path, monkeypatch):
    rc, run_dir = _full_coverage_run(
        tmp_path, monkeypatch, _walk_with_counts((10, 0), (None, None))
    )

    assert rc == 0
    status = _status(run_dir)
    assert not any(
        "full-coverage walk" in line
        for line in status["stage_failures"] + status["stage_warnings"]
    )


_BATCH_SCRIPT = """
import json, sys
from pathlib import Path

run_dir = Path(sys.argv[sys.argv.index("--run-dir") + 1])
offset = int(sys.argv[sys.argv.index("--priority-offset") + 1])
stats = {"papers_extracted": 0, "papers_extraction_failed": 4,
         "migration_successful": 2, "migration_failed": 0}
(run_dir / "extraction_priority" / "priority_extraction_summary.json").write_text(
    json.dumps({"priority_offset": offset, "stats": stats, "completed_at": "now"})
)
"""


def test_walk_batches_exiting_zero_with_every_paper_failed_fail_the_run(
    tmp_path, monkeypatch
):
    """The real Step 2.5 and walk over a batch script that, like
    scripts/run_priority_extraction.py when every model call fails, exits 0 and
    leaves only its summary's counts."""
    import pipeline.full_coverage as full_coverage

    script = tmp_path / "batch_script.py"
    script.write_text(_BATCH_SCRIPT, encoding="utf-8")
    monkeypatch.setattr(full_coverage, "PRIORITY", script)

    def extract(*, gene, output_dir, **_kwargs):
        run_dir = _extract_writing(None)(gene=gene, output_dir=output_dir)
        priority = run_dir / "extraction_priority"
        priority.mkdir()
        (priority / "priority_candidates.tsv").write_text(
            "pmid\tscore\n" + "".join(f"{pmid}\t1\n" for pmid in range(6)),
            encoding="utf-8",
        )
        return run_dir

    monkeypatch.setattr(gvf_run, "step_extract", extract)
    rc, run_dir = _run(
        tmp_path,
        full_coverage=True,
        extraction_model="azure_ai/gpt-5.4",
        extraction_top_n=2,
        carrier_guard=False,
        vf_enrich=False,
    )

    walk = json.loads(
        (run_dir / "extraction_priority" / "full_coverage_walk_summary.json").read_text(
            encoding="utf-8"
        )
    )
    assert walk["stopped"] == "candidate_cap"
    assert [batch["returncode"] for batch in walk["batch_results"]] == [0]
    assert rc == gvf_run.EXIT_STAGE_WARNINGS
    assert any(
        "full-coverage walk: extraction failed for all 4 paper(s)" in f
        for f in _status(run_dir)["stage_failures"]
    )


# --- Trust gate after the somatic check -------------------------------------


def _somatic_then_failed_gate(monkeypatch, labels: dict):
    monkeypatch.setattr(gvf_run, "step_extract", _extract_writing(None))
    monkeypatch.setattr(
        gvf_run,
        "step_somatic_check",
        lambda db: {"observations": 12, "germline": 4, "unknown": 3, **labels},
    )

    def broken_gate(db):
        raise sqlite3.OperationalError("database is locked")

    monkeypatch.setattr(gvf_run, "step_trust_gate", broken_gate)


def test_trust_gate_failure_after_tumour_only_labels_fails_the_run(
    tmp_path, monkeypatch
):
    _somatic_then_failed_gate(monkeypatch, {"somatic": 2, "ambiguous": 3})

    rc, run_dir = _run(tmp_path)

    assert rc == gvf_run.EXIT_STAGE_WARNINGS
    status = _status(run_dir)
    assert any(
        f.startswith("trust gate failed: database is locked")
        and "2 tumour-only count observation(s)" in f
        for f in status["stage_failures"]
    )
    assert not any("trust gate failed" in w for w in status["stage_warnings"])
    assert "masked" not in status["summary"]["somatic_check"]


def test_trust_gate_failure_without_tumour_only_labels_stays_a_warning(
    tmp_path, monkeypatch
):
    # Ambiguous labels are flags; the gate masks nothing for them.
    _somatic_then_failed_gate(monkeypatch, {"somatic": 0, "ambiguous": 3})

    rc, run_dir = _run(tmp_path)

    assert rc == 0
    status = _status(run_dir)
    assert status["stage_failures"] == []
    assert "trust gate failed: database is locked" in status["stage_warnings"]


# --- B14: extraction outcome and the end-of-run summary ----------------------


def test_extraction_failing_for_every_paper_fails_the_run(tmp_path, monkeypatch):
    monkeypatch.setattr(
        gvf_run,
        "step_extract",
        _extract_writing(
            {"statistics": {"papers_extracted": 0, "papers_extraction_failed": 7}},
            papers_in_db=0,
        ),
    )

    rc, run_dir = _run(tmp_path)

    assert rc == gvf_run.EXIT_STAGE_WARNINGS
    assert any(
        "extraction failed for all 7" in f for f in _status(run_dir)["stage_failures"]
    )


def test_partial_extraction_failure_is_a_counted_warning(tmp_path, monkeypatch):
    monkeypatch.setattr(
        gvf_run,
        "step_extract",
        _extract_writing(
            {"statistics": {"papers_extracted": 9, "papers_extraction_failed": 1}}
        ),
    )

    rc, run_dir = _run(tmp_path)

    assert rc == 0
    assert any(
        "extraction failed for 1 of 10" in w for w in _status(run_dir)["stage_warnings"]
    )


def test_summary_block_reports_stage_counts_and_where_to_look(
    tmp_path, monkeypatch, caplog
):
    monkeypatch.setattr(
        gvf_run,
        "step_extract",
        _extract_writing(
            {
                "statistics": {
                    "pmids_discovered": 40,
                    "pmids_passed_filters": 12,
                    "papers_extracted": 10,
                    "papers_extraction_failed": 0,
                },
                "database_migration": {"successful": 10, "failed": 0},
            },
            papers_in_db=10,
        ),
    )

    rc, run_dir = _run(tmp_path)

    assert rc == 0
    summary = _status(run_dir)["summary"]
    assert summary["papers"]["discovered"] == 40
    assert summary["papers"]["passed_filters"] == 12
    assert summary["papers"]["in_database"] == 10
    report = (run_dir / "RUN_REPORT.md").read_text(encoding="utf-8")
    assert "## Run Summary" in report
    assert "| Passed Tier 1/2 filters | 12 |" in report
    logged = "\n".join(record.getMessage() for record in caplog.records)
    assert "GVF RUN SUMMARY — TESTGENE: completed (exit 0)" in logged
    assert "40 discovered -> 12 passed filters" in logged
    assert str(run_dir / "RUN_STATUS.json") in logged


def test_failed_discovery_queries_and_cap_removals_are_counted_warnings(
    tmp_path, monkeypatch, caplog
):
    monkeypatch.setattr(
        gvf_run,
        "step_extract",
        _extract_writing(
            {
                "statistics": {
                    "pmids_discovered": 40,
                    "discovery_queries_total": 9,
                    "discovery_queries_failed": 2,
                    "pmids_removed_by_cap": 5,
                    "papers_extracted": 3,
                }
            }
        ),
    )

    rc, run_dir = _run(tmp_path)

    status = _status(run_dir)
    papers = status["summary"]["papers"]
    report = (run_dir / "RUN_REPORT.md").read_text(encoding="utf-8")
    logged = "\n".join(record.getMessage() for record in caplog.records)
    assert rc == 0  # recorded as warnings, not failures
    assert status["stage_warnings"][:2] == [
        "discovery incomplete: 2 of 9 queries failed and contributed no PMIDs "
        "(see TESTGENE_workflow.log)",
        "discovery cap removed 5 PMID(s), listed in TESTGENE_pmids_over_cap.txt",
    ]
    assert (
        papers["discovery_queries_failed"],
        papers["discovery_queries_total"],
        papers["removed_by_cap"],
    ) == (2, 9, 5)
    assert "| Discovery queries that failed | 2 |" in report
    assert "| PMIDs removed by the discovery cap | 5 |" in report
    assert (
        "Discovery: 2 of 9 discovery queries failed; 5 PMID(s) removed by the "
        "discovery cap" in logged
    )


def test_failed_synonym_checks_are_a_counted_warning(tmp_path, monkeypatch):
    monkeypatch.setattr(
        gvf_run,
        "step_extract",
        _extract_writing(
            {
                "statistics": {
                    "pmids_discovered": 40,
                    "discovery_queries_total": 9,
                    "discovery_queries_failed": 0,
                    "pmids_removed_by_cap": 0,
                    "discovery_disease_scope": "union",
                    "discovery_alias_checks_failed": 3,
                    "papers_extracted": 3,
                }
            }
        ),
    )

    rc, run_dir = _run(tmp_path)

    status = _status(run_dir)
    assert rc == 0  # the synonyms were still searched, as restrict searches them
    assert status["stage_warnings"][0] == (
        "discovery synonym check failed for 3 synonym(s); they were searched as "
        "DISCOVERY_DISEASE_SCOPE=restrict searches them "
        "(see TESTGENE_pmids_alias_checks.json)"
    )


def test_a_run_without_discovery_adds_no_discovery_line(tmp_path):
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    (run_dir / "GENE_workflow_summary.json").write_text(
        json.dumps(
            {
                "statistics": {
                    "discovery_queries_total": 0,
                    "discovery_queries_failed": 0,
                    "pmids_removed_by_cap": 0,
                }
            }
        ),
        encoding="utf-8",
    )

    assert gvf_run._discovery_issues(run_dir, "GENE") == []
    assert gvf_run._discovery_text({"discovery_queries_total": 0}) is None
    lines = gvf_run._summary_block("GENE", {"papers": {}}, 0, [], [])
    assert not any("Discovery:" in line for line in lines)


def test_failed_publish_is_a_warning(tmp_path, monkeypatch):
    monkeypatch.setattr(gvf_run, "step_extract", _extract_writing(None))
    monkeypatch.setattr(gvf_run, "step_publish_review", lambda **kw: False)
    monkeypatch.setattr(
        gvf_run, "validate_prior_vf_enrichment", lambda db: {"valid": True}
    )

    rc, run_dir = _run(tmp_path, publish_review=True, skip=[*QUIET, "vf-enrich"])

    assert rc == 0  # best-effort: a failed publish does not fail the run
    assert any("did not publish" in w for w in _status(run_dir)["stage_warnings"])


def test_refused_publish_is_a_warning(tmp_path, monkeypatch):
    monkeypatch.setattr(gvf_run, "step_extract", _extract_writing(None))
    monkeypatch.setattr(
        gvf_run,
        "step_publish_review",
        lambda **kw: pytest.fail("published despite a required stage failure"),
    )

    # --publish-review makes the VariantFeatures audit required; skipping it
    # without prior coverage is a stage failure, so the publish is refused.
    rc, run_dir = _run(tmp_path, publish_review=True, skip=[*QUIET, "vf-enrich"])

    assert rc == gvf_run.EXIT_STAGE_WARNINGS
    assert any(
        "publish-review refused" in w for w in _status(run_dir)["stage_warnings"]
    )


def _layers_failing_with_truncated_progression(**kwargs):
    outdir = kwargs["outdir"]
    outdir.mkdir(parents=True, exist_ok=True)
    (outdir / "progression.json").write_text('{"progression": [{"lay', "utf-8")
    kwargs["stage_failures"].append("recovery layers: clinvar layer: exited 1")
    return outdir / "progression.csv"


def test_unreadable_report_input_is_a_warning_not_a_lost_status(tmp_path, monkeypatch):
    monkeypatch.setattr(gvf_run, "step_extract", _extract_writing(None))
    monkeypatch.setattr(
        gvf_run, "step_layers", _layers_failing_with_truncated_progression
    )

    rc, run_dir = _run(
        tmp_path, skip=["source-qc", "paper-final-check", "metadata-backfill"]
    )

    assert rc == gvf_run.EXIT_STAGE_WARNINGS
    status = _status(run_dir)
    assert status["exit_code"] == gvf_run.EXIT_STAGE_WARNINGS
    assert status["stage_failures"] == ["recovery layers: clinvar layer: exited 1"]
    progression = run_dir / "layers" / "progression.json"
    assert any(
        str(progression) in warning and "could not read" in warning
        for warning in status["stage_warnings"]
    )
    # The report is still written with what could be read.
    report = (run_dir / "RUN_REPORT.md").read_text(encoding="utf-8")
    assert "## Stage Failures" in report
    assert f"`{progression}` could not be read" in report


def test_report_crash_keeps_the_status_and_exit_code(tmp_path, monkeypatch, caplog):
    monkeypatch.setattr(gvf_run, "step_extract", _extract_writing(None))
    monkeypatch.setattr(
        gvf_run, "step_layers", _layers_failing_with_truncated_progression
    )

    def broken_report(**kwargs):
        raise ValueError("unrenderable")

    monkeypatch.setattr(gvf_run, "step_report", broken_report)

    rc, run_dir = _run(
        tmp_path, skip=["source-qc", "paper-final-check", "metadata-backfill"]
    )

    assert rc == gvf_run.EXIT_STAGE_WARNINGS
    status = _status(run_dir)
    assert status["stage_failures"] == ["recovery layers: clinvar layer: exited 1"]
    assert (
        "RUN_REPORT.md could not be written: unrenderable" in (status["stage_warnings"])
    )
    assert str(run_dir / "RUN_REPORT.md") not in status["summary"]["look_at"]
    logged = "\n".join(record.getMessage() for record in caplog.records)
    assert "GVF RUN SUMMARY — TESTGENE: INCOMPLETE" in logged


# --- B7: no institutional access is a first-class mode -----------------------


def test_no_proxy_runs_in_open_access_mode_without_probing(tmp_path, monkeypatch):
    monkeypatch.delenv("GVF_PREFLIGHT_SKIP", raising=False)
    monkeypatch.setattr(gvf_run, "_institutional_proxy_configured", lambda: False)
    import cli.institutional_preflight as ip

    monkeypatch.setattr(
        ip,
        "probe_institutional_access",
        lambda **kw: pytest.fail("probed a proxy that is not configured"),
    )

    def fake_extract(*, gene, output_dir, **_kwargs):
        run_dir = Path(output_dir) / gene / "run1"
        harvest = run_dir / "pmc_fulltext"
        harvest.mkdir(parents=True)
        _make_db(run_dir / f"{gene}.db", 1)
        (harvest / "111_FULL_CONTEXT.md").write_text("# MAIN TEXT\n" + "x" * 50)
        (harvest / "222_FULL_CONTEXT.md").write_text(
            "# ABSTRACT-ONLY FALLBACK\n\nabstract"
        )
        with (harvest / "abstract_only_fallback.csv").open("w", newline="") as fh:
            writer = csv.writer(fh)
            writer.writerow(["PMID", "Reason", "Output_Path", "Timestamp"])
            writer.writerow(["222", "Wiley paywall; no open copy", "", ""])
        return run_dir

    monkeypatch.setattr(gvf_run, "step_extract", fake_extract)

    def fake_qc(gene, run_dir, outdir, stage_failures=None):
        outdir.mkdir(parents=True, exist_ok=True)
        summary = outdir / "summary.json"
        summary.write_text(json.dumps({"pmid_coverage": {}}), encoding="utf-8")
        return summary

    monkeypatch.setattr(gvf_run, "step_source_qc", fake_qc)
    monkeypatch.setattr(gvf_run, "step_source_recovery", lambda **kw: None)

    rc, run_dir = _run(
        tmp_path,
        source_recovery=True,
        skip=["layers", "paper-final-check", "metadata-backfill"],
    )

    assert rc == 0
    status = _status(run_dir)
    assert status["summary"]["institutional_access"]["mode"] == "open_access"
    rows = list(csv.DictReader((run_dir / gvf_run.NOT_ACQUIRED_CSV).open()))
    assert rows == [
        {
            "pmid": "222",
            "reason": "Wiley paywall; no open copy",
            "institutional_access": "open_access",
        }
    ]
    report = (run_dir / "RUN_REPORT.md").read_text(encoding="utf-8")
    assert "open_access" in report and "not_acquired.csv" in report


def test_block_message_names_the_refresh_commands(monkeypatch):
    import cli.institutional_preflight as ip

    monkeypatch.setenv("GVF_EZPROXY_HOST", "login.proxy.example.edu")
    report = ip.AccessReport(
        viable=False,
        should_block=True,
        ezproxy_configured=True,
        ezproxy_env_var="GVF_EZPROXY_HOST",
        login_redirect=True,
        reason="the session cookie is expired",
    )

    message = ip.format_block_message(report)

    assert "scripts/ezproxy_relogin.py" in message
    assert "scripts/check_ezproxy.py" in message
    assert "https://login.proxy.example.edu/login?url=" in message
    assert "remove GVF_EZPROXY_HOST" in message
    assert "vanderbilt" not in message.lower()


def test_module_doc_lists_the_exit_codes():
    doc = " ".join(gvf_run.__doc__.split())
    assert "an unknown --skip token" in doc
    assert "5 a configured institutional proxy has no live session" in doc
