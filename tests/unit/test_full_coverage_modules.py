import itertools
import json
import sqlite3
import types

from pipeline.carrier_guard import apply_carrier_guard
from pipeline.full_coverage import run_walk_to_taper

_COMPLETED = itertools.count()


def test_carrier_guard_quarantines_and_nulls_implausible_counts(tmp_path):
    db = tmp_path / "gene.db"
    con = sqlite3.connect(db)
    con.execute(
        """CREATE TABLE penetrance_data (
            penetrance_id INTEGER PRIMARY KEY AUTOINCREMENT,
            variant_id INTEGER,
            pmid TEXT,
            total_carriers_observed INTEGER,
            affected_count INTEGER,
            unaffected_count INTEGER,
            uncertain_count INTEGER,
            penetrance_percentage REAL
        )"""
    )
    con.execute(
        """INSERT INTO penetrance_data (
            variant_id, pmid, total_carriers_observed, affected_count,
            unaffected_count, uncertain_count, penetrance_percentage
        ) VALUES (1, '123', 565000, 10, 2, 1, 75.0)"""
    )
    con.commit()
    con.close()

    result = apply_carrier_guard(db, threshold=100_000)

    assert result["guarded"] == 1
    con = sqlite3.connect(db)
    row = con.execute(
        """SELECT total_carriers_observed, affected_count, unaffected_count,
                  uncertain_count, penetrance_percentage
           FROM penetrance_data"""
    ).fetchone()
    assert row == (None, None, None, None, None)
    audit = con.execute(
        """SELECT total_carriers_observed, threshold, reason
           FROM carrier_guard_quarantine"""
    ).fetchone()
    assert audit[0] == 565000
    assert audit[1] == 100_000
    assert "plausible per-variant ceiling" in audit[2]
    con.close()


def test_walk_to_taper_passes_offset_and_workers(tmp_path, monkeypatch):
    run_dir = tmp_path / "run"
    priority_dir = run_dir / "extraction_priority"
    priority_dir.mkdir(parents=True)
    (priority_dir / "priority_candidates.tsv").write_text(
        "pmid\tscore\n1\t1\n2\t1\n3\t1\n",
        encoding="utf-8",
    )
    db = run_dir / "GENE.db"
    db.write_text("")
    commands = []

    def fake_run(cmd, **kwargs):
        commands.append((cmd, kwargs))
        return types.SimpleNamespace(returncode=0)

    monkeypatch.setattr("pipeline.full_coverage._distinct_variants", lambda db: 10)
    monkeypatch.setattr("pipeline.full_coverage.subprocess.run", fake_run)

    result = run_walk_to_taper(
        "GENE",
        run_dir,
        model="azure_ai/gpt-5.4",
        max_workers=7,
        step=1,
        start_offset=2,
        min_new_variants=99,
        patience=1,
    )

    assert result["walked"] is True
    assert result["start_offset"] == 2
    assert len(commands) == 1
    cmd = commands[0][0]
    assert "--priority-offset" in cmd
    assert cmd[cmd.index("--priority-offset") + 1] == "2"
    assert "--max-workers" in cmd
    assert cmd[cmd.index("--max-workers") + 1] == "7"
    assert (priority_dir / "full_coverage_walk_summary.json").exists()


PARTIAL = {"migration_successful": 2, "migration_failed": 1}
CLEAN = {"migration_successful": 3, "migration_failed": 0}
FAILED_PAPERS = {"papers_extracted": 0, "papers_extraction_failed": 4}


def _summary(offset, stats):
    return {
        "priority_offset": offset,
        "top_n": 1,
        "stats": stats,
        "completed_at": f"2026-11-15T00:00:00.{next(_COMPLETED):06d}",
    }


def _manifest(stats):
    incomplete = stats.get("migration_failed") or stats.get("migration_error")
    return {
        "status": (
            "priority_extraction_incomplete"
            if incomplete
            else "priority_extraction_complete"
        ),
        "statistics": stats,
    }


def _write_batch_outputs(run_dir, cmd, outcome, stamp=None):
    """What run_priority_extraction.py leaves for one batch: nothing when it
    stops before starting (``None``), a failed manifest when extraction fails,
    and a summary plus a final manifest once it reaches its import. ``stamp``
    maps the batch's offset to the offset its summary carries instead."""
    if outcome is None:
        return
    manifest = run_dir / "run_manifest.json"
    if outcome == "extraction_failed":
        manifest.write_text(
            json.dumps({"status": "priority_extraction_failed"}), encoding="utf-8"
        )
        return
    offset = int(cmd[cmd.index("--priority-offset") + 1])
    if stamp is not None:
        offset = stamp(offset)
    (run_dir / "extraction_priority" / "priority_extraction_summary.json").write_text(
        json.dumps(_summary(offset, outcome)), encoding="utf-8"
    )
    manifest.write_text(json.dumps(_manifest(outcome)), encoding="utf-8")


def _walk_batches(tmp_path, monkeypatch, batches, *, earlier=None, stamp=None):
    """Walk three one-paper batches, each a ``(returncode, outcome)`` pair (see
    ``_write_batch_outputs``, which also takes ``stamp``). ``earlier`` is the
    import stats of a batch an earlier walk over the same run directory left on
    disk at offset 0."""
    run_dir = tmp_path / "run"
    priority_dir = run_dir / "extraction_priority"
    priority_dir.mkdir(parents=True)
    (priority_dir / "priority_candidates.tsv").write_text(
        "pmid\tscore\n1\t1\n2\t1\n3\t1\n",
        encoding="utf-8",
    )
    (run_dir / "GENE.db").write_text("")
    if earlier is not None:
        (priority_dir / "priority_extraction_summary.json").write_text(
            json.dumps(_summary(0, earlier)), encoding="utf-8"
        )
        (run_dir / "run_manifest.json").write_text(
            json.dumps(_manifest(earlier)), encoding="utf-8"
        )
    batches = iter(batches)

    def fake_run(cmd, **kwargs):
        returncode, outcome = next(batches)
        _write_batch_outputs(run_dir, cmd, outcome, stamp)
        return types.SimpleNamespace(returncode=returncode)

    monkeypatch.setattr("pipeline.full_coverage._distinct_variants", lambda db: 10)
    monkeypatch.setattr("pipeline.full_coverage.subprocess.run", fake_run)
    return run_walk_to_taper(
        "GENE",
        run_dir,
        model="test/model",
        step=1,
        start_offset=0,
        min_new_variants=99,
        patience=5,
    )


def test_walk_continues_past_a_batch_whose_import_was_partial(tmp_path, monkeypatch):
    result = _walk_batches(
        tmp_path, monkeypatch, [(3, PARTIAL), (0, CLEAN), (0, CLEAN)]
    )

    assert result.get("stopped") != "error"
    assert [batch["returncode"] for batch in result["batch_results"]] == [3, 0, 0]
    assert result["batch_results"][0]["import_incomplete"] is True
    assert result["batch_results"][1]["import_incomplete"] is False


def test_walk_stops_when_a_batch_import_crashed_or_extraction_failed(
    tmp_path, monkeypatch
):
    crashed = _walk_batches(
        tmp_path / "crashed",
        monkeypatch,
        [
            (3, {"migration_failed": 0, "migration_error": "database is locked"}),
            (0, CLEAN),
            (0, CLEAN),
        ],
    )
    assert crashed["stopped"] == "error"
    assert len(crashed["batch_results"]) == 1
    assert crashed["batch_results"][0]["import_incomplete"] is False

    failed = _walk_batches(
        tmp_path / "failed",
        monkeypatch,
        [(3, "extraction_failed"), (0, CLEAN), (0, CLEAN)],
    )
    assert failed["stopped"] == "error"
    assert len(failed["batch_results"]) == 1


def test_walk_stops_on_a_batch_that_wrote_nothing_after_a_partial_one(
    tmp_path, monkeypatch
):
    """The partial batch's summary and manifest are still on disk when the next
    batch stops before writing its own; that batch's papers were never
    extracted, so the walk must not carry on as if it had imported them."""
    result = _walk_batches(tmp_path, monkeypatch, [(3, PARTIAL), (1, None), (0, CLEAN)])

    assert result["stopped"] == "error"
    assert [batch["returncode"] for batch in result["batch_results"]] == [3, 1]
    assert result["batch_results"][1]["import_incomplete"] is False


def test_a_partial_import_an_earlier_walk_left_is_not_this_batchs_result(
    tmp_path, monkeypatch
):
    result = _walk_batches(
        tmp_path, monkeypatch, [(1, None), (0, CLEAN), (0, CLEAN)], earlier=PARTIAL
    )

    assert result["stopped"] == "error"
    assert result["batch_results"][0]["import_incomplete"] is False


def test_a_partial_import_stamped_with_another_offset_is_not_this_batchs_result(
    tmp_path, monkeypatch
):
    """A new summary counts for a batch only when it carries the batch's own
    offset: one stamped with another offset says nothing about this window, so
    the nonzero exit stops the walk and the summary's counts are not taken."""
    result = _walk_batches(
        tmp_path,
        monkeypatch,
        [(3, {**PARTIAL, **FAILED_PAPERS}), (0, CLEAN), (0, CLEAN)],
        stamp=lambda offset: offset + 7,
    )

    assert result["stopped"] == "error"
    [batch] = result["batch_results"]
    assert batch["import_incomplete"] is False
    assert batch["papers_extracted"] is None
    assert batch["papers_extraction_failed"] is None


def test_walk_records_each_batchs_own_extraction_counts(tmp_path, monkeypatch):
    """A batch whose papers all fail extraction still exits 0, so its own
    summary is the only record; a batch that wrote no summary has no counts,
    not the counts of the batch before it."""
    result = _walk_batches(
        tmp_path,
        monkeypatch,
        [
            (0, {**CLEAN, **FAILED_PAPERS}),
            (0, {**CLEAN, "papers_extracted": 5, "papers_extraction_failed": 1}),
            (1, None),
        ],
    )

    assert result["stopped"] == "error"
    counts = [
        (batch["papers_extracted"], batch["papers_extraction_failed"])
        for batch in result["batch_results"]
    ]
    assert counts == [(0, 4), (5, 1), (None, None)]
    saved = json.loads(
        (
            tmp_path / "run" / "extraction_priority" / "full_coverage_walk_summary.json"
        ).read_text(encoding="utf-8")
    )
    assert saved["batch_results"] == result["batch_results"]


def test_counts_an_earlier_walk_left_are_not_this_batchs(tmp_path, monkeypatch):
    result = _walk_batches(
        tmp_path,
        monkeypatch,
        [(1, None), (0, CLEAN), (0, CLEAN)],
        earlier={**CLEAN, **FAILED_PAPERS},
    )

    [batch] = result["batch_results"]
    assert batch["papers_extraction_failed"] is None
