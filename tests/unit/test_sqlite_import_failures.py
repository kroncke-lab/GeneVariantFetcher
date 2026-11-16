"""Failed JSON-to-SQLite imports are counted and never reported as success."""

from __future__ import annotations

import hashlib
import json
import sqlite3
import sys
from types import SimpleNamespace

import pytest
from typer.testing import CliRunner

import cli
import cli.automated_workflow as workflow
import harvesting.migrate_to_sqlite as migrate
from harvesting.migrate_to_sqlite import create_database_schema
from scripts import refresh_recall, run_priority_extraction

# The one exit status a failed or incomplete SQLite import gets everywhere.
INCOMPLETE_IMPORT = 3


def _extraction(pmid: str, carriers: int = 25) -> dict:
    return {
        "paper_metadata": {"pmid": pmid, "title": "t", "journal": "j"},
        "variants": [
            {
                "gene_symbol": "KCNQ1",
                "protein_notation": "p.Val254Met",
                "penetrance_data": {"total_carriers_observed": carriers},
                "patients": {"count": carriers, "phenotype": "LQTS"},
            }
        ],
        "extraction_metadata": {"total_variants_found": 1},
    }


def test_migration_cli_exits_nonzero_when_a_file_fails(tmp_path, monkeypatch):
    extractions = tmp_path / "extractions"
    extractions.mkdir()
    (extractions / "KCNQ1_PMID_1000001.json").write_text(
        json.dumps(_extraction("1000001"))
    )
    (extractions / "KCNQ1_PMID_1000002.json").write_text("{not json")
    db = tmp_path / "KCNQ1.db"
    monkeypatch.setattr(
        sys,
        "argv",
        ["migrate_to_sqlite.py", "--data-dir", str(extractions), "--db", str(db)],
    )

    assert migrate.main() == INCOMPLETE_IMPORT
    rows = sqlite3.connect(db).execute("SELECT pmid FROM papers").fetchall()
    assert rows == [("1000001",)]


def test_import_exit_status_is_the_same_everywhere():
    assert workflow.EXIT_INCOMPLETE_IMPORT == INCOMPLETE_IMPORT
    assert run_priority_extraction.EXIT_INCOMPLETE_IMPORT == INCOMPLETE_IMPORT
    import cli.gvf_run as gvf_run

    assert gvf_run.EXIT_STAGE_WARNINGS == INCOMPLETE_IMPORT


def test_migration_failure_message_counts_rolled_back_files():
    assert workflow.migration_failure_message({}) is None
    assert (
        workflow.migration_failure_message(
            {"database_migration": {"failed": 0, "total_files": 3}}
        )
        is None
    )
    message = workflow.migration_failure_message(
        {"database_migration": {"failed": 2, "total_files": 9}}
    )
    assert message and "2 of 9 extraction file(s) failed" in message


def test_extract_command_exits_3_when_every_file_failed_to_import(
    monkeypatch, tmp_path
):
    # The workflow reports failure AND carries the import record: the import
    # code wins over the generic "workflow failed" exit 1.
    result = {
        "success": False,
        "error": "SQLite migration failed for all 4 extraction file(s)",
        "database_migration": {"successful": 0, "failed": 4, "total_files": 4},
    }
    monkeypatch.setenv("MODEL_PROVIDER", "azure")
    monkeypatch.setenv("AZURE_AI_API_KEY", "offline-test-key")
    monkeypatch.setenv("AZURE_AI_API_BASE", "https://offline.test/openai/v1")
    monkeypatch.setenv("NCBI_EMAIL", "ci@ncbi.test")
    monkeypatch.setattr(cli, "initialize_runtime", lambda: None)
    monkeypatch.setattr(
        cli, "automated_variant_extraction_workflow", lambda **kw: result
    )

    outcome = CliRunner().invoke(
        cli.app,
        ["extract", "SCN5A", "--email", "ci@ncbi.test", "--output", str(tmp_path)],
    )

    assert outcome.exit_code == INCOMPLETE_IMPORT, outcome.output
    assert "4 of 4 extraction file(s) failed" in outcome.output


@pytest.mark.parametrize("entrypoint", ["typer", "module"])
def test_extract_command_exits_nonzero_on_partial_import(
    monkeypatch, tmp_path, entrypoint
):
    result = {"database_migration": {"successful": 3, "failed": 1, "total_files": 4}}
    monkeypatch.setenv("MODEL_PROVIDER", "azure")
    monkeypatch.setenv("AZURE_AI_API_KEY", "offline-test-key")
    monkeypatch.setenv("AZURE_AI_API_BASE", "https://offline.test/openai/v1")
    monkeypatch.setenv("NCBI_EMAIL", "ci@ncbi.test")
    monkeypatch.setattr(cli, "initialize_runtime", lambda: None)
    monkeypatch.setattr(workflow, "initialize_runtime", lambda: None)
    monkeypatch.setattr(workflow, "has_llm_provider_key", lambda: True)
    monkeypatch.setattr(
        cli, "automated_variant_extraction_workflow", lambda **kw: result
    )
    monkeypatch.setattr(
        workflow, "automated_variant_extraction_workflow", lambda **kw: result
    )
    args = ["SCN5A", "--email", "ci@ncbi.test", "--output", str(tmp_path)]
    if entrypoint == "typer":
        outcome = CliRunner().invoke(cli.app, ["extract", *args])
        assert outcome.exit_code == workflow.EXIT_INCOMPLETE_IMPORT, outcome.output
        assert "1 of 4 extraction file(s) failed" in outcome.output
    else:
        monkeypatch.setattr(
            sys, "argv", ["automated_workflow", *args, "--tier-threshold", "1"]
        )
        with pytest.raises(SystemExit) as exc:
            workflow.main()
        assert exc.value.code == workflow.EXIT_INCOMPLETE_IMPORT


def _canonical_db(tmp_path, gene: str, pmid: str):
    staged = tmp_path / "canonical_extractions"
    staged.mkdir()
    (staged / f"{gene}_PMID_{pmid}.json").write_text(json.dumps(_extraction(pmid, 7)))
    db = tmp_path / f"{gene}.db"
    conn = create_database_schema(str(db))
    migrate.migrate_extraction_directory(conn, staged)
    conn.close()
    return db


def _carriers(db, pmid: str):
    return (
        sqlite3.connect(db)
        .execute(
            "SELECT total_carriers_observed FROM penetrance_data WHERE pmid=?", (pmid,)
        )
        .fetchall()
    )


def test_land_keeps_canonical_rows_for_a_paper_that_fails_to_import(tmp_path):
    canonical = _canonical_db(tmp_path, "KCNQ1", "1000001")
    staged = tmp_path / "staged"
    staged.mkdir()
    (staged / "KCNQ1_PMID_1000001.json").write_text("{not json")

    landed, failures = refresh_recall._land(
        "KCNQ1", canonical, staged, ["1000001", "1000002"]
    )

    assert len(failures) == 2
    assert failures[0].startswith("PMID 1000001: Failed to migrate")
    assert "PMID 1000002: staged extraction" in failures[1]
    # The failed paper's deletes were rolled back with its import.
    assert _carriers(landed, "1000001") == [(7,)]


def test_land_replaces_rows_for_a_paper_that_imports(tmp_path):
    canonical = _canonical_db(tmp_path, "KCNQ1", "1000001")
    staged = tmp_path / "staged"
    staged.mkdir()
    (staged / "KCNQ1_PMID_1000001.json").write_text(
        json.dumps(_extraction("1000001", 12))
    )

    landed, failures = refresh_recall._land("KCNQ1", canonical, staged, ["1000001"])

    assert failures == []
    assert _carriers(landed, "1000001") == [(12,)]


def _sha256(path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def test_incomplete_land_is_never_promoted(tmp_path, monkeypatch, capsys):
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    canonical = _canonical_db(run_dir, "KCNQ1", "1000001")
    before = _sha256(canonical)
    refresh_dir = run_dir / "refresh_20261114_000000"
    staged = refresh_dir / "staged_extractions"
    staged.mkdir(parents=True)
    (staged / "KCNQ1_PMID_1000001.json").write_text("{not json")
    (refresh_dir / "refresh_summary.json").write_text(
        json.dumps({"replay": {"successful_pmids": ["1000001"]}})
    )
    # Offline seams: no subprocess (bridge/refresh) and no scorer run. A
    # clean score would promote, so only the failed import can stop it.
    monkeypatch.setattr(refresh_recall, "_run", lambda cmd, label: None)
    monkeypatch.setattr(
        refresh_recall,
        "_score",
        lambda gene, db, gold_dir, outdir: {
            "recall": {
                "unique_variants": {"matched": 1, "gold": 1},
                "variant_rows": {"matched": 1, "gold": 1},
            }
        },
    )
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "refresh_recall.py",
            "--gene",
            "KCNQ1",
            "--run-dir",
            str(run_dir),
            "--workdir",
            str(tmp_path / "work"),
            "--skip-fetch",
            "--land",
        ],
    )

    assert refresh_recall.main() != 0
    assert "Land INCOMPLETE" in capsys.readouterr().out
    assert _sha256(canonical) == before
    assert not (run_dir / "KCNQ1.db.before_refresh_recall.db").exists()


def _priority_run(tmp_path, monkeypatch, migration: SimpleNamespace):
    run_dir = tmp_path / "run"
    (run_dir / "pmc_fulltext").mkdir(parents=True)
    (run_dir / "run_manifest.json").write_text(json.dumps({"status": "extracting"}))
    module = run_priority_extraction
    monkeypatch.setattr(module, "initialize_runtime", lambda: None)
    monkeypatch.setattr(module, "setup_logging", lambda **kw: None)
    monkeypatch.setattr(
        module,
        "extract_variants",
        lambda **kw: SimpleNamespace(
            success=True, stats={"papers_extracted": 3}, data={}, error=None
        ),
    )
    monkeypatch.setattr(
        module, "aggregate_data", lambda **kw: SimpleNamespace(stats={})
    )
    monkeypatch.setattr(module, "migrate_to_sqlite", lambda **kw: migration)
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "run_priority_extraction.py",
            "--gene",
            "KCNQ1",
            "--run-dir",
            str(run_dir),
            "--top-n",
            "3",
            "--skip-preprocess",
        ],
    )
    rc = module.main()
    manifest = json.loads((run_dir / "run_manifest.json").read_text())
    return rc, manifest


def test_priority_batch_with_a_partial_import_is_incomplete(tmp_path, monkeypatch):
    rc, manifest = _priority_run(
        tmp_path,
        monkeypatch,
        SimpleNamespace(success=True, stats={"successful": 2, "failed": 1}, error=None),
    )

    assert rc == INCOMPLETE_IMPORT
    assert manifest["status"] == "priority_extraction_incomplete"
    assert "1 extraction file(s) failed" in manifest["warnings"][-1]["message"]


def test_priority_batch_with_a_clean_import_completes(tmp_path, monkeypatch):
    rc, manifest = _priority_run(
        tmp_path,
        monkeypatch,
        SimpleNamespace(success=True, stats={"successful": 3, "failed": 0}, error=None),
    )

    assert rc == 0
    assert manifest["status"] == "priority_extraction_complete"


def _priority_batch_with_real_import(run_dir, monkeypatch, offset: int) -> int:
    """One full-coverage batch: extraction stubbed, the SQLite import real."""
    module = run_priority_extraction
    monkeypatch.setattr(module, "initialize_runtime", lambda: None)
    monkeypatch.setattr(module, "setup_logging", lambda **kw: None)
    monkeypatch.setattr(
        module,
        "extract_variants",
        lambda **kw: SimpleNamespace(
            success=True, stats={"papers_extracted": 1}, data={}, error=None
        ),
    )
    monkeypatch.setattr(
        module, "aggregate_data", lambda **kw: SimpleNamespace(stats={})
    )
    monkeypatch.setattr(
        sys,
        "argv",
        [
            "run_priority_extraction.py",
            "--gene",
            "KCNQ1",
            "--run-dir",
            str(run_dir),
            "--top-n",
            "1",
            "--priority-offset",
            str(offset),
            "--skip-preprocess",
        ],
    )
    return module.main()


def test_each_full_coverage_batch_imports_every_extraction_file(tmp_path, monkeypatch):
    """gvf-run checks only the newest batch's import. That is the import of
    record because each batch imports the whole extraction directory: a file
    that still fails is counted again, and one that now imports is stored."""
    import cli.gvf_run as gvf_run

    run_dir = tmp_path / "run"
    extractions = run_dir / "extractions"
    extractions.mkdir(parents=True)
    (run_dir / "pmc_fulltext").mkdir()
    (run_dir / "run_manifest.json").write_text(json.dumps({"status": "extracting"}))
    db = run_dir / "KCNQ1.db"

    def papers():
        return sorted(
            row[0] for row in sqlite3.connect(db).execute("SELECT pmid FROM papers")
        )

    (extractions / "KCNQ1_PMID_1000001.json").write_text(
        json.dumps(_extraction("1000001"))
    )
    (extractions / "KCNQ1_PMID_1000002.json").write_text("{not json")
    assert (
        _priority_batch_with_real_import(run_dir, monkeypatch, 0) == INCOMPLETE_IMPORT
    )

    # The next batch adds a paper; the broken file fails again and is counted.
    (extractions / "KCNQ1_PMID_1000003.json").write_text(
        json.dumps(_extraction("1000003"))
    )
    assert (
        _priority_batch_with_real_import(run_dir, monkeypatch, 1) == INCOMPLETE_IMPORT
    )
    assert papers() == ["1000001", "1000003"]
    failure = gvf_run._db_import_failure(run_dir, "KCNQ1", db)
    assert failure and "1 of 3 extraction file(s) failed" in failure

    # Once the file imports, a clean batch import means no paper is missing.
    (extractions / "KCNQ1_PMID_1000002.json").write_text(
        json.dumps(_extraction("1000002"))
    )
    assert _priority_batch_with_real_import(run_dir, monkeypatch, 2) == 0
    assert papers() == ["1000001", "1000002", "1000003"]
    assert gvf_run._db_import_failure(run_dir, "KCNQ1", db) is None
