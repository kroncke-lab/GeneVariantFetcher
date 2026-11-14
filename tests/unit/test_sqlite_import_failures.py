"""Failed JSON-to-SQLite imports are counted and never reported as success."""

from __future__ import annotations

import json
import sqlite3
import sys

import pytest
from typer.testing import CliRunner

import cli
import cli.automated_workflow as workflow
import harvesting.migrate_to_sqlite as migrate
from harvesting.migrate_to_sqlite import create_database_schema
from scripts import refresh_recall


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

    assert migrate.main() == 1
    rows = sqlite3.connect(db).execute("SELECT pmid FROM papers").fetchall()
    assert rows == [("1000001",)]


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


@pytest.mark.parametrize("entrypoint", ["typer", "module"])
def test_extract_command_exits_nonzero_on_partial_import(
    monkeypatch, tmp_path, entrypoint
):
    result = {"database_migration": {"successful": 3, "failed": 1, "total_files": 4}}
    monkeypatch.setenv("MODEL_PROVIDER", "azure")
    monkeypatch.setenv("AZURE_AI_API_KEY", "offline-test-key")
    monkeypatch.setattr(cli, "initialize_runtime", lambda: None)
    monkeypatch.setattr(workflow, "initialize_runtime", lambda: None)
    monkeypatch.setattr(cli, "has_llm_provider_key", lambda: True)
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


def test_incomplete_land_is_never_promoted():
    message = refresh_recall._incomplete_land_message(["PMID 1: bad"])
    assert "Not promoting" in message and "PMID 1: bad" in message
