"""The audit reports metadata omissions, never converts them into recall."""

import json

import pytest

from scripts.audit_extraction_table_loss import audit


def test_overlapping_roots_and_cross_gene_rows_keep_target_counts(tmp_path):
    extraction_dir = tmp_path / "shard" / "extractions"
    extraction_dir.mkdir(parents=True)
    (extraction_dir / "BRCA2_PMID_12345.json").write_text(
        json.dumps(
            {
                "paper_metadata": {"pmid": "12345"},
                "variants": [{"gene_symbol": "BRCA1"}],
                "extraction_metadata": {
                    "table_merge_overflow": {
                        "candidate_count": 3000,
                        "deduped_count": 2500,
                        "selected_for_merge": 2000,
                        "omitted_after_dedupe": 500,
                    }
                },
            }
        )
    )
    summary = audit([tmp_path / "shard", extraction_dir], tmp_path / "out")
    assert summary["by_gene"] == {
        "BRCA2": {
            "extraction_artifacts": 1,
            "table_overflow_artifacts": 1,
            "table_truncated_artifacts": 1,
            "omitted_table_candidates": 500,
            "scanner_skip_artifacts": 0,
        }
    }
    assert "not distinct missed variants or recall" in summary["interpretation"]


def test_audit_distinguishes_no_recorded_loss_and_unreadable_artifact(tmp_path):
    extraction_dir = tmp_path / "extractions"
    extraction_dir.mkdir()
    (extraction_dir / "GCK_PMID_12345.json").write_text(
        json.dumps(
            {
                "paper_metadata": {"pmid": "12345", "gene_symbol": "GCK"},
                "variants": [],
                "extraction_metadata": {},
            }
        )
    )
    (extraction_dir / "GCK_PMID_54321.json").write_text("{bad")
    summary = audit([tmp_path], tmp_path / "out")
    assert summary["by_gene"]["GCK"]["table_truncated_artifacts"] == 0
    assert len(summary["read_errors"]) == 1
    assert "not proof of complete extraction" in summary["interpretation"]


def test_no_extractions_refuses_successful_empty_report(tmp_path):
    with pytest.raises(ValueError, match="No extraction JSON"):
        audit([tmp_path], tmp_path / "out")
