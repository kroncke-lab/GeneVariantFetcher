"""Tests for the canonical multi-gene recall runner."""

import sqlite3
import subprocess
import sys
from pathlib import Path

import pytest

from scripts.run_recall_suite import (
    build_gene_results,
    combine_fbeta,
    combine_mae,
    combine_precision,
    combine_recall,
    discover_gold_inputs,
    load_pmid_scope,
    parse_gold_pmid_overrides,
    run_gene_compare,
)


def _write_recall_csv(path):
    path.parent.mkdir(parents=True)
    path.write_text(
        "variant,pmid,carriers,affected,unaffected\n"
        "p.Arg1His,111,2,1,1\n"
        "p.Val2Met,222,1,1,0\n",
        encoding="utf-8",
    )


def _write_gvf_db(path):
    path.parent.mkdir(parents=True)
    conn = sqlite3.connect(path)
    try:
        cur = conn.cursor()
        cur.execute(
            """
            CREATE TABLE variants (
                variant_id INTEGER PRIMARY KEY,
                gene_symbol TEXT,
                cdna_notation TEXT,
                protein_notation TEXT,
                genomic_position TEXT
            )
            """
        )
        cur.execute(
            """
            CREATE TABLE variant_papers (
                variant_id INTEGER,
                pmid TEXT
            )
            """
        )
        cur.execute(
            """
            CREATE TABLE penetrance_data (
                variant_id INTEGER,
                pmid TEXT,
                total_carriers_observed INTEGER,
                affected_count INTEGER,
                unaffected_count INTEGER,
                uncertain_count INTEGER
            )
            """
        )
        cur.execute(
            """
            INSERT INTO variants
            (variant_id, gene_symbol, protein_notation, cdna_notation)
            VALUES (1, 'KCNQ1', 'p.Arg1His', 'c.2G>A')
            """
        )
        cur.execute("INSERT INTO variant_papers VALUES (1, '111')")
        cur.execute("INSERT INTO penetrance_data VALUES (1, '111', 2, 1, 1, 0)")
        conn.commit()
    finally:
        conn.close()


def test_discover_gold_inputs(tmp_path):
    gold_dir = tmp_path / "gold"
    _write_recall_csv(gold_dir / "normalized" / "KCNQ1_recall_input.csv")

    discovered = discover_gold_inputs(gold_dir)

    assert discovered == {"KCNQ1": gold_dir / "normalized" / "KCNQ1_recall_input.csv"}


def test_parse_and_load_gold_pmid_scope(tmp_path):
    scope = tmp_path / "pmids.txt"
    scope.write_text("111\n# none paper\n222\n", encoding="utf-8")
    parsed = parse_gold_pmid_overrides([f"BRCA2={scope}"])
    assert parsed == {"BRCA2": scope}
    assert load_pmid_scope(scope) == {"111", "222"}


def test_load_gold_pmid_scope_rejects_invalid_values(tmp_path):
    scope = tmp_path / "pmids.txt"
    scope.write_text("111\nnot-a-pmid\n", encoding="utf-8")
    with pytest.raises(ValueError, match="invalid PMID"):
        load_pmid_scope(scope)


def test_build_gene_results_scores_available_and_marks_missing(tmp_path):
    gold_dir = tmp_path / "gold"
    results_dir = tmp_path / "results"
    outdir = tmp_path / "metrics"
    gold_path = gold_dir / "normalized" / "KCNQ1_recall_input.csv"
    db_path = results_dir / "KCNQ1" / "run" / "KCNQ1_v2.db"
    _write_recall_csv(gold_path)
    _write_gvf_db(db_path)

    gene_results = build_gene_results(
        genes=["KCNQ1", "SCN5A", "RYR2"],
        gold_inputs={"KCNQ1": gold_path, "SCN5A": gold_path},
        db_overrides={},
        results_dir=results_dir,
        outdir=outdir,
        manifest={"genes": {"RYR2": {"note": "no per-PMID table"}}},
        variant_match_mode="fuzzy",
        fuzzy_threshold=0.80,
    )

    by_gene = {item["gene"]: item for item in gene_results}
    assert by_gene["KCNQ1"]["status"] == "scored"
    assert by_gene["SCN5A"]["status"] == "missing_db"
    assert by_gene["RYR2"]["status"] == "missing_gold"

    recall = by_gene["KCNQ1"]["summary"]["recall"]
    assert recall["variant_rows"]["matched"] == 1
    assert recall["variant_rows"]["gold"] == 2
    assert recall["patients"]["matched"] == 2
    assert recall["patients"]["gold"] == 3

    aggregate = combine_recall([by_gene["KCNQ1"]])
    assert aggregate["variant_rows"]["recall"] == 0.5
    assert aggregate["affected"]["recall"] == 0.5


def test_explicit_none_only_gold_scores_database_rows_as_extras(tmp_path):
    gold_path = tmp_path / "gold" / "normalized" / "KCNQ1_recall_input.csv"
    gold_path.parent.mkdir(parents=True)
    gold_path.write_text(
        "variant,pmid,carriers,affected,unaffected\n", encoding="utf-8"
    )
    db_path = tmp_path / "db" / "KCNQ1.db"
    _write_gvf_db(db_path)

    result = run_gene_compare(
        gene="KCNQ1",
        gold_path=gold_path,
        db_path=db_path,
        outdir=tmp_path / "out",
        curated_pmids={"111"},
        paper_exhaustive=True,
    )

    precision = result["summary"]["precision"]
    assert precision["matched_db"] == 0
    assert precision["extra_on_gold_pmids"] == 1
    assert precision["precision_vs_gold_pmids"] == 0.0


def test_combine_mae_aggregates_across_genes():
    """Aggregate MAE sums |err| and matched-N across genes, recomputes ratio."""
    scored = [
        {
            "summary": {
                "mae": {
                    "carriers": {"sum_abs_error": 10, "n_matched": 5, "mae": 2.0},
                    "affected": {"sum_abs_error": 3, "n_matched": 5, "mae": 0.6},
                    "unaffected": {"sum_abs_error": 0, "n_matched": 5, "mae": 0.0},
                }
            }
        },
        {
            "summary": {
                "mae": {
                    "carriers": {"sum_abs_error": 30, "n_matched": 15, "mae": 2.0},
                    "affected": {"sum_abs_error": 9, "n_matched": 15, "mae": 0.6},
                    "unaffected": {"sum_abs_error": 5, "n_matched": 15, "mae": 0.33},
                }
            }
        },
    ]

    agg = combine_mae(scored)

    assert agg["carriers"]["sum_abs_error"] == 40
    assert agg["carriers"]["n_matched"] == 20
    assert agg["carriers"]["mae"] == 2.0  # 40/20
    assert agg["unaffected"]["sum_abs_error"] == 5
    assert agg["unaffected"]["n_matched"] == 20
    assert agg["unaffected"]["mae"] == 0.25  # 5/20


def test_combine_mae_handles_missing_mae_blocks_safely():
    """Genes without MAE blocks (older summaries) must not crash combine_mae."""
    scored = [
        {"summary": {}},  # no mae block at all
        {"summary": {"mae": {"carriers": {"sum_abs_error": 4, "n_matched": 2}}}},
    ]
    agg = combine_mae(scored)
    assert agg["carriers"]["sum_abs_error"] == 4
    assert agg["carriers"]["n_matched"] == 2
    assert agg["carriers"]["mae"] == 2.0
    # Fields absent from any gene still produce a zero/n=0 block, not a KeyError
    assert agg["affected"]["n_matched"] == 0
    assert agg["affected"]["mae"] is None


def test_combine_precision_aggregates_across_genes():
    """Aggregate precision sums numerator + denominator, recomputes ratio."""
    scored = [
        {
            "summary": {
                "precision": {
                    "matched_db": 8,
                    "extra_on_gold_pmids": 2,
                    "counted_extra_on_gold_pmids": 1,
                    "precision_vs_gold_pmids": 0.8,
                    "precision_vs_counted_gold_pmids": 8 / 9,
                    "by_source_layer": {
                        "llm_table": {
                            "matched_db": 8,
                            "extra_on_gold_pmids": 2,
                            "counted_extra_on_gold_pmids": 1,
                        }
                    },
                }
            }
        },
        {
            "summary": {
                "precision": {
                    "matched_db": 2,
                    "extra_on_gold_pmids": 8,
                    "counted_extra_on_gold_pmids": 3,
                    "precision_vs_gold_pmids": 0.2,
                    "precision_vs_counted_gold_pmids": 0.4,
                    "by_source_layer": {
                        "clinvar": {
                            "matched_db": 2,
                            "extra_on_gold_pmids": 8,
                            "counted_extra_on_gold_pmids": 3,
                        }
                    },
                }
            }
        },
    ]

    agg = combine_precision(scored)

    assert agg["matched_db"] == 10
    assert agg["extra_on_gold_pmids"] == 10
    assert agg["counted_extra_on_gold_pmids"] == 4
    assert agg["precision_vs_gold_pmids"] == 0.5  # 10 / 20
    assert agg["precision_vs_counted_gold_pmids"] == pytest.approx(10 / 14)
    assert agg["by_source_layer"]["llm_table"]["precision_vs_gold_pmids"] == 0.8
    assert agg["by_source_layer"]["llm_table"][
        "precision_vs_counted_gold_pmids"
    ] == pytest.approx(8 / 9)
    assert agg["by_source_layer"]["clinvar"]["precision_vs_gold_pmids"] == 0.2
    assert agg["by_source_layer"]["clinvar"]["precision_vs_counted_gold_pmids"] == 0.4
    assert "NOT clean precision" in agg["note"]


def test_combine_precision_handles_missing_blocks_safely():
    """Genes whose summaries predate the precision block must not crash."""
    scored = [
        {"summary": {}},  # no precision block at all
        {"summary": {"precision": {"matched_db": 3, "extra_on_gold_pmids": 1}}},
    ]
    agg = combine_precision(scored)
    assert agg["matched_db"] == 3
    assert agg["extra_on_gold_pmids"] == 1
    assert agg["precision_vs_gold_pmids"] == 0.75


def test_combine_precision_propagates_exhaustive_scope():
    scored = [
        {
            "summary": {
                "precision": {
                    "curated_pmids": 2,
                    "paper_exhaustive": True,
                    "matched_db": 1,
                    "extra_on_gold_pmids": 1,
                }
            }
        },
        {
            "summary": {
                "precision": {
                    "curated_pmids": 3,
                    "paper_exhaustive": True,
                    "matched_db": 2,
                    "extra_on_gold_pmids": 0,
                }
            }
        },
    ]

    agg = combine_precision(scored)

    assert agg["curated_pmids"] == 5
    assert agg["paper_exhaustive"] is True
    assert agg["precision_vs_gold_pmids"] == 0.75
    assert "Paper-exhaustive precision" in agg["note"]


def test_combine_precision_none_when_no_denominator():
    """Empty / zero inputs yield a None ratio rather than dividing by zero."""
    assert combine_precision([])["precision_vs_gold_pmids"] is None
    zero = combine_precision(
        [{"summary": {"precision": {"matched_db": 0, "extra_on_gold_pmids": 0}}}]
    )
    assert zero["precision_vs_gold_pmids"] is None


def test_combine_fbeta_computes_recall_weighted_f2():
    """F2 = 5PR/(4P+R) on the headline metric, weighting recall 2x precision."""
    recall = {"unique_variants": {"matched": 6, "gold": 10, "recall": 0.6}}
    precision = {"precision_vs_gold_pmids": 0.9}
    fb = combine_fbeta(recall, precision)
    assert fb["metric"] == "unique_variants"
    assert fb["beta"] == 2.0
    # 5*0.9*0.6 / (4*0.9 + 0.6) = 2.7 / 4.2
    assert round(fb["fbeta_vs_gold_pmids"], 4) == 0.6429
    # recall-weighted: with R<P, F2 sits closer to recall than the F1 mean would
    f1 = 2 * 0.9 * 0.6 / (0.9 + 0.6)
    assert fb["fbeta_vs_gold_pmids"] < f1


def test_combine_fbeta_empty_when_inputs_missing():
    assert combine_fbeta({}, {"precision_vs_gold_pmids": 0.9}) == {}
    assert combine_fbeta({"unique_variants": {"recall": 0.8}}, {}) == {}
    assert combine_fbeta({"unique_variants": {"recall": 0.8}}, None) == {}


def test_combine_fbeta_zero_denominator_is_none():
    fb = combine_fbeta(
        {"unique_variants": {"recall": 0.0}}, {"precision_vs_gold_pmids": 0.0}
    )
    assert fb["fbeta_vs_gold_pmids"] is None


def test_help_exposes_hermetic_metric_only_rescore():
    repo = Path(__file__).resolve().parents[2]
    completed = subprocess.run(
        [sys.executable, "scripts/run_recall_suite.py", "--help"],
        cwd=repo,
        check=True,
        capture_output=True,
        text=True,
    )

    assert "--skip-disagreement-artifacts" in completed.stdout
    assert "hermetic metric-only rescore" in completed.stdout
    assert "--gold-pmids" in completed.stdout
    assert "--gold-paper-exhaustive" in completed.stdout


def test_recall_excludes_both_sides_of_reserved_links(tmp_path, monkeypatch):
    from scripts import run_recall_suite as suite

    gold = tmp_path / "gold" / "KCNQ1_recall_input.csv"
    db = tmp_path / "db" / "test.db"
    _write_recall_csv(gold)
    _write_gvf_db(db)
    monkeypatch.setattr(suite, "held_out", lambda p: str(p) == "111")
    kw = dict(gene="KCNQ1", gold_path=gold, db_path=db, outdir=tmp_path / "out")
    got = run_gene_compare(**kw)
    assert combine_recall([got])["variant_rows"]["gold"] == 1
    assert "111" not in (kw["outdir"] / "KCNQ1" / "discrepancies.csv").read_text()
    with pytest.raises(ValueError, match="reserved"):
        run_gene_compare(**kw, curated_pmids={"111"})
