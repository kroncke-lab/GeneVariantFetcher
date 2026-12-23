import json

import pytest

from benchmarks.codex_paper_eval import score_fulltext_panel as s


def test_reviewed_frameshift_requires_disambiguating_notation():
    target = {"aliases": ["c.5576_5579delTTAA", "p.Ile1859Lysfs*3"]}
    names = s.molecular_names(target)
    assert s.molecular_names({"variant": "p.I1859Kfs*3"}) & names
    assert not s.molecular_names({"variant": "p.I1859fs"}) & names
    assert not s.molecular_names({"variant": "c.5576_5580delTTAAA"}) & names


def test_verified_target_collapses_duplicate_agreement_and_abstains_when_counts_conflict():
    target = dict(
        gene="RYR2",
        pmid="1",
        variant="S3006R",
        carriers="1",
        affected="",
        unaffected="",
    )
    gold = [dict(variant="S3006R", carriers=1)] * 2
    pred = {"variants": [dict(variant="S3006R", carriers=n) for n in (1, 2)]}
    score = s.score_target(pred, target, gold)
    assert score["matched"] and score["cells"][0]["value"] is None
    assert score["cells"][0]["conflicting_values"]
    assert score["cells"][0]["status"] == "conflicting_values"
    with pytest.raises(ValueError, match="disagrees"):
        s.score_target(pred, target, [*gold, dict(variant="S3006R", carriers=3)])


@pytest.mark.parametrize(
    ("rows", "matched", "status"),
    [
        ([], False, "identity_missing"),
        ([{"variant": "c.572_576del"}], True, "field_null"),
        ([{"variant": "c.572_576del", "carriers": 1}], True, "supplied"),
        ([{"variant": "c.572_577del", "carriers": 1}], False, "identity_missing"),
    ],
)
def test_source_attested_alias_and_distinct_missingness(rows, matched, status):
    target = dict(
        gene="KCNQ1",
        pmid="25471708",
        variant="R192CFS91X",
        carriers="2",
        affected="",
        unaffected="",
        co_printed_alias="c.572_576del",
    )
    report = s.score_target(
        {"variants": rows}, target, [{"variant": "R192CFS91X", "carriers": 2}]
    )
    assert report["matched"] is matched
    assert report["cells"][0]["status"] == status


def test_mismatched_and_duplicate_prediction_receipts_fail(tmp_path):
    panel = {"1": {"gene": "SCN5A", "source_sha256": "correct"}}
    row = {"pmid": "1", "gene": "SCN5A", "source_sha256": "wrong", "variants": []}
    path = tmp_path / "predictions.json"
    path.write_text(json.dumps({"papers": [row]}))
    with pytest.raises(ValueError, match="another gene or source"):
        s.read_inputs([path], panel)
    row["source_sha256"] = "correct"
    path.write_text(json.dumps({"papers": [row, row]}))
    with pytest.raises(ValueError, match="Duplicate prediction"):
        s.read_inputs([path], panel)


def test_partial_score_accounts_for_all_missing_reference_units(tmp_path, monkeypatch):
    import csv

    packet = tmp_path / "article.txt"
    packet.write_text("Test source")
    digest = s.digest(packet.read_bytes())
    papers = [
        {"gene": "KCNH2", "pmid": p, "source": str(packet), "source_sha256": digest}
        for p in ("1", "2")
    ]
    manifest = tmp_path / "manifest.json"
    manifest.write_text(json.dumps({"papers": papers}))
    predictions = tmp_path / "predictions.json"
    predictions.write_text(json.dumps({"papers": [{**papers[0], "variants": []}]}))
    targets = tmp_path / "targets.tsv"
    fields = ["gene", "pmid", "variant", "carriers", "affected", "unaffected"]
    with targets.open("w", newline="") as f:
        writer = csv.DictWriter(f, fields, delimiter="\t")
        writer.writeheader()
        for p in papers:
            writer.writerow(
                dict(
                    gene="KCNH2",
                    pmid=p["pmid"],
                    variant="Y652X",
                    carriers=2,
                    affected=1,
                )
            )
    gold = dict(variant="Y652X", carriers=2, affected=1, unaffected=None)
    monkeypatch.setattr(s.ev, "load_gold", lambda _, gene, pmid: [gold] * int(pmid))
    monkeypatch.setattr(s.ev, "gold_csv_path", lambda *_: targets)
    out = tmp_path / "score"
    with pytest.raises(ValueError, match="No complete result"):
        s.score_panel(manifest, [predictions], out, targets, partial=False)
    s.score_panel(manifest, [predictions], out, targets, partial=True)
    result = json.loads((out / "score.json").read_text())
    assert result["missing_pmids"] == ["2"]
    assert result["missing_reference_rows_by_gene"]["KCNH2"] == 2
    assert result["missing_verified_cells_by_field"] == {
        "carriers": 1,
        "affected": 1,
        "unaffected": 0,
    }


def test_parenthesized_consequences_remain_distinct_and_known_aliases_match():
    from benchmarks.codex_paper_eval.run_eval import (
        matches,
        twin_identical,
        merge_notation_twins,
    )

    for matcher in (matches, twin_identical):
        assert matcher("p.(Ser11Arg)", "S11R", "SCN5A")
        assert not matcher("p.(Ser11Arg)", "p.(Arg34Cys)", "SCN5A")
        assert not matcher("p.(Ser11Arg)", "p.(Ser11Cys)", "SCN5A")
        for missing in ("", "p.()", "p.(?)", "unknown", "N/A"):
            assert not matcher(missing, missing, "SCN5A")
    variants = ["p.(Ser11Arg)", "p.(Arg34Cys)", "p.(Ser11Cys)", "S11R"]
    kept, twins = merge_notation_twins([{"variant": v} for v in variants], "SCN5A")
    assert [r["variant"] for r in kept] == variants[:3]
    assert twins == 1
