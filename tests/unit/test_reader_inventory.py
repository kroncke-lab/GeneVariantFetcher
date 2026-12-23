"""No corpus, network or model dependencies."""

from pathlib import Path
import pytest
from scripts.audit_reader_inventory import partition, unique
from scripts.build_source_corpus import best_fulltext


def record(g, m):
    return dict(
        gene=g, pmid=m, source="example", source_sha256="abc", disposition="unread"
    )


def test_only_disjoint_partitions_allowed():
    a, b = record("KCNH2", 1), record("KCNQ1", "2")
    assert partition([a, b], [a], [b]) == {
        ("KCNH2", "1"): "balanced",
        ("KCNQ1", "2"): "remaining",
    }
    with pytest.raises(ValueError, match="duplicate"):
        unique([a, dict(a, pmid="1")])
    with pytest.raises(ValueError, match="overlap"):
        partition([a, b], [a], [dict(b, pmid="1")])
    with pytest.raises(ValueError, match="reconcile"):
        partition([a, b], [a], [])
    with pytest.raises(ValueError, match="source drift"):
        partition([a, b], [a], [dict(b, source_sha256="def")])


TITLE = (
    "# Example article\n\n## Methods\nStudy participants were evaluated at enrolment.\n"
)
BODY = (
    "## Results\nWe recorded the findings in Table 1.\n"
    + "We collected observations in the initial cohort. " * 135
    + "\n"
)
TABLE = "\n## Tables\n| Variant | Carriers |\n| --- | --- |\n| A123T | 2 |\n"


def make(directory: Path, text, **kw):
    directory.mkdir()
    ft = directory / "1_FULL_CONTEXT.md"
    ft.write_text(text)
    return dict(ft=ft, ft_size=ft.stat().st_size, usable=True, reusable=True, **kw)


def test_same_body_restored_table_beats_duplicate_text_in_either_order(tmp_path):
    old = make(tmp_path / "old", TITLE + BODY * 3, _corpus=True)
    rich = make(tmp_path / "new", TITLE + BODY + TABLE)
    assert rich["ft_size"] < old["ft_size"]
    for pair in ([old, rich], [rich, old]):
        assert best_fulltext(pair) == rich


def test_cannot_drop_prose_or_demote_usable_body(tmp_path):
    old = make(
        tmp_path / "old", TITLE + BODY * 3 + "There were three affected relatives."
    )
    other = make(tmp_path / "other", TITLE + BODY + TABLE)
    assert best_fulltext([old, other]) == old
    body = make(tmp_path / "equal", TITLE + BODY * 3)
    assert best_fulltext([body, dict(other, reusable=False)]) == body
    assert best_fulltext([body, dict(other, usable=False, reusable=False)]) == body


def test_no_table_or_only_folded_supplement_keeps_original(tmp_path):
    old = make(tmp_path / "old", TITLE + BODY * 3, _corpus=True)
    other = make(tmp_path / "other", TITLE + BODY + "\n## Tables\n")
    folded = make(
        tmp_path / "folded",
        TITLE + BODY + "\n<!-- GVF_FOLDED_SUPPLEMENTS_BEGIN -->\n" + TABLE,
    )
    assert best_fulltext([old, other, folded]) == old
    assert best_fulltext([dict(old, _corpus=False), old]) == old


RECOVERED = (
    "\n## FIGURE CAPTIONS\n### Figure 1\nKaplan-Meier estimate.\n"
    "\n# RECOVERED SUPPLEMENT PDF TEXT\n\nTable S1: List of Mutations\n\n"
    + "".join(
        f"      V{100 + i}L            DI-S{i % 6}            {i % 9 + 1}\n\n"
        for i in range(51)
    )
)


def test_corpus_packet_keeps_its_recovered_supplement(tmp_path):
    """SCN5A 27566755: a body-only re-acquisition replaced the mutation table.

    The recovered block is space-aligned PDF text, so it counts zero folded
    table rows, and it sits after the caption section, outside the prose the
    content rule compares. By content alone the new copy wins.
    """
    from scripts import build_source_corpus as builder

    old = make(tmp_path / "old", TITLE + BODY * 3 + RECOVERED, _corpus=True)
    rich = make(tmp_path / "new", TITLE + BODY + TABLE)
    assert builder._best_by_content([old, rich]) == rich

    builder.FOLD_LOSS_REFUSED.clear()
    for pair in ([old, rich], [rich, old]):
        assert best_fulltext(pair) == old
    assert len(builder.FOLD_LOSS_REFUSED) == 2
    assert str(old["ft"]) in builder.FOLD_LOSS_REFUSED[0]

    # A candidate that carries the block is a real upgrade and still wins.
    merged = make(tmp_path / "merged", TITLE + BODY + TABLE + RECOVERED)
    assert best_fulltext([old, merged]) == merged
    # Outside the corpus nothing is overwritten, so the content rule stands.
    assert best_fulltext([dict(old, _corpus=False), rich]) == rich
    assert len(builder.FOLD_LOSS_REFUSED) == 2


def test_unusable_packet_with_table_is_not_a_rescue(tmp_path):
    old = make(tmp_path / "old", TITLE + BODY * 3)
    stub = make(tmp_path / "stub", "# Abstract-only fallback\n" + TITLE + BODY + TABLE)
    assert best_fulltext([old, stub]) == old


def test_pending_split_never_leaks_a_publication():
    from scripts.partition_reader_release import split

    a, b, c = record("KCNQ1", 1), record("KCNH2", "1"), record("SCN5A", "3")
    screen = [
        dict(j, action="pass", reason="", observed_sha256="abc") for j in [a, b, c]
    ]
    screen[1].update(action="review", reason="table_reference_without_rows")
    send, held = split([a, b, c], screen)
    assert send == [c]
    assert [r["hold_reason"] for r in held] == [
        "other_gene_same_publication",
        "table_reference_without_rows",
    ]
    with pytest.raises(ValueError, match="cover"):
        split([a, b, c], screen[1:])
    screen[2]["action"] = "unscanned"
    with pytest.raises(ValueError, match="invalid screen"):
        split([a, b, c], screen)
    screen[0]["observed_sha256"] = "xyz"
    with pytest.raises(ValueError, match="unaligned packet"):
        split([a, b, c], screen)


def test_receipts_must_reproduce_source_render_model_and_usage(tmp_path, monkeypatch):
    import json
    from scripts.audit_reader_inventory import audit_one
    from benchmarks.codex_paper_eval import whole_paper_azure as azure

    job = dict(record("KCNQ1", "123"), prompt_sha256="prompt", input_tokens=10)
    answer = dict(
        gene="KCNQ1",
        pmid="123",
        request_binding=dict(
            source_sha256="abc",
            prompt_sha256="prompt",
            requested_model="gpt-6.2-sol",
            reasoning_effort="max",
        ),
        usage={"input_tokens": 10},
        model="gpt-6.2-sol",
        response_id="original",
    )
    saved = tmp_path / "123.json"
    saved.write_text(json.dumps(answer))
    monkeypatch.setattr(azure, "checked_resume", lambda *a, **kw: "resumed")
    raw = tmp_path / "receipts/123/attempt-a/response.json"
    raw.parent.mkdir(parents=True)
    raw.write_text(json.dumps(dict(id="original", usage=answer["usage"])))
    assert audit_one(job, saved)["raw_receipt"] == str(raw)
    for field, value, reason in [
        ("source_sha256", "def", "different_source"),
        ("prompt_sha256", "new", "different_render"),
        ("gene", "SCN5A", "wrong_identity"),
    ]:
        with pytest.raises(ValueError, match=reason):
            audit_one(dict(job, **{field: value}), saved)
    raw.write_text(json.dumps(dict(id="original", usage={})))
    with pytest.raises(ValueError, match="usage_disagreement"):
        audit_one(job, saved)
    raw.unlink()
    with pytest.raises(ValueError, match="ambiguous_receipt"):
        audit_one(job, saved)
