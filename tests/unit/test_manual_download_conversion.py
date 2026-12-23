"""A manually delivered paper must remain usable through GVF's actual replay path."""

import json
from types import SimpleNamespace

from cli import fetch_manager
from harvesting.supplement_fold import FOLD_BEGIN
from scripts.refresh_run_db import discover_source_files


PMID = "123456"
ARTICLE = (
    "## Methods\n\nThe cohort included patients with clinical follow-up.\n\n## Results\n"
    + "This paper reports the study population and records the measured clinical outcomes. "
    * 25
)


def test_article_and_table_survive_conversion_replay_and_retry(tmp_path):
    main = tmp_path / f"{PMID}_Main_Text.txt"
    main.write_text(ARTICLE)
    table = tmp_path / f"{PMID}_Supp_Data.tsv"
    table.write_text("sample\tresult\nA\tpositive\nB\tnegative\n")
    context = tmp_path / f"{PMID}_FULL_CONTEXT.md"
    context.write_text("# ABSTRACT-ONLY FALLBACK\n")
    outdated = tmp_path / f"{PMID}_DATA_ZONES.md"
    outdated.write_text("obsolete condensed source " * 100)
    artifact = tmp_path / f"{PMID}_artifacts.json"
    artifact.write_text(
        json.dumps(
            {"pmid": PMID, "doi": "10.1234/article", "figures": [{"label": "Figure 1"}]}
        )
    )

    assert fetch_manager.convert_to_markdown(PMID, tmp_path) == str(context)
    folded = context.read_text()
    assert ARTICLE.strip() in folded and folded.count(FOLD_BEGIN) == 1
    assert "positive" in folded and "negative" in folded
    assert (tmp_path / f"{PMID}_supplements" / table.name).is_file()
    assert discover_source_files(tmp_path)[PMID] == context
    assert not outdated.exists()
    first_time = context.stat().st_mtime_ns
    status = tmp_path / "pmid_status" / f"{PMID}.json"
    first_status = status.read_bytes()
    assert json.loads(first_status)["source"] == "manual_download"
    manifest = json.loads(artifact.read_text())
    assert manifest["doi"] == "10.1234/article" and manifest["figures"] == [
        {"label": "Figure 1"}
    ]
    assert manifest["main_text"]["source"] == "manual_download"
    assert manifest["summary"]["supplement_count"] == 1

    assert fetch_manager.convert_to_markdown(PMID, tmp_path) == str(context)
    assert context.read_text() == folded and context.stat().st_mtime_ns == first_time
    assert (
        json.loads(artifact.read_text()) == manifest
        and status.read_bytes() == first_status
    )


def test_supplement_only_preserves_harvested_body_and_existing_supplements(tmp_path):
    context = tmp_path / f"{PMID}_FULL_CONTEXT.md"
    context.write_text(ARTICLE)
    supplements = tmp_path / f"{PMID}_supplements"
    supplements.mkdir()
    (supplements / "publisher.csv").write_text("publisher,data\na,b\n")
    (tmp_path / f"{PMID}_Supplement_Text.txt").write_text("new supplementary data\n")
    assert fetch_manager.convert_to_markdown(PMID, tmp_path) == str(context)
    result = context.read_text()
    assert (
        ARTICLE.strip() in result
        and "publisher,data" in result
        and "new supplementary data" in result
    )
    assert fetch_manager.convert_to_markdown(PMID, tmp_path) == str(context)
    assert result == context.read_text()


def test_bad_conversion_leaves_existing_packet_and_failed_downloads(tmp_path):
    article = tmp_path / f"{PMID}_Main_Text.pdf"
    article.write_text("not a PDF")
    context = tmp_path / f"{PMID}_FULL_CONTEXT.md"
    context.write_text(ARTICLE)
    assert fetch_manager.convert_to_markdown(PMID, tmp_path) is None
    assert context.read_text() == ARTICLE and article.exists()


def test_unconvertible_supplement_stays_available_and_does_not_replace_source(tmp_path):
    context = tmp_path / f"{PMID}_FULL_CONTEXT.md"
    context.write_text(ARTICLE)
    supplement = tmp_path / f"{PMID}_Supplement_1.pdf"
    supplement.write_bytes(b"not a PDF")
    assert fetch_manager.convert_to_markdown(PMID, tmp_path) is None
    assert context.read_text() == ARTICLE
    rejected = list(
        (tmp_path / f"{PMID}_manual_rejected" / supplement.name).glob(
            f"*/{supplement.name}"
        )
    )
    assert len(rejected) == 1 and rejected[0].read_bytes() == b"not a PDF"
    assert not (tmp_path / f"{PMID}_artifacts.json").exists()
    (tmp_path / f"{PMID}_Main_Text.txt").write_text(ARTICLE)
    assert fetch_manager.convert_to_markdown(PMID, tmp_path) is None

    # A corrected delivery takes the original slot and completes the same row.
    import fitz

    with fitz.open() as doc:
        page = doc.new_page()
        page.insert_text(
            (40, 40),
            f"Supplementary Table 1 for PMID {PMID}.\nSample A had a positive result.",
        )
        doc.save(supplement)
    assert fetch_manager.convert_to_markdown(PMID, tmp_path) == str(context)
    assert "positive result" in context.read_text()
    assert rejected[0].read_bytes() == b"not a PDF"


def test_supplement_alone_cannot_fabricate_article(tmp_path):
    (tmp_path / f"{PMID}_Supp_Data.csv").write_text("sample,reading\n" * 100)
    assert fetch_manager.convert_to_markdown(PMID, tmp_path) is None
    assert not (tmp_path / f"{PMID}_FULL_CONTEXT.md").exists()


def test_truncated_rescout_retires_stale_results(tmp_path, monkeypatch):
    context = tmp_path / f"{PMID}_FULL_CONTEXT.md"
    context.write_text(ARTICLE)
    md = tmp_path / f"{PMID}_DATA_ZONES.md"
    assert fetch_manager.run_data_scout(PMID, tmp_path, "SCN5A") == str(md)
    assert json.loads(md.with_suffix(".json").read_text())["pmid"] == PMID
    monkeypatch.setattr(
        fetch_manager.GeneticDataScout,
        "scan",
        lambda *a, **k: SimpleNamespace(scan_truncated=True),
    )
    assert fetch_manager.run_data_scout(PMID, tmp_path, "SCN5A") is None
    assert not md.exists() and not md.with_suffix(".json").exists()
    assert discover_source_files(tmp_path)[PMID] == context


def test_manual_conversion_leaves_linked_targets_untouched(tmp_path):
    harvest = tmp_path / "harvest"
    harvest.mkdir()
    old = tmp_path / "old.md"
    old.write_text("# ABSTRACT-ONLY FALLBACK")
    output = harvest / f"{PMID}_FULL_CONTEXT.md"
    output.symlink_to(old)
    (harvest / f"{PMID}_CLEANED.md").symlink_to(old)
    old_artifact = tmp_path / "old.json"
    old_artifact.write_text('{"source":"abstract_only_fallback"}')
    (harvest / f"{PMID}_artifacts.json").symlink_to(old_artifact)
    (harvest / f"{PMID}_Main_Text.txt").write_text(ARTICLE)
    foreign = tmp_path / "foreign-status"
    foreign.mkdir()
    (harvest / "pmid_status").symlink_to(foreign, target_is_directory=True)

    assert fetch_manager.convert_to_markdown(PMID, harvest) is None
    assert not list(foreign.iterdir()) and output.is_symlink()
    (harvest / "pmid_status").unlink()
    assert fetch_manager.convert_to_markdown(PMID, harvest) == str(output)
    assert not output.is_symlink() and ARTICLE.strip() in output.read_text()
    assert old.read_text() == "# ABSTRACT-ONLY FALLBACK"
    assert old_artifact.read_text() == '{"source":"abstract_only_fallback"}'


def test_delivered_article_replaces_supplement_only_shell_and_keeps_embedded_data(
    tmp_path,
):
    from cli.manual_downloads import has_manual_article_body
    from harvesting.supplement_fold import FOLD_END
    from pipeline.source_quality import is_usable_fulltext_source

    packet = tmp_path / f"{PMID}_FULL_CONTEXT.md"
    table = (
        "# SUPPLEMENTAL FILE 1: recovered.tsv\n" + "| p.Arg12Gly | Patient 1 |\n" * 80
    )
    packet.write_text(
        f"No usable article body recovered; supplement-only recovery.\n{FOLD_BEGIN}\n{table}{FOLD_END}\n"
    )
    assert is_usable_fulltext_source(packet) and not has_manual_article_body(packet)
    (tmp_path / f"{PMID}_Main_Text.txt").write_text(ARTICLE)
    (tmp_path / f"{PMID}_Supp_Data.csv").write_text("new,table\nA,positive\n")

    assert fetch_manager.convert_to_markdown(PMID, tmp_path) == str(packet)
    assert has_manual_article_body(packet)
    text = packet.read_text()
    assert ARTICLE.strip() in text and table in text and text.count(FOLD_BEGIN) == 1
    assert "supplement-only recovery" not in text and "A,positive" in text
    assert fetch_manager.convert_to_markdown(PMID, tmp_path) == str(packet)
    assert packet.read_text() == text
