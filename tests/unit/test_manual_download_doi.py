"""Legacy Wiley identifiers in manual queues must include their complete item number."""

import json
from urllib.parse import unquote

import pytest

from cli.manual_downloads import _article_doi, _queue_rows


@pytest.mark.parametrize(
    "doi",
    [
        "10.1002/1098-1004(200006)15:6<582::AID-HUMU18>3.0.CO;2-P",
        "10.1002/1096-8628(20010201)98:4<348::aid-ajmg1109>3.0.co;2-a",
    ],
)
def test_wiley_citation_repairs_prefix_and_preserves_encoded_link(tmp_path, doi):
    pmid = "123"
    prefix = doi.split("<")[0]
    harvest = tmp_path / "pmc_fulltext"
    harvest.mkdir()
    (harvest / f"{pmid}_artifacts.json").write_text(json.dumps({"doi": prefix}))
    abstracts = tmp_path / "abstract_json"
    abstracts.mkdir()
    (abstracts / f"{pmid}.json").write_text(
        json.dumps(
            {
                "abstract": f"1. Saved journal. doi: \n{doi}.\n\nThe abstract cites doi: 10.1234/reference.",
            }
        )
    )
    (row,) = _queue_rows(tmp_path, [pmid])
    assert row["DOI"] == doi
    assert "%3C" in row["URL"] and "%3E" in row["URL"]
    assert unquote(row["URL"]) == "https://doi.org/" + doi
    assert _article_doi((doi,), "") == doi

    # A reference paragraph cannot repair a truncated article citation.
    assert _article_doi((prefix,), f"1. Journal 2000.\n\nReferences: doi: {doi}.") == ""
