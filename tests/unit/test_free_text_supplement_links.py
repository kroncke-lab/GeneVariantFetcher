"""Advertised-but-unfetched supplements are counted as missing, not downloaded.

When a publisher API returns the article body, the DOI-page scrape only lists
supplement links. Those must not be logged as downloaded, and they must be
written in the ``_link_:`` form the linked-supplement recovery reads back.
"""

from __future__ import annotations

import csv

from harvesting.free_text_flow import initialize_free_text_access
from harvesting.supplement_link_resolver import parse_links_from_markdown


class _PMC:
    def is_free_full_text(self, pmid):
        return False, None


class _Provider:
    def __init__(self, elsevier=False):
        self.is_available = elsevier
        self._elsevier = elsevier

    def is_elsevier_doi(self, doi):
        return self._elsevier

    def is_springer_doi(self, doi):
        return False

    def is_wiley_doi(self, doi):
        return False


class _Resolver:
    def resolve_and_scrape_supplements(self, doi, pmid, scraper):
        return [
            {"name": "Table S1", "url": "https://cdn.example.org/s/mmc1.xlsx"},
            {"name": "Table S2", "url": "https://cdn.example.org/s/mmc2.docx"},
        ]


class _Logger:
    def warning(self, msg):
        return None


def test_advertised_supplements_are_links_not_downloads(tmp_path):
    success_log = tmp_path / "successful_downloads.csv"
    success_log.write_text("PMID,PMCID,Supplements_Downloaded\n")
    body = "# MAIN TEXT\n\n" + ("The KCNQ1 cohort carried p.Val254Met. " * 40)

    state = initialize_free_text_access(
        pmid="123",
        doi="10.1016/j.example.2020.01.001",
        output_dir=tmp_path,
        success_log=success_log,
        pmc_api=_PMC(),
        converter=object(),
        elsevier_api=_Provider(elsevier=True),
        springer_api=_Provider(),
        wiley_api=_Provider(),
        try_elsevier_api=lambda doi, pmid: (body, None),
        try_springer_api=lambda doi, pmid: (None, None),
        try_wiley_api=lambda doi, pmid: (None, None),
        doi_resolver=_Resolver(),
        scraper=object(),
        write_pmid_status=lambda pmid, status, details: None,
        log_paywalled=lambda pmid, reason, url: None,
        logger=_Logger(),
    )

    assert state.early_result is not None and state.early_result[0] is True
    rows = list(csv.DictReader(success_log.open()))
    assert rows[-1]["Supplements_Downloaded"] == "0"
    full_context = (tmp_path / "123_FULL_CONTEXT.md").read_text()
    assert "[Available at:" not in full_context
    links = parse_links_from_markdown(full_context)
    assert [link.href for link in links] == [
        "https://cdn.example.org/s/mmc1.xlsx",
        "https://cdn.example.org/s/mmc2.docx",
    ]

    # gvf-run's linked-supplement recovery now queues both for download.
    from scripts.fetch_linked_supplements import discover_targets

    (target,) = discover_targets(
        tmp_path / "no_corpus", harvest_dir=tmp_path, genes={"KCNQ1"}
    )
    assert target.pmid == "123"
    assert len(target.links) == 2
