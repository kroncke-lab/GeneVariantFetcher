"""Abstracts are fetched in EFetch batches without changing any per-PMID file.

The fake NCBI below renders text replies the way PubMed numbers them: records
``1.``, ``2.``, ... separated by blank lines, each ending with its own ``PMID:``
line. A one-PMID reply is what the per-PMID fetch used to store, so every saved
abstract must equal it exactly.
"""

from __future__ import annotations

import io
import json
from pathlib import Path

import harvesting.abstracts as abstracts


def _record(pmid: str) -> str:
    return (
        f"Some J. 2020 Jan;1(1):1-2. doi: 10.1000/{pmid}.\n\n"
        f"Title of paper {pmid}.\n\n"
        "Author A(1), Author B.\n\n"
        "Author information: \n(1)Somewhere.\n\n"
        f"Background: carriers of a variant in paper {pmid}.\n"
        "Results: 1. first point; 2. second point.\n\n"
        f"DOI: 10.1000/{pmid}\n"
        f"PMID: {pmid}  [Indexed for MEDLINE]"
    )


def ncbi_reply(pmids: list[str], render=_record) -> str:
    return (
        "\n\n\n".join(
            f"{number}. {render(pmid)}" for number, pmid in enumerate(pmids, 1)
        )
        + "\n"
    )


class FakeEntrez:
    """Records each EFetch request and answers it like PubMed's text format."""

    def __init__(self, reply=ncbi_reply, fail_batches: bool = False):
        self.requests: list[list[str]] = []
        self.reply = reply
        self.fail_batches = fail_batches

    def efetch(self, *, db, id, rettype, retmode):
        assert (db, rettype, retmode) == ("pubmed", "abstract", "text")
        ids = id.split(",")
        self.requests.append(ids)
        if self.fail_batches and len(ids) > 1:
            raise RuntimeError("efetch unavailable")
        return io.StringIO(self.reply(ids))


def _install(monkeypatch, entrez: FakeEntrez, single=None):
    monkeypatch.setattr(abstracts.Entrez, "efetch", entrez.efetch)
    monkeypatch.setattr(
        abstracts,
        "batch_fetch_metadata",
        lambda pmids, email=None: {
            pmid: {"Title": f"Title of paper {pmid}", "Source": "Some J"}
            for pmid in pmids
        },
    )
    singles: list[str] = []

    def fetch_one(pmid, email=None):
        singles.append(pmid)
        if single is not None:
            return single(pmid)
        return ncbi_reply([pmid])

    monkeypatch.setattr(abstracts, "fetch_paper_abstract", fetch_one)
    return singles


def _saved_abstract(out: Path, pmid: str):
    return json.loads((out / f"{pmid}.json").read_text(encoding="utf-8"))["abstract"]


def test_abstracts_are_fetched_200_per_request_with_identical_files(
    monkeypatch, tmp_path
):
    pmids = [str(10_000_000 + n) for n in range(450)]
    entrez = FakeEntrez()
    singles = _install(monkeypatch, entrez)

    saved = abstracts.fetch_and_save_abstracts(pmids, str(tmp_path), email="t@lab.test")

    assert [len(batch) for batch in entrez.requests] == [200, 200, 50]
    assert singles == []
    assert set(saved) == set(pmids)
    for pmid in pmids:
        assert _saved_abstract(tmp_path, pmid) == ncbi_reply([pmid])


def test_a_pmid_the_batch_reply_omits_is_fetched_on_its_own(monkeypatch, tmp_path):
    def reply_without_second(ids):
        return ncbi_reply([pmid for pmid in ids if pmid != "222"])

    entrez = FakeEntrez(reply=reply_without_second)
    singles = _install(monkeypatch, entrez)

    abstracts.fetch_and_save_abstracts(["111", "222", "333"], str(tmp_path))

    assert singles == ["222"]
    for pmid in ("111", "222", "333"):
        assert _saved_abstract(tmp_path, pmid) == ncbi_reply([pmid])


def test_a_failed_batch_falls_back_to_per_pmid_requests_and_failures(
    monkeypatch, tmp_path
):
    entrez = FakeEntrez(fail_batches=True)
    singles = _install(
        monkeypatch,
        entrez,
        single=lambda pmid: None if pmid == "222" else ncbi_reply([pmid]),
    )

    saved = abstracts.fetch_and_save_abstracts(["111", "222", "333"], str(tmp_path))

    assert singles == ["111", "222", "333"]
    assert set(saved) == {"111", "222", "333"}
    assert _saved_abstract(tmp_path, "111") == ncbi_reply(["111"])
    assert _saved_abstract(tmp_path, "222") is None


def test_an_ambiguous_reply_is_not_split(monkeypatch, tmp_path):
    def record_with_second_pmid_line(pmid):
        return _record(pmid) + "\nPMID: 99999999"

    entrez = FakeEntrez(
        reply=lambda ids: ncbi_reply(ids, render=record_with_second_pmid_line)
    )
    singles = _install(monkeypatch, entrez)

    abstracts.fetch_and_save_abstracts(["111", "222"], str(tmp_path))

    assert singles == ["111", "222"]


def test_split_keeps_a_one_record_reply_byte_for_byte():
    reply = ncbi_reply(["31452104"])

    assert abstracts.split_abstract_records(reply, ["31452104"]) == {"31452104": reply}


def test_split_renumbers_later_records_as_their_own_reply():
    pmids = ["111", "222", "333"]

    records = abstracts.split_abstract_records(ncbi_reply(pmids), pmids)

    assert records == {pmid: ncbi_reply([pmid]) for pmid in pmids}


def test_split_refuses_a_reply_that_does_not_open_with_record_one():
    assert abstracts.split_abstract_records("Error: unavailable\n", ["111"]) is None
    assert abstracts.split_abstract_records("", ["111"]) is None
