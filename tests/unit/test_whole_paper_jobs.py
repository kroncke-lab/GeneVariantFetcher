"""Unit tests for Gate 1 whole-paper job admission and $0 triage."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import pytest

from pipeline.whole_paper_jobs import (
    PACKET_SUFFIX,
    body_screen,
    build_jobs,
    is_non_article_packet,
    triage_packet,
    write_job_list,
)


def _article_body(
    title: str = "# Cardiac Genetics Study",
    body_extra: str = "",
    *,
    repeat: int = 80,
) -> str:
    methods = " ".join(["Genomic sequencing was performed in index patients."] * repeat)
    results = " ".join(
        ["We identified the KCNH2 p.Arg582Cys variant in three affected carriers."]
        * repeat
    )
    discussion = " ".join(
        ["These clinical findings expand the penetrance spectrum of KCNH2."] * 40
    )
    return (
        f"{title}\n\n"
        f"## Abstract\nA clinical study of long QT syndrome patients.\n\n"
        f"## Methods\n{methods}\n\n"
        f"## Results\n{results}\n\n"
        f"## Discussion\n{discussion}\n\n"
        f"{body_extra}\n"
    )


def _write_packet(corpus: Path, gene: str, pmid: str, text: str) -> tuple[Path, str]:
    packet_dir = corpus / gene / pmid
    packet_dir.mkdir(parents=True, exist_ok=True)
    path = packet_dir / f"{pmid}{PACKET_SUFFIX}"
    raw = text.encode("utf-8")
    path.write_bytes(raw)
    return path, hashlib.sha256(raw).hexdigest()


def _write_index(corpus: Path, genes_map: dict) -> None:
    (corpus / "INDEX.json").write_text(
        json.dumps({"genes": genes_map}, indent=2), encoding="utf-8"
    )


class TestBodyScreen:
    def test_structured_body_detected(self) -> None:
        assert body_screen(_article_body()) == "structured_body"

    def test_access_page_detected(self) -> None:
        paywall = (
            "# Long QT Syndrome Article\n\n"
            "## Access this article\n"
            + "Subscribe or buy now to read the full article text. "
            * 25
        )
        assert body_screen(paywall) == "access_page"

    def test_abstract_or_short_detected(self) -> None:
        short = (
            "# Short Paper\n\n"
            "## Abstract\n"
            "## Methods\nWe screened 10 patients.\n"
            "## Results\nWe found p.Ala100Val in one patient.\n"
            + "Short summary text. "
            * 25
        )
        assert body_screen(short) == "abstract_or_short"

    def test_abstract_fallback_detected(self) -> None:
        fallback = (
            "# Abstract-only fallback\n\n"
            "This file contains only the PubMed abstract for PMID 12345.\n"
            + "Additional citation metadata. "
            * 25
        )
        assert body_screen(fallback) == "abstract_fallback"

    def test_empty_or_short_detected(self) -> None:
        assert body_screen("too short") == "empty_or_short"

    def test_email_alert_sign_in_widget_does_not_exclude_free_article(self) -> None:
        free_article = (
            "# Recurrent torsades de pointes case\n\n"
            "A 45-year-old woman with SCN5A p.Arg1193Gln presented with arrhythmia.\n"
            + "Clinical details of the ECG and follow-up. "
            * 25
            + "\nTo set up an email alert, please sign in to your personal account.\n"
            "### Sign in\n"
        )
        assert body_screen(free_article) == "access_page"
        assert (
            is_non_article_packet("access_page", free_article, len(free_article))
            is False
        )

    def test_table_bearing_short_article_not_excluded_as_stub(self) -> None:
        table_article = (
            "# KCNH2 Pore Mutations\n\n## Abstract\nShort summary.\n## Methods\nShort.\n"
            "| Variant | Patients |\n|---|---|\n| p.Ala614Val | 2 |\n| p.Arg582Cys | 3 |\n| p.Gly628Ser | 1 |\n"
        )
        assert (
            is_non_article_packet("abstract_or_short", table_article, 12_000) is False
        )


class TestTriagePacket:
    def test_clinical_cardiac_paper_passes(self) -> None:
        status, _ = triage_packet("KCNH2", _article_body())
        assert status == "clinical_candidate"

    def test_canine_ortholog_in_title_excluded(self) -> None:
        text = _article_body(
            title="# Single nucleotide variation in exon 11 of canine KCNH2",
        )
        status, reason = triage_packet("KCNH2", text)
        assert status == "nonhuman_ortholog"
        assert "KCNH2" in reason

    def test_human_paper_mentioning_mouse_background_passes(self) -> None:
        text = _article_body(
            title="# Clinical Spectrum of RYR2 Mutations in Patients with CPVT",
            body_extra="In earlier studies, murine RYR2 knock-in models showed arrhythmias.",
        )
        status, _ = triage_packet("RYR2", text)
        assert status == "clinical_candidate"

    def test_veterinary_source_excluded(self) -> None:
        text = _article_body(
            title="# Feline hypertrophic cardiomyopathy in Maine Coon cats",
            body_extra="Veterinary cardiology clinic evaluated 40 Maine Coon cats.",
        )
        status, _ = triage_packet("MYBPC3", text)
        assert status == "nonhuman_source"

    def test_pure_md_simulation_without_clinical_or_variant_excluded(self) -> None:
        text = (
            "# Structural Dynamics of Potassium Channel Pore\n\n"
            "## Methods\n"
            + "We ran molecular dynamics simulation of wild-type channel gating in lipid bilayers. "
            * 40
            + "\n## Results\n"
            + "Root mean square fluctuations across transmembrane helices converged within nanoseconds. "
            * 40
        )
        status, reason = triage_packet("KCNQ1", text)
        assert status == "low_clinical_signal"
        assert "simulation" in reason

    def test_supplement_only_packet_not_dropped_as_low_clinical_signal(self) -> None:
        supp = (
            "# SUPPLEMENTAL FILE 1: Extended tables.doc\n\n"
            "| Variant | Patients |\n|---|---|\n| p.Arg582Cys | 3 |\n"
        )
        status, _ = triage_packet("KCNH2", supp)
        assert status == "clinical_candidate"


class TestBuildJobs:
    def test_excludes_access_page_and_abstract_or_short_by_default(
        self, tmp_path: Path
    ) -> None:
        _, sha_ok = _write_packet(tmp_path, "KCNH2", "1001", _article_body())
        paywall = (
            "# Paywalled Article\n\n## Access this article\n"
            + "Purchase this article for instant online access. " * 30
        )
        _, sha_wall = _write_packet(tmp_path, "KCNH2", "1002", paywall)
        short = (
            "# Brief Report\n\n## Abstract\nShort structured summary.\n"
            "## Methods\nTen samples analyzed.\n## Results\nOne finding.\n"
            + "Filler metadata words. "
            * 15
        )
        _, sha_short = _write_packet(tmp_path, "KCNH2", "1003", short)

        _write_index(
            tmp_path,
            {
                "KCNH2": {
                    "1001": {"full_text_status": "ok", "source_sha256": sha_ok},
                    "1002": {"full_text_status": "ok", "source_sha256": sha_wall},
                    "1003": {"full_text_status": "ok", "source_sha256": sha_short},
                }
            },
        )

        strict = build_jobs(tmp_path, ["KCNH2"])
        assert [j["pmid"] for j in strict.jobs] == ["1001"]
        acq_by_pmid = {a["pmid"]: a["reason"] for a in strict.acquisition}
        assert acq_by_pmid == {"1002": "access_page", "1003": "abstract_or_short"}
        assert strict.summary["exclude_non_article_screens"] is True

        legacy = build_jobs(tmp_path, ["KCNH2"], exclude_non_article_screens=False)
        assert [j["pmid"] for j in legacy.jobs] == ["1001", "1002", "1003"]
        assert legacy.acquisition == []

    def test_filter_non_clinical_routes_to_filtered_and_writes_manifest(
        self, tmp_path: Path
    ) -> None:
        _, sha_clin = _write_packet(tmp_path, "SCN5A", "2001", _article_body())
        canine = _article_body(
            title="# Identification of canine SCN5A polymorphisms in boxer dogs",
        )
        _, sha_dog = _write_packet(tmp_path, "SCN5A", "2002", canine)
        _write_index(
            tmp_path,
            {
                "SCN5A": {
                    "2001": {"full_text_status": "ok", "source_sha256": sha_clin},
                    "2002": {"full_text_status": "ok", "source_sha256": sha_dog},
                }
            },
        )

        # Default keeps triage labels on admitted jobs without dropping.
        unfiltered = build_jobs(tmp_path, ["SCN5A"], filter_non_clinical=False)
        assert [j["pmid"] for j in unfiltered.jobs] == ["2001", "2002"]
        assert unfiltered.jobs[1]["triage_status"] == "nonhuman_ortholog"
        assert unfiltered.filtered == []

        # Opt-in moves non-clinical packets to filtered.
        filtered = build_jobs(tmp_path, ["SCN5A"], filter_non_clinical=True)
        assert [j["pmid"] for j in filtered.jobs] == ["2001"]
        assert [f["pmid"] for f in filtered.filtered] == ["2002"]
        assert filtered.filtered[0]["reason"] == "nonhuman_ortholog"
        assert filtered.summary["filtered"] == 1
        assert filtered.summary["filtered_by_reason"] == {"nonhuman_ortholog": 1}

        out_dir = tmp_path / "out"
        summary = write_job_list(filtered, out_dir)
        assert (out_dir / "jobs.jsonl").is_file()
        assert (out_dir / "acquisition.jsonl").is_file()
        assert (out_dir / "filtered.jsonl").is_file()
        assert "filtered_sha256" in summary
        written_filtered = [
            json.loads(line)
            for line in (out_dir / "filtered.jsonl").read_text().splitlines()
        ]
        assert len(written_filtered) == 1
        assert written_filtered[0]["pmid"] == "2002"

    def test_multi_gene_shared_pmid_and_digest_mismatch_rederivation(
        self, tmp_path: Path
    ) -> None:
        _, sha_k = _write_packet(tmp_path, "KCNH2", "3001", _article_body())
        _, sha_q = _write_packet(tmp_path, "KCNQ1", "3001", _article_body())
        # On-disk stub whose stale index digest claims ok -> re-derived as stub.
        _write_packet(tmp_path, "KCNH2", "3002", "# Tiny stub\n\nNot full text.")
        # On-disk folder missing from index.
        _write_packet(tmp_path, "KCNQ1", "3003", _article_body())

        _write_index(
            tmp_path,
            {
                "KCNH2": {
                    "3001": {"full_text_status": "ok", "source_sha256": sha_k},
                    "3002": {
                        "full_text_status": "ok",
                        "source_sha256": "0" * 64,
                    },
                },
                "KCNQ1": {
                    "3001": {"full_text_status": "ok", "source_sha256": sha_q},
                },
            },
        )

        result = build_jobs(
            tmp_path,
            ["KCNH2", "KCNQ1"],
            estimate_tokens=lambda _g, _p, path: len(path.read_bytes()) // 4,
            input_limit_tokens=50_000,
        )
        assert len(result.jobs) == 2
        assert result.summary["distinct_pmids"] == 1
        assert result.summary["jobs_sharing_a_pmid"] == 2
        by_gene = {j["gene"]: j for j in result.jobs}
        assert by_gene["KCNH2"]["other_genes"] == ["KCNQ1"]
        assert by_gene["KCNQ1"]["other_genes"] == ["KCNH2"]
        assert by_gene["KCNH2"]["single_call"] is True
        assert len(result.summary["index_digest_mismatches"]) == 1
        assert result.summary["index_digest_mismatches"][0]["live_status"] == "stub"
        acq_reasons = {(a["gene"], a["pmid"]): a["reason"] for a in result.acquisition}
        assert acq_reasons[("KCNH2", "3002")] == "no_article_text"
        assert acq_reasons[("KCNQ1", "3003")] == "not_in_index"

    def test_unknown_gene_raises(self, tmp_path: Path) -> None:
        _write_index(tmp_path, {"KCNH2": {}})
        with pytest.raises(ValueError, match="Genes absent"):
            build_jobs(tmp_path, ["MISSING"])

    def test_publisher_landing_stubs_screened_as_access_page(self) -> None:
        jstage_stub = (
            "# MAIN TEXT\n\n## Dynamic Change in ST-Segment in Brugada Syndrome\n\n"
            "- Journal home\n- Advance online publication\n- J-STAGE home\n"
            "- Circulation Journal\n- Volume 73 (2009) Issue 3\n- Article overview\n"
            + ("- Author Name Department of Cardiology University Hospital\n" * 12)
        )
        assert body_screen(jstage_stub) == "access_page"
        assert (
            is_non_article_packet("access_page", jstage_stub, len(jstage_stub)) is True
        )

        wiley_stub = (
            "# MAIN TEXT\n\n## Sudden Death in a Young Man\n\n"
            "Empty dropzone JANE DOE M.D., University Heart Institute "
            "Search for more papers by this author " * 10
        )
        assert body_screen(wiley_stub) == "access_page"
        assert is_non_article_packet("access_page", wiley_stub, len(wiley_stub)) is True

        # A real structured article mentioning J-STAGE remains structured_body.
        real_article = (
            "# MAIN TEXT\n\nJ-STAGE home / Article overview\n\n" + _article_body()
        )
        assert body_screen(real_article) == "structured_body"

    def test_landing_stub_with_a_variant_supplement_is_still_read(self) -> None:
        stub = (
            "# MAIN TEXT\n\n## Differential Diagnosis of CPVT and LQT1\n\n"
            "- Journal home\n- J-STAGE home\n- Circulation Journal\n"
            "- Article overview\n"
            + ("- Author Name Department of Cardiology University Hospital\n" * 12)
        )
        table = "\n".join(
            f"{n} M 13 Syncope CPVT RYR2 {1258 + n}c>t R{420 + n}W" for n in range(1, 9)
        )
        with_table = f"{stub}\n# SUPPLEMENTAL FILE 1: table_s1.pdf\n\n{table}\n"
        assert body_screen(with_table) == "access_page"
        assert (
            is_non_article_packet("access_page", with_table, len(with_table)) is False
        )

        # A supplement that prints no variants leaves the stub in acquisition.
        no_variants = (
            f"{stub}\n# SUPPLEMENTAL FILE 1: methods.pdf\n\n"
            + "Primer sequences and cycling conditions are listed below.\n" * 8
        )
        assert (
            is_non_article_packet("access_page", no_variants, len(no_variants)) is True
        )
