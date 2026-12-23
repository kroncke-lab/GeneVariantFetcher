"""Tests for harvesting content validation helpers."""

from harvesting.content_validation import (
    is_abstract_reference_shell,
    validate_content_quality,
)


def test_rejects_empty_content():
    valid, reason = validate_content_quality("")
    assert not valid
    assert "Empty content" in reason


def test_rejects_known_junk_pattern():
    content = "We've detected you are running an older version of your browser."
    valid, reason = validate_content_quality(content + " " * 2000)
    assert not valid
    assert "Junk content detected" in reason


def test_rejects_known_junk_domain():
    content = "abstract methods results discussion references " * 80
    valid, reason = validate_content_quality(
        content, source_url="https://antibodies.cancer.gov/some-page"
    )
    assert not valid
    assert "non-article domain" in reason


def test_accepts_structured_paper_content():
    content = (
        "abstract introduction methods results discussion references "
        "mutation variant c.1234A>G p.Ala123Val"
    ) * 30
    valid, reason = validate_content_quality(content)
    assert valid
    assert reason == "Valid content"


def test_large_abstract_reference_shell_is_not_full_text():
    content = (
        "# Paper title\n\n## Abstract\n"
        + "Methods and Results: aggregate cohort findings. " * 80
        + "\n\n## References\n"
        + "Reference citation with mutation keyword. " * 100
    )

    assert is_abstract_reference_shell(content) is True
    valid, reason = validate_content_quality(content)
    assert valid is False
    assert "Abstract/reference shell" in reason


def test_case_presentation_between_abstract_and_references_is_body():
    content = (
        "## Abstract\nA short summary.\n"
        "## Case presentation\nA patient carrying p.Arg12Trp was evaluated.\n"
        "## References\nA citation.\n"
    )

    assert is_abstract_reference_shell(content) is False


def test_numbered_section_headings_are_body():
    # Cardiovasc Res 2000 (PMID 10728423) as PyMuPDF reads the returned PDF.
    content = (
        "Abstract\nObjective: summary of the KvLQT1 study.\n"
        "Keywords: Ion channels; Long QT syndrome\n"
        "1. Introduction\nCarriers of R243C were evaluated.\n"
        "2. Methods\n2.1. Patients\nFamilies were genotyped.\n"
        "3. Results\n4. Discussion\nReferences\n[1] A citation.\n"
    )

    assert is_abstract_reference_shell(content) is False
    assert (
        is_abstract_reference_shell(
            "## Abstract\nSummary.\n## 1. Introduction\nBody.\n## References\n"
        )
        is False
    )


def test_numbered_list_items_do_not_make_a_shell_a_body():
    content = (
        "## Abstract\nSummary.\n1. Patients were enrolled.\n"
        "## References\n1. A citation.\n"
    )

    assert is_abstract_reference_shell(content) is True


def test_review_with_topical_numbered_sections_is_body():
    # Cardiovasc Res 2005 review (PMID 15913580) as markitdown reads it: topical
    # headings, some folded into the line before, so only 2, 4 and 6 start lines.
    prose = "SCN5A carriers such as S1103Y were reported in infants. " * 60
    content = (
        "Abstract\nA review of cardiac channelopathies in SIDS.\n"
        + prose
        + "\n2. Molecular link between SIDS and SCN5A: review of sodium current.\n"
        + prose
        + "\n4. Summary of the prevalence of cardiac polymorphism combined.\n"
        + prose
        + "\n6. Clinical translation—to screen or not to screen?\n"
        + prose
        + "\nReferences\n[1] A citation.\n"
    )

    assert is_abstract_reference_shell(content) is False


def test_numbered_items_in_a_short_span_stay_a_shell():
    content = (
        "## Abstract\nSummary.\n1. Patients were enrolled.\n"
        "2. Genotypes were read.\n3. Outcomes were scored.\n"
        "## References\n1. A citation.\n"
    )

    assert is_abstract_reference_shell(content) is True


def test_rejects_jstage_registration_chrome_stub():
    content = (
        "# MAIN TEXT\n\n## Article Title\n\n"
        + "Abstract results discussion mutation variant A123V. " * 40
        + "\nRegister with J-STAGE for free!\nAlready have an account? Sign in here\n"
    )
    valid, reason = validate_content_quality(content)
    assert not valid
    assert "register with j-stage for free" in reason.lower()


def test_orchestrator_free_text_html_gate_rejects_abstract_affiliation_stub():
    from harvesting.orchestrator import PMCHarvester

    stub = (
        "# MAIN TEXT\n\n## Cardiac Channelopathy Paper\n\n"
        + "Department of Cardiology, University Hospital [Japan]\n\n" * 12
        + "Background: We investigated SCN5A mutations in Brugada syndrome. "
        + "Methods and Results: Variants were analyzed in probands. "
        + "Conclusions: Genotype correlated with phenotype.\n"
    )
    valid, reason = PMCHarvester._validate_free_text_html(
        stub, "https://www.jstage.jst.go.jp/article/circj/82/1/82_CJ-16-1279/_article"
    )
    assert not valid
    assert "insufficient body" in reason.lower() or "too short" in reason.lower()


def test_jstage_supplement_scraper_uses_dnsfrk_tab_and_restricts_host():
    from types import SimpleNamespace
    from harvesting.supplement_scraper import SupplementScraper

    base = "https://www.jstage.jst.go.jp/article/circj/84/2/84_CJ-19-0720/_article"
    html = (
        '<html><div id="supplimentary-materials-wrap">'
        '<div class="section-title-18">Supplementary material (1)</div>'
        "</div></html>"
    )
    tab_html = (
        '<div><a href="/article/circj/84/2/84_CJ-19-0720/_supplement/_download/84_CJ-19-0720_1.pdf">Download (PDF)</a>'
        '<a href="https://evil.example.com/_supplement/_download/fake.pdf">Off-host</a></div>'
    )
    calls = []

    class _Session:
        def get(self, url, **kwargs):
            calls.append((url, kwargs))
            return SimpleNamespace(status_code=200, text=tab_html)

    supps = SupplementScraper().scrape_jstage_supplements(
        html, base, session=_Session()
    )
    assert len(calls) == 1
    assert "tabId=DNSFRK" in calls[0][0]
    assert calls[0][1]["headers"]["Referer"] == base
    assert len(supps) == 1
    assert (
        supps[0]["url"]
        == "https://www.jstage.jst.go.jp/article/circj/84/2/84_CJ-19-0720/_supplement/_download/84_CJ-19-0720_1.pdf"
    )
    assert supps[0]["name"] == "84_CJ-19-0720_1.pdf"

    # Count (0) must make zero extra network calls.
    zero_html = (
        '<div id="supplimentary-materials-wrap">Supplementary material (0)</div>'
    )
    calls.clear()
    assert (
        SupplementScraper().scrape_jstage_supplements(
            zero_html, base, session=_Session()
        )
        == []
    )
    assert calls == []
