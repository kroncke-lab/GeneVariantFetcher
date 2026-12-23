"""The clean-up step removes markup, not table cells between ``<`` and ``>``."""

import time

import pytest

from pipeline.preprocessor import PaperPreprocessor


@pytest.mark.parametrize(
    "text",
    [
        "| <10% | 11 (10%) |\n|---|---|\n| >50% | 6 (29%) |",
        "| P < 0.05 | c.1A>G |",
        "| 1181G > A | <0.01% | p.Arg176Trp | n > 5 |",
        "| <LOD | 4 | >LOD |",
        "carriers <age 40 and older> were",
        "| ER<1% | BRCA1 c.68_69del | 12 | ER>10% |",
    ],
)
def test_comparison_signs_keep_what_lies_between(text):
    assert PaperPreprocessor().clean(text) == text


@pytest.mark.parametrize(
    ("text", "want"),
    [
        ("a <b>bold</b> x<sup>2</sup><br/>y", "a bold x2y"),
        ("<div class=\"x\" id='y'>text</div>", "text"),
        ('<a href="http://x.org/?a=1&b=2">link</a>', "link"),
        ("<ce:para>one</ce:para>", "one"),
        ('<xocs:doc xsi:type="x">one</xocs:doc>', "one"),
        ('<custom-tag role="z">one</custom-tag>', "one"),
        ("one<!-- GVF note: a > b -->", "one"),
        ("<TD>4</TD><TR>", "4"),
        ("p &lt; 0.05", "p < 0.05"),
    ],
)
def test_markup_is_still_removed(text, want):
    assert PaperPreprocessor().clean(text) == want


def test_long_runs_of_signs_stay_fast():
    text = "< " * 50_000 + "<a " * 50_000 + '<a b="' * 20_000 + "<!--" * 20_000
    start = time.perf_counter()
    PaperPreprocessor().clean(text)
    assert time.perf_counter() - start < 10


def test_reference_removal_stops_at_the_next_heading_or_table():
    refs = "".join(f"{n}. Author A. Title. Journal 2020.\n" for n in range(1, 9))
    supplement = "# SUPPLEMENTAL FILE 1: s1.xlsx\n\n| p.Ala1Val | 4 |"
    table = "| p.Ala2Val | 7 |"
    clean = PaperPreprocessor().clean
    for tail in (supplement, table):
        cleaned = clean(f"Body text.\n\n## References\n\n{refs}\n{tail}")
        assert "Author A" not in cleaned
        assert cleaned.startswith("Body text.") and cleaned.endswith(tail)
    assert clean(f"Body text.\n\n## References\n\n{refs}").endswith("section removed]")
