"""Invariant checks for selective trimming, including near-identical sources."""

from trim_packets import transform


def test_case_table_and_captions_survive_bibliography_boundary():
    raw = (
        "## References\n"
        "- 1. Author A. Journal. 2002;12:3–7. PubMed\n"
        "## TABLE CAPTIONS\n"
        "### Table 1\n"
        "Two patients were enrolled in 2002.\n"
        "| genotype | participants  |\n"
        "| Gly1Arg |  2  |\n"
        "*One parent had no clinical assessment.*\n"
    ).encode()
    out, mapping, kinds = transform(raw)
    lines = out.decode().splitlines()
    assert kinds[1] == "reference" and mapping[1] == 0
    assert lines[mapping[4] - 1] == "Two patients were enrolled in 2002."
    assert lines[mapping[6] - 1] == "|Gly1Arg|2|"
    assert lines[mapping[7] - 1] == "*One parent had no clinical assessment.*"


def test_duplicate_suffix_maps_both_copies_to_same_preserved_counts():
    segment = "Supplemental Table S1\n| genotype | count |\n| test     | 2 |\n"
    raw = (
        "# SUPPLEMENTAL FILE 1: a.docx\n"
        + segment
        + "# SUPPLEMENTAL FILE 2: a-copy.docx\n"
        + segment
        + "# SUPPLEMENTAL FILE 3: a-corrected.docx\n"
        + segment.replace("| 2 |", "| 3 |")
    ).encode()
    out, mapping, kinds = transform(raw)
    lines = out.decode().splitlines()
    assert kinds[7] == "duplicate" and mapping[7] == mapping[3]
    assert lines[mapping[7] - 1] == "|test|2|"
    assert kinds[11] == "padding" and lines[mapping[11] - 1] == "|test|3|"
    assert all(
        label in out for label in (b"a.docx", b"a-copy.docx", b"a-corrected.docx")
    )


def test_preserves_ambiguous_prose_and_nonclustered_label():
    raw = b"## References\nPatient 1 was diagnosed in 2013.\nReference continued on next page.\nPersonal account\r\n"
    out, mapping, kinds = transform(raw)
    assert out == raw
    assert mapping == [1, 2, 3, 4] and all(k == "kept" for k in kinds)
