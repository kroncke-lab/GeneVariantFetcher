"""Clinical table layouts that occur outside ordinary JATS body sections."""

from harvesting.format_converters import FormatConverter


def test_article_level_floats_and_footnotes():
    # Reduced from Table 1 of PMID 26746457 (PMC4758131). All 40 rows
    # and three qualifying notes live in an article-level floats-group.
    xml = """<article><body><sec><title>Results</title><p>See Table 1.</p></sec></body>
      <back><ref-list><ref><p>Quoted study.</p></ref></ref-list></back>
      <floats-group><table-wrap id="T1"><label>Table 1</label>
        <caption><title>Demographic and Arrhythmia Characteristics of Participants with and without Designated Variants</title></caption>
        <table><tbody><tr><td>Male Sex<sup>b</sup></td><td>904 (45%)</td>
        <td>875 (45%)</td><td>29 (46%)</td><td>0.90</td></tr></tbody></table>
        <table-wrap-foot><fn id="TFN2"><label>b</label><p>N (%), p-value from
        Fisher exact test comparing variant carriers to non-carriers;</p></fn></table-wrap-foot>
      </table-wrap></floats-group></article>"""
    md = FormatConverter().xml_to_markdown(xml)
    assert "| Male Sexb | 904 (45%) | 875 (45%) | 29 (46%) | 0.90 |" in md
    assert (
        "b N (%), p-value from Fisher exact test comparing variant carriers to non-carriers;"
        in md
    )
    assert "Quoted study" not in md


def test_namespaced_group_retains_scope_panels_and_notes_once():
    panel = """<table-wrap id="panel-a"><label>A</label>
        <table><tr><th>Variant</th><th>Count</th></tr><tr><td>p.Arg176Trp</td><td>4</td></tr></table>
        <table-wrap-foot><fn-group><fn><label>*</label><p>Count is unrelated probands.</p></fn>
        </fn-group></table-wrap-foot></table-wrap>"""
    xml = f"""<article xmlns="urn:test"><body><sec><title>Results</title>
      <p>Before. <table-wrap-group><label>Table 2</label><caption><title>Families tested</title></caption>
      {panel}<table-wrap id="panel-b"><label>B</label><table><tr><th>Variant</th><th>Families</th></tr>
      <tr><td>p.Asn629Ser</td><td>2</td></tr></table></table-wrap></table-wrap-group> After.</p>
      </sec></body><floats-group>{panel}</floats-group>
      <sub-article><floats-group><table-wrap><label>Reviewer table</label></table-wrap>
      </floats-group></sub-article></article>"""
    md = FormatConverter().xml_to_markdown(xml)
    assert "Before. After." in md
    assert md.index("### Table 2") < md.index("Families tested") < md.index("### A")
    assert md.count("| p.Arg176Trp | 4 |") == 1
    assert md.count("* Count is unrelated probands.") == 1
    assert md.count("| p.Asn629Ser | 2 |") == 1
    assert "Reviewer table" not in md


def test_caption_only_occurrence_does_not_hide_later_rows_with_same_id():
    xml = """<article><body><sec><title>Results</title></sec>
      <table-wrap id="T1"><label>Table 1</label></table-wrap></body>
      <floats-group><table-wrap id="T1"><label>Table 1</label>
      <table><tr><th>Gene</th><th>Carriers</th></tr><tr><td>SCN5A</td><td>29</td></tr></table>
      </table-wrap></floats-group></article>"""
    assert FormatConverter().xml_to_markdown(xml).count("| SCN5A | 29 |") == 1
