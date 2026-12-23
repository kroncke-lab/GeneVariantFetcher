"""Merged cells and multi-line cells, in every converter that writes tables."""

import xml.etree.ElementTree as ET

import pytest
from bs4 import BeautifulSoup

from harvesting.browser_html.base import PublisherStrategy
from harvesting.browser_html.dom_extract import _table_to_markdown
from harvesting.elsevier_api import ElsevierAPIClient
from harvesting.format_converters import FormatConverter
from harvesting.springer_api import SpringerAPIClient
from harvesting.table_grid import Cell, jats_cell_text, spread_rows

MERGED = """<table><tbody>
  <tr><td rowspan="2">KCNH2</td><td>p.Ala1Val</td><td>4</td><td rowspan="3">LQT2</td></tr>
  <tr><td>p.Ala2Val</td><td>7</td></tr>
  <tr><td>SCN5A</td><td>p.Ala3Val</td><td>9</td></tr>
  <tr><td colspan="2">Total</td><td>20</td><td>all</td></tr>
</tbody></table>"""
LAID_OUT = [
    ["KCNH2", "p.Ala1Val", "4", "LQT2"],
    ["", "p.Ala2Val", "7", ""],
    ["SCN5A", "p.Ala3Val", "9", ""],
    ["Total", "", "20", "all"],
]


def cells(markdown: str) -> list[list[str]]:
    return [
        [cell.strip() for cell in line.strip().strip("|").split("|")]
        for line in markdown.splitlines()
        if line.startswith("|") and line.strip("|-: ")
    ]


def test_merged_cells_keep_later_columns_in_place():
    soup = BeautifulSoup(MERGED, "html.parser").table
    converter = FormatConverter()
    assert cells(converter._xml_table_to_markdown(ET.fromstring(MERGED))) == LAID_OUT
    assert cells(converter._html_table_to_markdown(soup)) == LAID_OUT
    assert cells(_table_to_markdown(soup)) == LAID_OUT
    assert cells(PublisherStrategy._table_to_markdown(_Browser(), soup)) == LAID_OUT


class _Browser:
    _clean_text = staticmethod(PublisherStrategy._clean_text)


def test_elsevier_merged_cells_and_named_columns():
    xml = """<table><label>Table 1</label><tgroup cols="4">
      <colspec colname="c1"/><colspec colname="c2"/><colspec colname="c3"/><colspec colname="c4"/>
      <tbody>
      <row><entry morerows="1">KCNH2</entry><entry>p.Ala1Val</entry><entry>4</entry><entry morerows="2">LQT2</entry></row>
      <row><entry>p.Ala2Val</entry><entry>7</entry></row>
      <row><entry>SCN5A</entry><entry>p.Ala3Val</entry><entry>9</entry></row>
      <row><entry namest="c1" nameend="c2">Total</entry><entry colname="c3">20</entry><entry>all</entry></row>
      <row><entry colname="c3">1</entry></row>
      </tbody></tgroup></table>"""
    client = ElsevierAPIClient(api_key="x")
    assert cells(client._process_table(ET.fromstring(xml))) == [
        *LAID_OUT,
        ["", "", "1", ""],
    ]


@pytest.mark.parametrize(
    ("xml", "text"),
    [
        ("<td>7/111<break/>115.9</td>", "7/111; 115.9"),
        ("<td><p>9 (36)</p><p>8 (32)</p></td>", "9 (36) 8 (32)"),
        ("<td>12<sup>1</sup></td>", "12^1"),
        ('<td>4<xref ref-type="table-fn"><sup>2</sup></xref></td>', "4^2"),
        ("<td>10<sup>−5</sup></td>", "10^−5"),
        (
            "<td>Male<sup>b</sup> A<italic>B</italic>C HbA<sub>1c</sub></td>",
            "Maleb ABC HbA1c",
        ),
        ("<td>12<!-- note --> of 15</td>", "12 of 15"),
    ],
)
def test_numbers_in_one_cell_stay_separate(xml, text):
    parser = ET.XMLParser(target=ET.TreeBuilder(insert_comments=True))
    assert jats_cell_text(ET.fromstring(xml, parser=parser)) == text


def test_rowspan_zero_runs_to_the_end_of_its_group_only():
    group = [[Cell("a", 1, 0), Cell("1")], [Cell("2")], [Cell("3")]]
    assert spread_rows(group) == [["a", "1"], ["", "2"], ["", "3"]]
    assert spread_rows([[Cell("b"), Cell("4")]]) == [["b", "4"]]


def test_springer_route_keeps_tables():
    xml = f"""<article><front><article-meta><title-group><article-title>T</article-title>
      </title-group></article-meta></front><body><sec><title>Results</title>
      <p>{"Carriers were studied. " * 40}</p><table-wrap id="T1"><label>Table 1</label>
      <caption><title>Carriers</title></caption>{MERGED}</table-wrap></sec></body></article>"""
    markdown = SpringerAPIClient(api_key="x").jats_to_markdown(xml)
    assert "### Table 1" in markdown
    assert cells(markdown) == LAID_OUT
