"""A carrier count is bound to a cell of the variant's own source table row."""

import json
import sqlite3

import pytest

from harvesting.migrate_to_sqlite import create_database_schema
from pipeline.source_row_count import RowCount, SourceRows, counts_people
from pipeline.trust_gate import apply_trust_gate

PIPE_TABLE = """\
Table 1S. Missense and non-missense mutations in LQT2 patients.

|Locus/Mutation             |n (%)  |Families|Mutation   |
|                           |       |, n     |type       |
|Founder mutations          |       |        |           |
|              p.R176W      |86 (36)|30      |missense   |
|              p.L552S      |73 (31)|27      |missense   |
|Other mutations            |       |        |           |
|              p.A561V      |3 (1)  |1       |missense   |
|              p.G628S      |5 (2)  |2       |missense   |
|              p.T613M      |2 (1)  |1       |missense   |
|              p.N470D      |4 (2)  |3       |missense   |
|              p.Y611H      |1      |1       |missense   |
"""

ALIGNED_TABLE = """\
Table S1: List of mutations by coding effect, location and frequency.
                      Coding Effect    Location        COUNT
                      V125L            N-term              1
                      Q245K            DI-S4/S5            3

                      R340W            DI-S4/S5            7
                      E1784K           C-term             70
"""


def rows(text: str) -> SourceRows:
    return SourceRows(tuple(text.splitlines()))


def test_pipe_row_binds_the_count_to_its_people_column():
    found = rows(PIPE_TABLE).bind(
        "|              p.R176W      |86 (36)|30      |missense   |",
        86,
        "KCNH2",
        "p.R176W",
        None,
    )
    assert found == RowCount(
        ("locus/mutation", "n (%)", "families , n", "mutation type"), (1,)
    )
    assert counts_people(found)


def test_a_three_letter_stored_name_binds_a_one_letter_row():
    found = rows(PIPE_TABLE).bind(
        "p.A561V |3 (1) |1 |missense |", 3, "KCNH2", "p.Ala561Val", None
    )
    assert found is not None and found.column == 1


def test_the_family_count_binds_to_a_column_that_does_not_count_carriers():
    found = rows(PIPE_TABLE).bind(
        "|              p.R176W      |86 (36)|30      |missense   |",
        30,
        "KCNH2",
        "p.R176W",
        None,
    )
    assert found is not None and found.column == 2
    assert not counts_people(found)


@pytest.mark.parametrize(
    "header, expected",
    [
        ("n (%)", True),
        ("COUNT", True),
        ("No. of patients", True),
        ("Carriers, n", True),
        ("Families, n", False),
        ("Controls, n", False),
        ("Allele count", False),
        ("Total screened, n", False),
        ("Patients with events, n", False),
        ("Mutation type", False),
        ("Age, years", False),
    ],
)
def test_only_a_people_count_header_counts_carriers(header, expected):
    assert counts_people(RowCount(("variant", header.casefold()), (1,))) is expected


def test_aligned_row_binds_under_the_nearest_header():
    found = rows(ALIGNED_TABLE).bind(
        "E1784K           C-term             70", 70, "SCN5A", "p.E1784K", None
    )
    assert found == RowCount(("coding effect", "location", "count"), (2,))
    assert counts_people(found)


def test_rows_of_one_aligned_table_share_a_column():
    source = rows(ALIGNED_TABLE)
    first = source.bind("V125L N-term 1", 1, "SCN5A", "p.V125L", None)
    last = source.bind("E1784K C-term 70", 70, "SCN5A", "p.E1784K", None)
    assert first is not None and first == last and first.same_column(last)


def test_a_count_printed_in_two_cells_names_no_single_column():
    source = rows(PIPE_TABLE)
    founder = source.bind(
        "p.R176W |86 (36)|30 |missense |", 86, "KCNH2", "p.R176W", None
    )
    twice = source.bind("p.Y611H |1 |1 |missense |", 1, "KCNH2", "p.Y611H", None)
    assert twice is not None and twice.columns == (1, 2) and twice.column is None
    # One carrier in one family agrees with either column, so it supports none.
    assert not counts_people(twice)
    assert not twice.same_column(founder) and not founder.same_column(twice)


@pytest.mark.parametrize(
    "text, quote, value, protein",
    [
        # The row names a second variant.
        (
            "|Variant |n |\n|p.R176W and p.L552S |86 |\n",
            "|p.R176W and p.L552S |86 |",
            86,
            "p.R176W",
        ),
        # The row names another variant only.
        ("|Variant |n |\n|p.L552S |86 |\n", "|p.L552S |86 |", 86, "p.R176W"),
        # The count is a fraction, not a cell of its own.
        ("|Variant |n |\n|p.R176W |86/238 |\n", "|p.R176W |86/238 |", 86, "p.R176W"),
        # The quote does not print the count.
        ("|Variant |n |\n|p.R176W |86 |\n", "p.R176W", 86, "p.R176W"),
        # A sum over two rows is printed in neither.
        (
            "|Variant |Genotype |n |\n|p.H558R |AG |168 |\n| |GG |26 |\n",
            "|p.H558R |AG |168 |\n| |GG |26 |",
            194,
            "p.H558R",
        ),
        # The quote is prose.
        (
            "The p.R176W variant was screened in 1200 patients.\n",
            "The p.R176W variant was screened in 1200 patients.",
            1200,
            "p.R176W",
        ),
        # The quoted text also occurs in a sentence.
        (
            "In all, p.R176W 86 carriers were followed.\n\n"
            "Variant   n   Location\np.R176W   86   N-term\n",
            "p.R176W 86",
            86,
            "p.R176W",
        ),
        # The row gives the variant to another gene.
        (
            "|Variant |n |\n|KCNQ1 p.R176W |86 |\n",
            "|KCNQ1 p.R176W |86 |",
            86,
            "p.R176W",
        ),
        # The header belongs to a table that ended above the row.
        (
            "Variant   Location   n\np.A561V   S5   3\n\n"
            "The following were reported elsewhere.\np.R176W   N-term   86\n",
            "p.R176W N-term 86",
            86,
            "p.R176W",
        ),
        # A control column marks the whole table.
        (
            "|Variant |Patients, n |Controls, n |\n|p.R176W |86 |2 |\n",
            "|p.R176W |86 |2 |",
            86,
            "p.R176W",
        ),
        # A population column marks the whole table.
        (
            "|Variant |n |gnomAD AF |\n|p.R176W |86 |0.001 |\n",
            "|p.R176W |86 |0.001 |",
            86,
            "p.R176W",
        ),
        # The row sits under a control section of the table.
        (
            "|Variant |n |\n|Healthy controls | |\n|p.R176W |86 |\n",
            "|p.R176W |86 |",
            86,
            "p.R176W",
        ),
        # No header above a pipe row.
        ("|p.R176W |86 |\n", "|p.R176W |86 |", 86, "p.R176W"),
        # An aligned row with no header of the same shape above it.
        (
            "Mutations found in this study\np.R176W   N-term   86\n",
            "p.R176W N-term 86",
            86,
            "p.R176W",
        ),
    ],
)
def test_what_cannot_be_placed_in_a_carrier_column_binds_nothing(
    text, quote, value, protein
):
    assert rows(text).bind(quote, value, "KCNH2", protein, None) is None


def test_two_tables_that_disagree_on_the_column_bind_nothing():
    text = (
        "|Variant |n |Type |\n|p.R176W |86 |missense |\n\n"
        "|Variant |Type |n |\n|p.R176W |missense |86 |\n"
    )
    assert rows(text).bind("p.R176W", 86, "KCNH2", "p.R176W", None) is None
    source = rows(text.split("\n\n")[0] + "\n")
    assert source.bind("p.R176W |86", 86, "KCNH2", "p.R176W", None) is not None


def test_only_the_papers_own_extracted_text_is_read(tmp_path):
    own = tmp_path / "111_FULL_CONTEXT.md"
    own.write_text(PIPE_TABLE)
    other = tmp_path / "222_FULL_CONTEXT.md"
    other.write_text(PIPE_TABLE)
    assert SourceRows.read(str(own), "111").lines
    assert not SourceRows.read(str(other), "111").lines
    assert not SourceRows.read(str(tmp_path / "111_missing.md"), "111").lines
    assert not SourceRows.read("", "111").lines


# -- through the trust gate ------------------------------------------------

PMID = "29622001"
FOUNDER = "|              p.R176W      |86 (36)|30      |missense   |"
PEERS = {
    "p.A561V": (3, "|              p.A561V      |3 (1)  |1       |missense   |"),
    "p.G628S": (5, "|              p.G628S      |5 (2)  |2       |missense   |"),
    "p.T613M": (2, "|              p.T613M      |2 (1)  |1       |missense   |"),
    "p.N470D": (4, "|              p.N470D      |4 (2)  |3       |missense   |"),
    "p.Y611H": (1, "|              p.Y611H      |1      |1       |missense   |"),
}


def _database(
    tmp_path,
    source_text=PIPE_TABLE,
    *,
    peers=PEERS,
    founder=FOUNDER,
    founder_count=86,
    role="per_variant_carrier",
    source_name=None,
):
    source = tmp_path / (source_name or f"{PMID}_FULL_CONTEXT.md")
    if source_text is not None:
        source.write_text(source_text)
    db = str(tmp_path / "t.db")
    conn = create_database_schema(db)
    try:
        conn.execute("INSERT INTO papers (pmid) VALUES (?)", (PMID,))
        conn.execute(
            "INSERT INTO extraction_metadata (pmid, source_file) VALUES (?, ?)",
            (PMID, str(source)),
        )
        facts = {**peers, "p.R176W": (founder_count, founder)}
        for variant_id, (protein, (carriers, quote)) in enumerate(
            facts.items(), start=1
        ):
            conn.execute(
                "INSERT INTO variants (variant_id, gene_symbol, protein_notation) "
                "VALUES (?, 'KCNH2', ?)",
                (variant_id, protein),
            )
            conn.execute(
                "INSERT INTO variant_papers (variant_id, pmid, count_provenance, "
                "source_layer) VALUES (?, ?, ?, 'llm_table')",
                (
                    variant_id,
                    PMID,
                    json.dumps(
                        {"carriers_column_label": "n (%)", "carriers_count_type": role}
                    ),
                ),
            )
            conn.execute(
                "INSERT INTO penetrance_data (penetrance_id, variant_id, pmid, "
                "total_carriers_observed) VALUES (?, ?, ?, ?)",
                (variant_id, variant_id, PMID, carriers),
            )
            conn.execute(
                "INSERT INTO fact_provenance (fact_hash, variant_id, pmid, "
                "fact_type, fact_value, evidence_quote, source_layer, "
                "provenance_kind) VALUES (?, ?, ?, 'total_carriers_observed', ?, "
                "?, 'llm_table', 'explicit')",
                (f"h{variant_id}", variant_id, PMID, str(carriers), quote),
            )
        conn.commit()
    finally:
        conn.close()
    return db


def _founder_reasons(db):
    conn = sqlite3.connect(db)
    try:
        tier, reasons = conn.execute(
            "SELECT p.trust_tier, p.trust_reasons FROM penetrance_data p "
            "JOIN variants v USING (variant_id) WHERE v.protein_notation='p.R176W'"
        ).fetchone()
    finally:
        conn.close()
    return tier, json.loads(reasons)


def test_a_founder_count_in_the_papers_own_count_column_is_not_masked(tmp_path):
    db = _database(tmp_path)
    stats = apply_trust_gate(db)
    assert stats["paper_outlier_row_bound"] == 1
    assert stats["by_reason"] == {}
    assert _founder_reasons(db) == ("trusted", [])


def test_the_same_count_quoted_from_prose_stays_masked(tmp_path):
    prose = "Among LQT2 patients, 86 carried the p.R176W founder mutation."
    db = _database(tmp_path, PIPE_TABLE + "\n" + prose + "\n", founder=prose)
    stats = apply_trust_gate(db)
    assert stats["paper_outlier_row_bound"] == 0
    assert _founder_reasons(db) == ("quarantine", ["paper_outlier"])


def test_a_count_from_another_column_than_its_peers_stays_masked(tmp_path):
    table = PIPE_TABLE.replace("|n (%)  |Families|", "|n (%)  |Probands|")
    table = table.replace("|86 (36)|30      |", "|9 (4)  |86      |")
    db = _database(
        tmp_path,
        table,
        founder="|              p.R176W      |9 (4)  |86      |missense   |",
    )
    apply_trust_gate(db)
    assert _founder_reasons(db) == ("quarantine", ["paper_outlier"])


def test_peers_in_another_table_do_not_support_the_count(tmp_path):
    # Same column index, different table: the founder's row is the only count
    # in its own table.
    own_table = "|Variant |Carriers, n |Type |\n|p.R176W |86 |missense |\n"
    table = PIPE_TABLE.replace(
        "|              p.R176W      |86 (36)|30      |missense   |\n", ""
    )
    db = _database(
        tmp_path, table + "\n" + own_table, founder="|p.R176W |86 |missense |"
    )
    apply_trust_gate(db)
    assert _founder_reasons(db) == ("quarantine", ["paper_outlier"])


def test_a_column_that_does_not_count_carriers_leaves_the_mask(tmp_path):
    # Every count of the paper sits in one column, but its header says events.
    db = _database(tmp_path, PIPE_TABLE.replace("|n (%)  |", "|Events |"))
    apply_trust_gate(db)
    assert _founder_reasons(db) == ("quarantine", ["paper_outlier"])


def test_too_few_peers_in_the_column_leave_the_mask(tmp_path):
    # Two of the four single-column peers are quoted from prose instead; the
    # row that prints its count twice was never one.
    prose = {
        name: (count, f"The {name} variant was found in {count} patients.")
        for name, (count, _) in list(PEERS.items())[:2]
    }
    text = PIPE_TABLE + "\n" + "\n".join(q for _, q in prose.values()) + "\n"
    db = _database(tmp_path, text, peers={**PEERS, **prose})
    apply_trust_gate(db)
    assert _founder_reasons(db) == ("quarantine", ["paper_outlier"])


def test_a_control_table_leaves_the_mask(tmp_path):
    table = PIPE_TABLE.replace(
        "|Founder mutations          |", "|Healthy controls           |"
    )
    db = _database(tmp_path, table)
    apply_trust_gate(db)
    assert _founder_reasons(db) == ("quarantine", ["paper_outlier"])


def test_a_missing_or_foreign_source_file_leaves_the_mask(tmp_path):
    db = _database(tmp_path, None)
    apply_trust_gate(db)
    assert _founder_reasons(db) == ("quarantine", ["paper_outlier"])

    other = tmp_path / "other"
    other.mkdir()
    db = _database(other, source_name="99999999_FULL_CONTEXT.md")
    apply_trust_gate(db)
    assert _founder_reasons(db) == ("quarantine", ["paper_outlier"])


def test_a_count_the_reader_derived_is_not_released(tmp_path):
    # A derived fact may cite the row it started from; only a count stated
    # outright is checked against the row.
    db = _database(tmp_path)
    conn = sqlite3.connect(db)
    conn.execute("UPDATE fact_provenance SET provenance_kind='synthesized'")
    conn.commit()
    conn.close()
    assert apply_trust_gate(db)["paper_outlier_row_bound"] == 0
    assert _founder_reasons(db) == ("quarantine", ["paper_outlier"])


def test_a_count_not_declared_per_variant_is_not_released(tmp_path):
    db = _database(tmp_path, role="cohort_total")
    stats = apply_trust_gate(db)
    assert stats["paper_outlier_row_bound"] == 0
    tier, reasons = _founder_reasons(db)
    assert tier == "quarantine" and "count_is_total" in reasons
