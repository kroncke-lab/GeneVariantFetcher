"""Which rows of a variant table the off-target gene guard keeps.

A routed table with no mapped Gene column and no caption naming only the target
is filtered row by row: a row that names another gene and not the target is
dropped. A table that names the target where it states its subject (caption,
sheet title or header) and names no other gene anywhere is not filtered, the
way a caption naming the target is not: its clinical words ("Syncope", "Trio",
"Maternal") and capitalised clinical or data abbreviations (CPA, ICD, VUS) name
no gene. Gene symbols printed in capitals (LMNA, TTN, SCN5A), also in italics
or behind a footnote mark ("*TTN*", "†MYPN"), and the rostered genes' aliases
in any case (hERG, RyR2, "ryanodine receptor 2") always name a gene, and any
other table keeps reading every gene-shaped token as a gene.

Every cell is read on its own, so a name in words never runs from one cell into
the next ("Breast cancer" beside a count of 1 is not BRCA1). A count, phenotype
or classification cell decides the row only when it is a genotype label and
nothing else ("LQT1", "CPVT1", "KCNQ1"), in a column holding such labels in at
least two rows; a syndrome, a gene named among other words or a cited title in
such a cell names nothing, one label among prose split into cells is a word of
a sentence, and labels naming the target beside another gene do not say which
variant is whose.
"""

import pytest

from pipeline.table_router import (
    MarkdownTable,
    _genes_labelled_by,
    _infer_column_mapping_from_headers,
    _other_genes_named,
    _row_has_off_target_gene_without_target,
    _table_names_only_target,
    _written_gene_symbol_tokens,
    enumerate_markdown_tables,
    parse_routed_table,
)

# PMID 33606749 Table 1, shortened: the real column labels sit in the second
# header row, so the parser reads them as a data row, and the caption names no
# gene. The first header row names the target ("RYR2 mutation") and nothing in
# the table names another gene.
PROBAND_TABLE = """# Paper

### Table 1

Clinical and genetic summaries of probands.

|  |  | Age |  |  | RYR2 mutation |  |  |  |  | Phenotype of Parents |  |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Patient Number | Sex | Genetic Analysis | Onset | Most severe symptom | Nucleotide | Amino Acids | Location | Genotyped Family Members | Inheritance | Father | Mother |
| 1 | F | 17 | 16 | Syncope | exon 3 deletion | N57_G91del35 | NT | Trio | Maternal | none | AF |
| 2 | F | 11 | 9 | Syncope | exon 3 deletion | N57_G91del35 | NT | P-M | Maternal | none | syncope |
| 3 | F | 9 | 9 | Syncope | 506g>t | R169L | NT | Trio | de novo | none | none |
| 4 | F | 5 | 5 | CPA | 506g>a | R169Q | NT | Trio | de novo | none | none |
| 26 | M | 11 | 11 | CPA | 12458g>t | S4153I | CT | P-F | de novo or M | none | SD |
"""


def _router_variants(text: str, gene: str) -> list:
    variants = []
    for table in enumerate_markdown_tables(text):
        mapping = _infer_column_mapping_from_headers(table, target_gene=gene)
        if mapping:
            variants.extend(parse_routed_table(table, mapping, gene))
    return variants


def _table(header: str, rows: list, caption: str = "", title=None) -> MarkdownTable:
    return MarkdownTable(
        table_id="T1",
        caption=caption,
        header_line=header,
        header_cells=[cell.strip() for cell in header.strip("|").split("|")],
        data_lines=rows,
        char_start=0,
        char_end=400,
        sheet_title=title,
    )


def test_proband_table_keeps_rows_whose_words_name_no_gene():
    variants = _router_variants(PROBAND_TABLE, "RYR2")

    carriers = {
        v["protein_notation"]: v["penetrance_data"]["total_carriers_observed"]
        for v in variants
    }
    assert carriers == {"N57_G91del35": 2, "R169L": 1, "R169Q": 1, "S4153I": 1}


@pytest.mark.parametrize(
    "cells",
    [
        ["12", "Female", "Syncope", "c.1259G>A", "p.Arg420Gln", "Maternal"],
        ["3", "Male", "Swimming", "Pool", "p.Arg420Gln", "Unknown"],
        ["nan", "c.1259G>A", "p.Arg420Gln", "nan", "Yes"],
        ["1", "F", "de novo", "p.Arg169Leu", "none", "syncope"],
        ["2", "F", "P-M", "p.Arg169Leu", "Trio"],
    ],
)
def test_ordinary_words_do_not_name_another_gene(cells):
    assert _other_genes_named("| " + " | ".join(cells) + " |", "RYR2") == set()


@pytest.mark.parametrize(
    "word",
    [
        "CPA",
        "ICD",
        "SIDS",
        "HCM",
        "LVH",
        "IDC",
        "VUS",
        "SNV",
        "OMIM",
        "IVS",
        "IVS6",
        "PM2",
        "PVS1",
        "IIIC",
        "LEU",
    ],
)
def test_clinical_and_data_abbreviations_do_not_name_another_gene(word):
    assert (
        _other_genes_named(f"| 7 | {word} | c.1259G>A | p.Arg420Gln |", "RYR2") == set()
    )


# A table headed with the target whose clinical cells hold capitalised
# abbreviations and ordinary words, none of them a gene.
ABBREVIATION_TABLE = """# Paper

### Table 2

| Patient | Event | Device | RYR2 variant | Protein | Classification |
|---|---|---|---|---|---|
| 1 | CPA | ICD | c.1259G>A | p.Arg420Gln | VUS |
| 2 | Syncope | None | c.506G>T | p.Arg169Leu | PM2, PP3 |
"""


def test_a_declared_table_keeps_rows_whose_capitals_are_clinical_abbreviations():
    proteins = [
        v["protein_notation"] for v in _router_variants(ABBREVIATION_TABLE, "RYR2")
    ]

    assert proteins == ["p.Arg420Gln", "p.Arg169Leu"]


@pytest.mark.parametrize(
    ("gene_cell", "gene"),
    [
        ("LMNA", "LMNA"),
        ("TTN", "TTN"),
        ("ENG", "ENG"),
        ("SCN5A", "SCN5A"),
        ("MYH7", "MYH7"),
        ("TYR", "TYR"),
        ("CXorf56", "CXORF56"),
        ("C12orf57", "C12ORF57"),
        ("*TTN*", "TTN"),
        ("†MYPN", "MYPN"),
        ("CASQ2-", "CASQ2"),
        ("hERG", "KCNH2"),
        ("RyR2", "RYR2"),
        ("minK", "KCNE1"),
        ("Nav1.5", "SCN5A"),
        ("ryanodine receptor 2", "RYR2"),
    ],
)
def test_gene_symbols_and_rostered_aliases_still_name_a_gene(gene_cell, gene):
    cells = ["4", "Female", "Syncope", "p.Arg190Gln", gene_cell]

    # A table printing it is never the target's alone, and the row guard
    # drops the row.
    assert gene in _other_genes_named("| " + " | ".join(cells) + " |", "KCNQ1")
    assert _row_has_off_target_gene_without_target(cells, "KCNQ1")


@pytest.mark.parametrize("gene_cell", ["*TTN*", "†MYPN", "C12orf57", "Nav1.5"])
def test_marked_symbols_name_their_gene_in_any_table(gene_cell):
    # Nothing else in the row reads as a gene, so only the symbol can drop it.
    assert _row_has_off_target_gene_without_target(
        [gene_cell, "c.100A>G", "p.Lys34Arg"], "KCNH2"
    )


# A table naming the target in its header beside rows that print another
# gene's symbol: it is not the target's alone, so every row is read word by
# word, and the row naming LMNA is dropped.
SYMBOL_IN_ROW_TABLE = """# Paper

### Table 3

| Patient | KCNQ1 variant | Protein | Second finding |
|---|---|---|---|
| 4 | c.569G>A | p.Arg190Gln | LMNA |
| 5 | c.727C>T | p.Arg243Cys | |
"""


def test_a_table_printing_another_gene_is_read_word_by_word():
    proteins = [
        v["protein_notation"] for v in _router_variants(SYMBOL_IN_ROW_TABLE, "KCNQ1")
    ]

    assert proteins == ["p.Arg243Cys"]


# A BRCA2 supplement (cDNA on U43746.1) whose rows name no gene at all. Read
# in a BRCA1 run its "Novel" and "Frameshift" words count as other genes'
# symbols; the same rows under a header naming BRCA1 are BRCA1's.
NOVEL_ROWS = [
    "| Novel | 11A | c.2307delT | p.Ile770Phefs*2 | Frameshift | 1 |",
    "| Novel | 11B | c.3756_3759del | p.Ser1253Argfs*10 | Frameshift | 2 |",
]
NOVEL_MAPPING = {"cdna": 2, "protein": 3, "patient_count": 5}


def test_rows_of_a_table_naming_no_gene_still_read_every_token():
    cells = ["Novel", "11A", "c.2307delT", "p.Ile770Phefs*2", "Frameshift"]
    unnamed = _table(
        "| Report | Exon | Nucleotide | Protein | Effect | Carriers |", NOVEL_ROWS
    )
    declared = _table(
        "| Report | Exon | BRCA1 nucleotide | Protein | Effect | Carriers |",
        NOVEL_ROWS,
    )

    assert _row_has_off_target_gene_without_target(cells, "BRCA1")
    assert parse_routed_table(unnamed, NOVEL_MAPPING, "BRCA1") == []
    assert [
        v["protein_notation"]
        for v in parse_routed_table(declared, NOVEL_MAPPING, "BRCA1")
    ] == ["p.Ile770Phefs*2", "p.Ser1253Argfs*10"]


def test_written_tokens_keep_symbols_and_drop_words():
    assert _written_gene_symbol_tokens("Syncope Trio Maternal nan P-M CPA") == set()
    assert _written_gene_symbol_tokens("LMNA; TTN (ENG)") == {"LMNA", "TTN", "ENG"}
    assert _written_gene_symbol_tokens("*TTN* †MYPN CASQ2-") == {"TTN", "MYPN", "CASQ2"}
    assert _written_gene_symbol_tokens("hERG") == {"HERG"}
    assert _written_gene_symbol_tokens("CXorf56, C12orf57") == {"CXORF56", "C12ORF57"}
    assert _written_gene_symbol_tokens("BRCA1/2") == {"BRCA1", "BRCA2"}
    assert _written_gene_symbol_tokens("S4/S5") == set()


def test_a_symbol_against_a_cell_border_still_names_its_gene():
    # Fixed-width conversions print the first cell against the pipe.
    assert _other_genes_named("|MYH7       |c.1208G>A |1 |", "MYBPC3") == {"MYH7"}
    assert _other_genes_named("|MYBPC3     |c.2504G>T |1 |", "MYBPC3") == set()


def test_a_table_is_declared_the_targets_by_its_caption_title_or_header():
    header = "| Patient | Nucleotide | Amino acid | Symptom |"
    rows = ["| 1 | c.506G>T | p.Arg169Leu | Syncope |"]

    assert _table_names_only_target(
        _table("| Patient | RYR2 variant | Amino acid | Symptom |", rows), "RYR2"
    )
    assert _table_names_only_target(
        _table(header, rows, caption="Table 1. RYR2 variants in CPVT"), "RYR2"
    )
    assert _table_names_only_target(_table(header, rows, title="RYR2 carriers"), "RYR2")
    # Named nowhere, named only in a data cell, or named beside another gene,
    # the table is not the target's alone.
    assert not _table_names_only_target(_table(header, rows), "RYR2")
    assert not _table_names_only_target(
        _table(header, ["| 1 | c.506G>T | p.Arg169Leu | RYR2 carrier |"]), "RYR2"
    )
    assert not _table_names_only_target(
        _table("| Patient | RYR2 variant | CASQ2 variant | Symptom |", rows), "RYR2"
    )
    assert not _table_names_only_target(
        _table(
            "| Patient | RYR2 variant | Amino acid | Symptom |",
            rows + ["| 2 | c.1A>G | p.Met1Val | TTN |"],
        ),
        "RYR2",
    )


def test_an_alias_that_reads_as_clinical_prose_declares_no_table():
    # LDLR's search term "FH" heads family-history columns too.
    rows = ["| 1 | Yes | c.313+1G>A | Proband |"]

    assert not _table_names_only_target(
        _table("| Patient | FH | Nucleotide | Relation |", rows), "LDLR"
    )
    assert _table_names_only_target(
        _table("| Patient | FH | LDLR variant | Relation |", rows), "LDLR"
    )


# PMID 22857948 Table 5 shape: an MYH7 table whose caption did not reach the
# parser. Its comments name the MYBPC3 variant two probands also carry, so the
# target is named in data cells and never where the table states its subject.
MYH7_TABLE_WITH_MYBPC3_COMMENTS = """# Paper

| Exon/intron | Nucleotide change | Coding effect | Consequence | Index patients | Patient ID | Comments |
| --- | --- | --- | --- | --- | --- | --- |
| 9 | c.788T>C | I263T | Missense | 3 | F1; F2; F42 | Associated with S928L ( MYBPC3 ) |
| 22 | c.2539_2541delAAG | K847del | In-frame deletion | 1 | F57 |  |
"""


def test_a_target_named_only_in_data_cells_does_not_declare_the_table():
    proteins = [
        v["protein_notation"]
        for v in _router_variants(MYH7_TABLE_WITH_MYBPC3_COMMENTS, "MYBPC3")
    ]

    assert "K847del" not in proteins


# PMID 11598149 shape: the "BRCA1/2" column says which gene each row is, so the
# table names BRCA2 as well and its words keep counting in a BRCA1 run.
PAIRED_GENE_TABLE = """# Paper

| Sample | Histology | Stage | Grade | BRCA1/2 | Mutation |
|---|---|---|---|---|---|
| 213 | Serous | III | 2 | 2 | 6174delT |
| 009 | Serous | III | 3 | 1 | 185delAG |
"""


def test_paired_shorthand_names_both_genes():
    assert _router_variants(PAIRED_GENE_TABLE, "BRCA1") == []


# PMID 15466642 shape: the only per-row gene is a genotype label (LQT1, LQT2,
# CPVT1) in a column read as phenotype, whose cells the token scan skips.
SWIMMING_TABLE = MarkdownTable(
    table_id="T1",
    caption="",
    header_line="|Case |Relation |Sex |Age |Location |Activity |Genotype |Mutation |Region |",
    header_cells=[
        "Case",
        "Relation",
        "Sex",
        "Age",
        "Location",
        "Activity",
        "Genotype",
        "Mutation",
        "Region",
    ],
    data_lines=[
        "| 7 | S | M | 12 | N/A | Swimming | LQT1 | S225L | S4 |",
        "| 9 | FM1 | M | 6 | Pool | Swimming | LQT1 | R243C | S4/S5 |",
        "| 30 | S | F | 11 | N/A | Swimming | LQT2 | T613M | Pore |",
        "| 31 | S | M | 17 |  | Swimming | CPVT1 | P164S | N-term |",
    ],
    char_start=0,
    char_end=400,
)


@pytest.mark.parametrize(
    ("gene", "expected"),
    [("KCNQ1", ["S225L"]), ("KCNH2", ["T613M"]), ("RYR2", ["P164S"])],
)
def test_genotype_label_in_a_phenotype_column_decides_the_row(gene, expected):
    # R243C's row also prints "FM1" in capitals, so its LQT1 label cannot
    # outweigh that, and the table names other genes, so the row stays out.
    variants = parse_routed_table(SWIMMING_TABLE, {"protein": 7, "phenotype": 6}, gene)

    assert [v["protein_notation"] for v in variants] == expected


# Carriers of two genes' variants: a genotype cell naming both ("LQT1 + LQT2",
# "KCNQ1, KCNH2") leaves open which of the row's variants is whose, while a
# cell naming one gene still says whose the row is.
DOUBLE_LABEL_TABLE = MarkdownTable(
    table_id="T2",
    caption="",
    header_line=SWIMMING_TABLE.header_line,
    header_cells=SWIMMING_TABLE.header_cells,
    data_lines=[
        "| 40 | S | M | 12 | N/A |  | LQT1 + LQT2 | G189R | S2 |",
        "| 41 | S | F | 15 | N/A |  | KCNQ1, KCNH2 | R231C | S4 |",
        "| 7 | S | M | 12 | N/A |  | LQT1 | S225L | S4 |",
    ],
    char_start=0,
    char_end=300,
)


@pytest.mark.parametrize(("gene", "expected"), [("KCNQ1", ["S225L"]), ("KCNH2", [])])
def test_labels_naming_the_target_beside_another_gene_do_not_keep_a_row(gene, expected):
    variants = parse_routed_table(
        DOUBLE_LABEL_TABLE, {"protein": 7, "phenotype": 6}, gene
    )

    assert [v["protein_notation"] for v in variants] == expected


# PMID 28720088 shape: two-column PDF prose read as a table. One cell of the
# sentence "carriers of the KCNQ1 A341V pathogenic variant (n = 205) from a
# South African founder population" holds the target's symbol, in a column
# the mapping reads as affected; the sentence cites another study's carriers.
PROSE_FRAGMENT_TABLE = MarkdownTable(
    table_id="T34",
    caption="",
    header_line=(
        "|  |  |  |  |  | ants in LQTS | patients |  | was performed |  "
        "| in carriers | of the |"
    ),
    header_cells=[
        "",
        "",
        "",
        "",
        "",
        "ants in LQTS",
        "patients",
        "",
        "was performed",
        "",
        "in carriers",
        "of the",
    ],
    data_lines=[
        "| Discussion |  |  |  |  | KCNQ1 | A341V | pathogenic |  | variant "
        "| (n = | 205) from a |"
    ],
    char_start=0,
    char_end=300,
)


def test_one_label_among_prose_split_into_cells_keeps_no_row():
    mapping = {"affected": 5, "protein": 6}

    assert parse_routed_table(PROSE_FRAGMENT_TABLE, mapping, "KCNQ1") == []


def test_context_cells_name_genes_only_through_whole_labels():
    assert _row_has_off_target_gene_without_target(
        ["7", "S225L"], "KCNH2", context_cells=["LQT1"]
    )
    assert not _row_has_off_target_gene_without_target(
        ["7", "S225L"], "KCNH2", context_cells=["LQT2"]
    )
    assert not _row_has_off_target_gene_without_target(
        ["7", "S", "Swimming", "S225L", "S4"], "KCNQ1", context_cells=["LQT1"]
    )
    # Phenotype abbreviations and disease loci label no gene.
    assert _genes_labelled_by("EDMD2", "LMNA") == set()
    assert _genes_labelled_by("DCM, AF", "LMNA") == set()
    # A transposed gene list (PMID 20809527) names the target in a column read
    # as a count, but its other cells print other genes' symbols.
    assert _row_has_off_target_gene_without_target(
        ["Gene", "KCNH2", "SCN5A", "KCNE1"], "KCNQ1", context_cells=["KCNQ1"]
    )


@pytest.mark.parametrize(
    ("cell", "genes"),
    [
        ("LQT1", {"KCNQ1"}),
        ("LQT1‡", {"KCNQ1"}),
        ("*KCNQ1*", {"KCNQ1"}),
        ("KCNQ1 (LQT1)", {"KCNQ1"}),
        ("KCNQ1 mutation carrier", {"KCNQ1"}),
        ("LQT1 + LQT2", {"KCNQ1", "KCNH2"}),
        ("CPVT1", {"RYR2"}),
        ("HERG", {"KCNH2"}),
        ("Nav1.5", {"SCN5A"}),
        # Names in words, syndromes and mixed-case protein names in prose.
        ("Breast cancer 1", set()),
        ("Timothy syndrome", set()),
        ("Andersen-Tawil", set()),
        ("ANDERSEN-TAWIL", set()),
        ("hERG blocker", set()),
        # A gene among other words, a test result, a citation, a count.
        ("APOE e3/e4", set()),
        ("BRCA2 negative", set()),
        ("KCNQ1-", set()),
        ("Functional assays for classification of BRCA2 variants", set()),
        ("1", set()),
        ("", set()),
    ],
)
def test_a_context_cell_labels_its_row_only_when_it_is_a_genotype_label(cell, genes):
    assert _genes_labelled_by(cell, "KCNQ1") == genes


def test_the_target_labels_its_row_off_the_roster_but_an_ambiguous_alias_does_not():
    assert _genes_labelled_by("LMNA", "LMNA") == {"LMNA"}
    assert _genes_labelled_by("IRIS", "BRCA1") == set()


def test_a_cited_title_in_a_context_cell_does_not_keep_a_row():
    # PMID 21638052 shape: a likelihood-ratio cell carries an EndNote record
    # whose title names the target. The row is decided by its other cells.
    cells = ["c.8350C>T", "p.R2784W", "probably damaging/ tolerated/ neutral"]
    citation = (
        "1.17 Farrugia 2008 Functional assays for classification of BRCA2 variants"
    )

    assert _row_has_off_target_gene_without_target(
        cells, "BRCA2", context_cells=[citation]
    )


def test_a_name_in_words_never_runs_from_one_cell_into_the_next():
    # "Breast cancer" and "1" in two cells are not BRCA1's name "breast cancer 1",
    # so they neither name the target nor keep the "Novel" row in a BRCA1 run,
    # nor name BRCA1 in a BRCA2 table.
    assert _row_has_off_target_gene_without_target(
        ["P1", "Breast cancer", "1", "Novel", "c.1813dupA"], "BRCA1"
    )
    assert _other_genes_named("| Breast cancer | 1 | c.5946delT |", "BRCA2") == set()
    assert (
        _other_genes_named("| Breast cancer | 1 |\n| Ovarian cancer | 2 |", "BRCA2")
        == set()
    )
    assert _other_genes_named("Breast cancer\n1", "BRCA2") == set()
    # Within one cell the name still counts.
    assert _other_genes_named("| breast cancer 1 |", "BRCA2") == {"BRCA1"}


# A BRCA2 proband table whose phenotype column ("Breast cancer") stands beside
# its carrier count ("1").
BRCA2_PROBAND_TABLE = """# Paper

### Table 1

| Patient | Diagnosis | Carriers | BRCA2 variant | Inheritance |
|---|---|---|---|---|
| P1 | Breast cancer | 1 | c.5946delT | Maternal |
| P2 | Ovarian cancer | 2 | c.6174delT | Paternal |
"""


def test_a_phenotype_beside_a_count_names_no_gene():
    variants = _router_variants(BRCA2_PROBAND_TABLE, "BRCA2")

    carriers = {
        v["cdna_notation"]: v["penetrance_data"]["total_carriers_observed"]
        for v in variants
    }
    assert carriers == {"c.5946delT": 1, "c.6174delT": 2}


# A table that names no gene: its "Novel" rows read as another gene's in a
# BRCA1 run, and a phenotype beside a count of 1 must not spell BRCA1's name.
NO_GENE_TABLE = """# Paper

### Table 1

| Patient | Phenotype | No. of carriers | Nucleotide change | Amino acid change | Report |
|---|---|---|---|---|---|
| P1 | Breast cancer | 1 | c.1813dupA | p.Ile605Asnfs*11 | Novel |
| P2 | Ovarian cancer | 1 | c.2808_2811del | p.Ala938Profs*21 | Novel |
"""


def test_a_phenotype_beside_a_count_keeps_no_row_of_a_table_naming_no_gene():
    assert _router_variants(NO_GENE_TABLE, "BRCA1") == []


# Syndromes in a phenotype column are the carriers' phenotypes, even where the
# roster keeps them as another gene's search term (CACNA1C, KCNJ2).
SYNDROME_TABLE = """# Paper

### Table 1

| Patient | Phenotype | Nucleotide | Amino acid |
|---|---|---|---|
| 1 | Timothy syndrome | c.1714C>T | p.Arg572Cys |
| 2 | Andersen-Tawil syndrome | c.2254G>A | p.Gly752Arg |
| 3 | LQTS | c.1682C>T | p.Ala561Val |
"""


def test_a_syndrome_in_a_phenotype_cell_names_no_gene():
    proteins = [
        v["protein_notation"] for v in _router_variants(SYNDROME_TABLE, "KCNH2")
    ]

    assert proteins == ["p.Arg572Cys", "p.Gly752Arg", "p.Ala561Val"]


# Panel results whose gene column carries no "Gene" header, with the symbols
# in italics or behind a footnote mark (PMIDs 35284542, 24440382 shapes).
MARKED_PANEL_TABLE = """# Paper

Table 1. Rare variants among the cases

| Finding | Variant | Cases | Controls |
|---|---|---|---|
| †MYBPC3 | R409G | 1 | 0/394 |
| †SCN5A | R1193Q | 2 | 0/394 |
| *AKAP9* | Ile1414Val | 1 | 0/394 |
"""


def test_italic_and_footnoted_symbols_keep_other_genes_rows_out():
    proteins = [
        v["protein_notation"] for v in _router_variants(MARKED_PANEL_TABLE, "SCN5A")
    ]

    assert proteins == ["R1193Q"]


# PMID 20624503 Table 3 shape: the first divider names an off-roster gene the
# parser does not accept as a divider, so its rows reach the row guard; the
# table names other genes, so their domain words keep counting there.
HCM_TABLE = """# Paper

Table 3 Mutations associated with hypertrophic cardiomyopathy in 92 unrelated index patients.

| Exon/intron | Nucleotide change | Mutation | Affected probands | Type mutation or affected domain | Comments |
| --- | --- | --- | --- | --- | --- |
| MYH7 |  |  |  |  |  |
| 13 | c.1208G>A | p.Arg403Gln | 1 | S1-Actin binding |  |
| 16 | c.1816G>A | p.Val606Met | 2 | S1-Actin binding |  |
| MYBPC3 |  |  |  |  |  |
| 25 | c.2504G>T | p.Arg835Leu | 1 | C6 |  |
| TNNT2 |  |  |  |  |  |
| 9 | c.280C>T | p.Arg94Cys | 1 | Tropomyosin binding |  |
"""


def test_rows_above_an_unaccepted_divider_stay_out_of_a_multi_gene_table():
    proteins = [v["protein_notation"] for v in _router_variants(HCM_TABLE, "MYBPC3")]

    assert proteins == ["p.Arg835Leu"]
