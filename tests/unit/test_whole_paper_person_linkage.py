"""Person-to-allele linkage and group counts for the whole-paper reader (V3).

Each accepted form has a neighbouring case that must be refused. The packets
are synthetic; they follow the layouts of family reports, per-person sections
and side-by-side patient/control tables.
"""

from __future__ import annotations

import pytest

from pipeline.whole_paper_adapter import adapt_whole_paper_result
from pipeline.whole_paper_phenotypes import PacketPhenotypes


def person(label, link, status="unknown", status_quote="", findings=()):
    return dict(
        person_label=label,
        linkage_quote=link,
        target_status=status,
        status_quote=status_quote,
        locator="Results",
        findings=list(findings),
    )


def finding(phenotype, quote, role="adjacent"):
    return dict(
        phenotype=phenotype, quote=quote, locator="Results", timing=None, role=role
    )


def row(
    variant,
    identity,
    people=(),
    *,
    partition=None,
    affected=None,
    unaffected=None,
    carriers=None,
):
    proof = {
        "quote": "=",
        "locator": "=",
        "column": "",
        "count_type": "per_variant_carrier",
    }
    counts = {"carriers": carriers, "affected": affected, "unaffected": unaffected}
    return {
        "variant": variant,
        "evidence_quote": identity,
        "source_location": "Results",
        "carriers": carriers,
        "affected": affected,
        "unaffected": unaffected,
        "uncertain": None,
        "count_evidence": {k: proof for k, v in counts.items() if v is not None},
        "phenotype_context": dict(
            target_disease=None, reported_partition=partition, people=list(people)
        ),
    }


def adapt(tmp_path, packet, rows, *, gene="SCN5A", target="Brugada syndrome"):
    source = tmp_path / "paper.md"
    source.write_text(packet, encoding="utf-8")
    for r in rows:
        r["phenotype_context"]["target_disease"] = target
    doc, audit = adapt_whole_paper_result(
        dict(
            gene=gene,
            pmid="100",
            request_binding={"prompt_version": "v3", "target_disease": target},
            variants=rows,
        ),
        source_path=source,
    )
    return doc["variants"], audit


def kept(variant_doc):
    return [p["person_label"] for p in variant_doc["phenotype_context"]["people"]]


# --- per-person sections and "the same mutation" -----------------------------

SECTIONS = """# A family with Brugada syndrome

#### Proband (III-3)

The patient tested positive for BrS during a flecainide test. Sequencing revealed a heterozygous nonsense mutation p.Arg1316* in the SCN5A gene.

#### Older Son (IV-9)

This patient is the older son of the proband. He was diagnosed with BrS after a positive ajmaline test. This patient was found to carry the same SCN5A mutation found in the proband.

#### Nephew (IV-11)

This patient is another nephew of the proband. This patient was found to be negative for both the NF1 and SCN5A mutations found in other family members.
"""
IDENTITY = (
    "Sequencing revealed a heterozygous nonsense mutation p.Arg1316* in the SCN5A gene."
)
SAME = "This patient was found to carry the same SCN5A mutation found in the proband."
ABSENT = "This patient was found to be negative for both the NF1 and SCN5A mutations found in other family members."


def test_section_title_and_same_mutation_link_a_relative_but_not_a_noncarrier(tmp_path):
    people = [
        person(
            "III-3",
            IDENTITY,
            "positive",
            "The patient tested positive for BrS during a flecainide test.",
        ),
        person(
            "IV-9",
            SAME,
            "positive",
            "He was diagnosed with BrS after a positive ajmaline test.",
        ),
        person("IV-11", ABSENT),
    ]
    (out,), audit = adapt(tmp_path, SECTIONS, [row("p.Arg1316*", IDENTITY, people)])
    assert kept(out) == ["III-3", "IV-9"]
    assert [p["primary_group"] for p in out["phenotype_context"]["people"]] == [
        "affected",
        "affected",
    ]
    assert (
        "unverified_or_duplicate_person"
        in audit["phenotype_context_reductions"][0]["rules"]
    )


def test_same_mutation_needs_a_single_reported_allele(tmp_path):
    packet = (
        SECTIONS
        + "\nA second variant, p.Gly400Arg, was found in an unrelated patient.\n"
    )
    rows = [
        row("p.Arg1316*", IDENTITY, [person("IV-9", SAME)]),
        row(
            "p.Gly400Arg",
            "A second variant, p.Gly400Arg, was found in an unrelated patient.",
        ),
    ]
    first, _ = adapt(tmp_path, packet, rows)[0]
    assert kept(first) == []


def test_same_mutation_of_another_gene_is_not_a_link(tmp_path):
    packet = SECTIONS.replace(SAME, "He carried the NF1 mutation found in his father.")
    people = [person("IV-9", "He carried the NF1 mutation found in his father.")]
    (out,), _ = adapt(tmp_path, packet, [row("p.Arg1316*", IDENTITY, people)])
    assert kept(out) == []


# --- side-by-side table with patient and control identifiers -----------------

TABLE = """# Variants in patients and controls

| Patient | Variant | Co-morbidities | Control | Variant |
| --- | --- | --- | --- | --- |
| 1 | p.Ser1400Gly | Fatigue | 1 | p.Arg1119His |
| 2 | p.Ser1400Gly, p.Cys2559Tyr | Chronic pain | 2 | p.Gly2145Arg |
"""
ROW1 = "| 1 | p.Ser1400Gly | Fatigue | 1 | p.Arg1119His |"
ROW2 = "| 2 | p.Ser1400Gly, p.Cys2559Tyr | Chronic pain | 2 | p.Gly2145Arg |"


def test_table_identifier_column_links_each_person_to_their_own_cells(tmp_path):
    rows = [
        row(
            "p.Ser1400Gly",
            ROW1,
            [
                person("Patient 1", ROW1, findings=[finding("Fatigue", ROW1, "other")]),
                person("Patient 2", ROW2),
                person("Control 1", ROW1),  # the control's cells name another allele
            ],
        ),
        row(
            "p.Arg1119His",
            ROW1,
            [person("Control 1", ROW1, findings=[finding("Fatigue", ROW1, "other")])],
        ),
        row("p.Cys2559Tyr", ROW2, [person("Patient 2", ROW2)]),
    ]
    docs, _ = adapt(tmp_path, TABLE, rows, gene="RYR2", target="CPVT")
    assert kept(docs[0]) == ["Patient 1", "Patient 2"]
    assert (
        docs[0]["phenotype_context"]["people"][0]["findings"][0]["phenotype"]
        == "Fatigue"
    )
    assert kept(docs[1]) == ["Control 1"]
    # Fatigue is printed in the patient's cells of the shared row.
    assert docs[1]["phenotype_context"]["people"][0]["findings"] == []
    assert kept(docs[2]) == ["Patient 2"]


# --- family prose: genotype and people in different sentences ----------------

FAMILY = """# A family with long QT syndrome

Figure 1 shows the pedigree. The proband (II-6) was a 47 year old woman. The proband was clinically diagnosed as LQTS. Her mother also had syncope.

NGS was performed on the proband and her mother (II-6; I-2).

A deletion mutation, c.381_408del, was revealed in both the proband and her mother. No mutation at this site was found in available unaffected family members.
"""
NGS = "NGS was performed on the proband and her mother (II-6; I-2)."
REVEALED = "A deletion mutation, c.381_408del, was revealed in both the proband and her mother."
NONE_FOUND = (
    "No mutation at this site was found in available unaffected family members."
)
ZERO = dict(positive=None, negative=0, quote=NONE_FOUND, locator="Results")


def family_people():
    return [
        person(
            "II-6",
            NGS + " ... " + REVEALED,
            "positive",
            "The proband was clinically diagnosed as LQTS.",
        ),
        person("I-2", NGS + " ... " + REVEALED),
    ]


def test_paragraph_opening_with_a_figure_reference_is_indexed_as_prose():
    packet = PacketPhenotypes(FAMILY)
    assert any("the proband (ii-6) was a 47 year old woman" in b for b in packet.blocks)
    assert packet.proband_id() == "ii-6"


def test_family_prose_links_people_when_one_allele_is_reported(tmp_path):
    (out,), _ = adapt(
        tmp_path,
        FAMILY,
        [
            row(
                "c.381_408del",
                REVEALED,
                family_people(),
                partition=ZERO,
                unaffected=0,
                carriers=2,
            )
        ],
        gene="KCNH2",
        target="long QT syndrome",
    )
    people = out["phenotype_context"]["people"]
    assert [p["person_label"] for p in people] == ["II-6", "I-2"]
    # The proband's diagnosis is read from "the proband", her printed pedigree ID.
    assert people[0]["primary_group"] == "affected"
    # An explicit screen of unaffected relatives closes the unaffected count at zero.
    assert out["penetrance_data"]["unaffected_count"] == 0
    assert "unverified_primary_unaffected" not in out


def test_with_two_alleles_a_person_needs_a_sentence_naming_them_and_the_allele(
    tmp_path,
):
    packet = FAMILY + "\nAn unrelated patient carried c.1000C>T.\n"
    rows = [
        row(
            "c.381_408del",
            REVEALED,
            family_people(),
            partition=ZERO,
            unaffected=0,
            carriers=2,
        ),
        row("c.1000C>T", "An unrelated patient carried c.1000C>T."),
    ]
    first = adapt(tmp_path, packet, rows, gene="KCNH2", target="long QT syndrome")[0][0]
    # One sentence names the proband with the allele. Her mother's pedigree ID
    # and the allele never share a sentence, and "no mutation" is ambiguous.
    assert kept(first) == ["II-6"]
    assert first["penetrance_data"]["unaffected_count"] is None


def test_explicit_zero_is_refused_when_a_negative_carrier_is_described(tmp_path):
    packet = FAMILY + "\nPatient 9 carried c.381_408del. Patient 9 was LQTS-negative.\n"
    people = family_people() + [
        person(
            "Patient 9",
            "Patient 9 carried c.381_408del.",
            "negative",
            "Patient 9 was LQTS-negative.",
        )
    ]
    (out,), _ = adapt(
        tmp_path,
        packet,
        [
            row(
                "c.381_408del",
                REVEALED,
                people,
                partition=ZERO,
                unaffected=0,
                carriers=3,
            )
        ],
        gene="KCNH2",
        target="long QT syndrome",
    )
    assert "Patient 9" in kept(out)
    assert out["penetrance_data"]["unaffected_count"] is None


def test_one_person_under_two_labels_is_counted_for_neither(tmp_path):
    people = family_people() + [person("proband", REVEALED)]
    (out,), _ = adapt(
        tmp_path,
        FAMILY,
        [row("c.381_408del", REVEALED, people)],
        gene="KCNH2",
        target="long QT syndrome",
    )
    assert kept(out) == ["I-2"]


# --- several alleles: one clause must name the person and the allele ---------

COMPOUND = """# Two KCNQ1 variants in a family

The proband (II-2) is a 45-year old woman. A nonsense variant, p.Glu39X, was detected in the KCNQ1 gene of the proband. The proband was negative for variants in other LQT genes.

The son (III-1) of the proband was heterozygous both for p.E39X and p.P448R, which were inherited from the proband. Her husband (II-3) carried p.P448R, whereas her mother (I-2) carried p.E39X.

The asymptomatic sister II-10 does not carry the p.Glu39X variant.
"""
E39X = "A nonsense variant, p.Glu39X, was detected in the KCNQ1 gene of the proband."
SON = "The son (III-1) of the proband was heterozygous both for p.E39X and p.P448R"
PARENTS = "Her husband (II-3) carried p.P448R, whereas her mother (I-2) carried p.E39X."


def compound_rows(extra_e39x=(), son_on_p448r=True):
    return [
        row(
            "p.Glu39X",
            E39X,
            [person("II-2", E39X), person("III-1", SON), *extra_e39x],
        ),
        row(
            "p.Pro448Arg",
            "Her husband (II-3) carried p.P448R",
            [person("III-1", SON)] if son_on_p448r else [],
        ),
    ]


def test_proband_identifier_one_letter_notation_and_compound_carrier(tmp_path):
    docs, _ = adapt(
        tmp_path,
        COMPOUND,
        compound_rows([person("I-2", PARENTS), person("II-3", PARENTS)]),
        gene="KCNQ1",
        target="long QT syndrome",
    )
    # II-2 is the proband; p.E39X is p.Glu39X; the mother's clause names only
    # her allele. The husband's clause names the other allele.
    assert kept(docs[0]) == ["II-2", "III-1", "I-2"]
    assert kept(docs[1]) == ["III-1"]


def test_sentence_naming_two_alleles_needs_the_reader_to_list_the_person_on_both(
    tmp_path,
):
    docs, _ = adapt(
        tmp_path,
        COMPOUND,
        compound_rows(son_on_p448r=False),
        gene="KCNQ1",
        target="long QT syndrome",
    )
    assert kept(docs[0]) == ["II-2"]


def test_a_stated_noncarrier_is_refused_and_other_genes_do_not_count(tmp_path):
    sister = person(
        "II-10", "The asymptomatic sister II-10 does not carry the p.Glu39X variant."
    )
    docs, _ = adapt(
        tmp_path,
        COMPOUND,
        compound_rows([sister]),
        gene="KCNQ1",
        target="long QT syndrome",
    )
    # The proband's negative screen of other genes does not make her a non-carrier.
    assert kept(docs[0]) == ["II-2", "III-1"]


# --- relatives named through the proband --------------------------------------

RELATIVES = """# A Brugada syndrome family

The proband is a 38-year-old woman with syncope. Genetic testing revealed the variant p.Val1429Met in the SCN5A gene.

The proband’s 59-year-old mother is asymptomatic. She underwent an ajmaline challenge, which resulted positive. Genetic testing was positive for the familial variant p.Val1429Met.
"""
MOTHER = "The proband’s 59-year-old mother is asymptomatic. ... Genetic testing was positive for the familial variant p.Val1429Met."
PROBAND = "The proband is a 38-year-old woman with syncope. ... Genetic testing revealed the variant p.Val1429Met in the SCN5A gene."


def test_possessive_label_with_an_inserted_age_and_drug_challenge_status(tmp_path):
    people = [
        person(
            "proband’s mother",
            MOTHER,
            "positive",
            "She underwent an ajmaline challenge, which resulted positive.",
        ),
        person(
            "proband",
            PROBAND,
            findings=[
                finding(
                    "asymptomatic", "The proband’s 59-year-old mother is asymptomatic."
                )
            ],
        ),
    ]
    (out,), _ = adapt(
        tmp_path,
        RELATIVES,
        [
            row(
                "p.Val1429Met",
                "Genetic testing revealed the variant p.Val1429Met in the SCN5A gene.",
                people,
            )
        ],
    )
    mother, proband = out["phenotype_context"]["people"]
    assert (mother["target_status"], mother["primary_group"]) == (
        "positive",
        "affected",
    )
    # The mother's sentence does not belong to the proband.
    assert proband["findings"] == []


@pytest.mark.parametrize(
    "sentence, expected",
    [
        ("She underwent an ajmaline challenge, which resulted positive.", "positive"),
        ("She underwent an ajmaline challenge, which was not positive.", "unknown"),
        ("Her ajmaline test was negative.", "unknown"),
    ],
)
def test_only_a_positive_drug_challenge_is_a_brugada_diagnosis(
    tmp_path, sentence, expected
):
    packet = RELATIVES.replace(
        "She underwent an ajmaline challenge, which resulted positive.", sentence
    )
    people = [person("proband’s mother", MOTHER, "positive", sentence)]
    (out,), _ = adapt(
        tmp_path,
        packet,
        [
            row(
                "p.Val1429Met",
                "Genetic testing revealed the variant p.Val1429Met in the SCN5A gene.",
                people,
            )
        ],
    )
    assert out["phenotype_context"]["people"][0]["target_status"] == expected


def test_numbered_subtype_is_a_positive_but_not_a_negative_diagnosis(tmp_path):
    packet = FAMILY.replace(
        "clinically diagnosed as LQTS", "finally diagnosed as LQT2"
    ) + ("\nPatient 9 carried c.381_408del. Patient 9 was LQT2-negative.\n")
    people = [
        person(
            "II-6",
            NGS + " ... " + REVEALED,
            "positive",
            "The proband was finally diagnosed as LQT2.",
        ),
        person(
            "Patient 9",
            "Patient 9 carried c.381_408del.",
            "negative",
            "Patient 9 was LQT2-negative.",
        ),
    ]
    (out,), _ = adapt(
        tmp_path,
        packet,
        [row("c.381_408del", REVEALED, people)],
        gene="KCNH2",
        target="long QT syndrome",
    )
    assert [p["target_status"] for p in out["phenotype_context"]["people"]] == [
        "positive",
        "unknown",
    ]


# --- a printed group of negative carriers -------------------------------------

GROUP = """# A family with CPVT

The genetic analysis in proband II6 revealed the variant p.Arg4608Gln in the RYR2 gene. Her daughter died suddenly.

We also identified 7 carriers who were clinically negative for CPVT in the next generation. STATEMENT
"""
SEVEN = "We also identified 7 carriers who were clinically negative for CPVT in the next generation."
PROBAND_II6 = "The genetic analysis in proband II6 revealed the variant p.Arg4608Gln in the RYR2 gene."


def group_row(count=7, negative=7):
    people = [
        person("II6", PROBAND_II6),
        person("Daughter of proband II6", PROBAND_II6 + " Her daughter died suddenly."),
    ]
    partition = dict(positive=None, negative=negative, quote=SEVEN, locator="Abstract")
    return row(
        "p.Arg4608Gln",
        PROBAND_II6,
        people,
        partition=partition,
        unaffected=count,
        carriers=13,
    )


def test_group_called_asymptomatic_survives_an_unverified_person(tmp_path):
    packet = GROUP.replace(
        "STATEMENT", "All the seven asymptomatic carriers received nadolol."
    )
    (out,), audit = adapt(tmp_path, packet, [group_row()], gene="RYR2", target="CPVT")
    assert kept(out) == ["II6"]  # the composed label for the daughter is not printed
    assert out["phenotype_context"]["reported_partition"]["asymptomatic"] is True
    assert out["penetrance_data"]["unaffected_count"] == 7


@pytest.mark.parametrize(
    "statement, count, negative",
    [
        ("They received nadolol.", 7, 7),  # nothing rules out an adjacent finding
        ("All the six asymptomatic carriers received nadolol.", 7, 7),  # another group
        (
            "All the seven asymptomatic carriers received nadolol.",
            6,
            7,
        ),  # count differs
        ("All the seven asymptomatic carriers received nadolol.", 6, 6),  # not printed
    ],
)
def test_group_count_is_withheld_without_matching_source_support(
    tmp_path, statement, count, negative
):
    packet = GROUP.replace("STATEMENT", statement)
    (out,), _ = adapt(
        tmp_path, packet, [group_row(count, negative)], gene="RYR2", target="CPVT"
    )
    assert out["penetrance_data"]["unaffected_count"] is None
    assert out["unverified_primary_unaffected"] is True


def test_a_relative_named_through_the_proband_does_not_lend_the_proband_findings(
    tmp_path,
):
    packet = """# A Brugada syndrome family

The proband is a 38-year-old woman with syncope.

Genetic testing in this family revealed p.Val1429Met in the SCN5A gene.

The proband’s 59-year-old mother is asymptomatic. The brother of the proband had palpitations.
"""
    link = "The proband is a 38-year-old woman with syncope. ... Genetic testing in this family revealed p.Val1429Met in the SCN5A gene."
    people = [
        person(
            "proband",
            link,
            findings=[
                finding("syncope", "The proband is a 38-year-old woman with syncope."),
                finding(
                    "asymptomatic", "The proband’s 59-year-old mother is asymptomatic."
                ),
                finding("palpitations", "The brother of the proband had palpitations."),
            ],
        )
    ]
    (out,), _ = adapt(
        tmp_path,
        packet,
        [
            row(
                "p.Val1429Met",
                "Genetic testing in this family revealed p.Val1429Met in the SCN5A gene.",
                people,
            )
        ],
    )
    (proband,) = out["phenotype_context"]["people"]
    assert [f["phenotype"] for f in proband["findings"]] == ["syncope"]


def test_an_unconfirmed_reader_diagnosis_is_unknown_and_a_stated_phenotype_is_positive(
    tmp_path,
):
    packet = SECTIONS.replace(
        "He was diagnosed with BrS after a positive ajmaline test.",
        "He has a convincing BrS phenotype. He fainted twice.",
    )
    people = [
        person(
            "III-3",
            IDENTITY,
            "positive",
            "Sequencing revealed a heterozygous nonsense mutation p.Arg1316* in the SCN5A gene.",
            [
                finding(
                    "positive",
                    "The patient tested positive for BrS during a flecainide test.",
                )
            ],
        ),
        person("IV-9", SAME, "positive", "He has a convincing BrS phenotype."),
    ]
    (out,), _ = adapt(tmp_path, packet, [row("p.Arg1316*", IDENTITY, people)])
    first, second = out["phenotype_context"]["people"]
    # The proband's status sentence does not state the diagnosis: left open,
    # never recorded as a related phenotype only.
    assert (first["target_status"], first["primary_group"]) == ("unknown", "unknown")
    assert (second["target_status"], second["primary_group"]) == (
        "positive",
        "affected",
    )


def test_drug_induced_lqts_is_not_affected_and_is_tagged_dilqts(tmp_path):
    packet = (
        "# Drug-Induced QT Prolongation in a KCNH2 Carrier\n\n"
        "In this study, we describe a patient without prior cardiac history who "
        "developed drug-induced LQTS and was found to carry a rare KCNH2 variant.\n\n"
        "A 48-year-old female presented after medication exposure. Genetic "
        "sequencing revealed c.1066C>T (p.Arg356Cys) in KCNH2.\n"
    )
    link = (
        "A 48-year-old female presented after medication exposure. Genetic "
        "sequencing revealed c.1066C>T (p.Arg356Cys) in KCNH2."
    )
    stat = (
        "In this study, we describe a patient without prior cardiac history who "
        "developed drug-induced LQTS and was found to carry a rare KCNH2 variant."
    )
    people = [
        person(
            "48-year-old female",
            link,
            "positive",
            stat,
            findings=[finding("drug-induced LQTS", stat, role="target")],
        )
    ]
    (out,), audit = adapt(
        tmp_path,
        packet,
        [row("p.Arg356Cys", link, people, carriers=1, affected=1)],
        gene="KCNH2",
        target="long QT syndrome",
    )
    (patient,) = out["phenotype_context"]["people"]
    assert patient["target_status"] == "unknown"
    assert patient["primary_group"] == "other"
    assert patient["clinical_tags"] == ["diLQTS"]
    assert any(
        f["role"] == "adjacent" and f.get("clinical_tag") == "diLQTS"
        for f in patient["findings"]
    )
    assert out["penetrance_data"]["affected_count"] is None
    assert out["unverified_primary_affected"] is True

    # Even when the patient's own sentence explicitly says "diagnosed with LQTS"
    # qualified as drug-induced LQTS, _status() must refuse positive inherited LQTS.
    same_para = (
        "# Drug-Induced LQTS Case\n\n"
        "A 48-year-old female carried c.1066C>T (p.Arg356Cys) in KCNH2 and "
        "was diagnosed with LQTS (drug-induced LQTS) after medication exposure.\n"
    )
    same_s = (
        "A 48-year-old female carried c.1066C>T (p.Arg356Cys) in KCNH2 and "
        "was diagnosed with LQTS (drug-induced LQTS) after medication exposure."
    )
    (out2,), _ = adapt(
        tmp_path,
        same_para,
        [
            row(
                "p.Arg356Cys",
                same_s,
                [person("48-year-old female", same_s, "positive", same_s)],
                carriers=1,
                affected=1,
            )
        ],
        gene="KCNH2",
        target="long QT syndrome",
    )
    (patient2,) = out2["phenotype_context"]["people"]
    assert patient2["target_status"] == "unknown"
    assert patient2["primary_group"] == "other"
    assert patient2["clinical_tags"] == ["diLQTS"]
    assert out2["penetrance_data"]["affected_count"] is None


def test_jlns1_and_reclassification_certify_positive_lqts(tmp_path):
    packet = (
        "# Family Study\n\n"
        "Proband II-2 carried homozygous p.Glu39X in KCNQ1. We concluded the "
        "homozygous nonsense variant in the proband is the cause of her JLNS1.\n\n"
        "Genetic screening of her children (III-1 and III-2) revealed that they "
        "were heterozygous for the nonsense variant. III-2 had clinical reclassification "
        "of the clinical diagnosis from idiopathic VF to LQT2.\n\n"
        "Proband II-2 also carried p.Pro448Arg.\n"
    )
    r_nonsense = row(
        "p.Glu39X",
        "Proband II-2 carried homozygous p.Glu39X in KCNQ1.",
        [
            person(
                "II-2",
                "Proband II-2 carried homozygous p.Glu39X in KCNQ1.",
                "positive",
                "We concluded the homozygous nonsense variant in the proband is the cause of her JLNS1.",
            ),
            person(
                "III-2",
                "Genetic screening of her children (III-1 and III-2) revealed that they were heterozygous for the nonsense variant.",
                "positive",
                "III-2 had clinical reclassification of the clinical diagnosis from idiopathic VF to LQT2.",
            ),
        ],
    )
    r_missense = row(
        "p.Pro448Arg",
        "Proband II-2 also carried p.Pro448Arg.",
        [person("II-2", "Proband II-2 also carried p.Pro448Arg.")],
    )
    (out_n, _), _ = adapt(
        tmp_path,
        packet,
        [r_nonsense, r_missense],
        gene="KCNQ1",
        target="long QT syndrome",
    )
    by_lbl = {p["person_label"]: p for p in out_n["phenotype_context"]["people"]}
    assert set(by_lbl) == {"II-2", "III-2"}
    assert by_lbl["II-2"]["primary_group"] == "affected"
    assert by_lbl["III-2"]["primary_group"] == "affected"


def test_single_proband_relative_possessive_links_across_paragraphs(tmp_path):
    packet = (
        "# A Brugada Family\n\n"
        "The proband carried p.Val1429Met in the SCN5A gene.\n\n"
        "Her maternal uncle carried the same familial variant. Her maternal uncle "
        "was diagnosed with BrS after aborted cardiac arrest.\n"
    )
    people = [
        person(
            "proband’s maternal uncle",
            "Her maternal uncle carried the same familial variant.",
            "positive",
            "Her maternal uncle was diagnosed with BrS after aborted cardiac arrest.",
        )
    ]
    (out,), _ = adapt(
        tmp_path,
        packet,
        [
            row(
                "p.Val1429Met",
                "The proband carried p.Val1429Met in the SCN5A gene.",
                people,
            )
        ],
    )
    (uncle,) = out["phenotype_context"]["people"]
    assert (uncle["target_status"], uncle["primary_group"]) == ("positive", "affected")
