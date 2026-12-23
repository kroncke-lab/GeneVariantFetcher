"""Source-backed secondary phenotypes survive storage and trusted projection."""

import json
import sqlite3

import pytest

from benchmarks.codex_paper_eval.db_to_predictions import (
    merge_same_variant,
    rows_for_gene,
)
from harvesting.migrate_to_sqlite import (
    create_database_schema,
    insert_variant_data,
    migrate_extraction_file,
    phenotype_evidence_digest,
)
from pipeline.whole_paper_adapter import adapt_whole_paper_result, load_and_gate_gene


PARTITION = {
    "target_disease": "Brugada syndrome",
    "reported_partition": {
        "positive": 2,
        "negative": 1,
        "quote": "V254M | 2 | 1",
        "locator": "Table 2, row 3",
    },
    "people": [],
}
PERSON = {
    "target_disease": "Brugada syndrome",
    "reported_partition": None,
    "people": [
        {
            "person_label": "P3",
            "linkage_quote": "P3 carried V254M.",
            "target_status": "negative",
            "status_quote": "P3 was BrS-negative.",
            "locator": "Results, paragraph 4",
            "primary_group": "other",
            "findings": [
                {
                    "phenotype": "atrial fibrillation",
                    "quote": "P3 had atrial fibrillation.",
                    "locator": "Follow-up, paragraph 1",
                    "timing": "during follow-up",
                    "role": "adjacent",
                }
            ],
        }
    ],
}


def add_variant(con, pmid, token, context=None):
    con.execute("INSERT OR IGNORE INTO papers (pmid) VALUES (?)", (pmid,))
    return insert_variant_data(
        con.cursor(),
        pmid,
        {
            "gene_symbol": "SCN5A",
            "protein_notation": token,
            "source_layer": "llm_text",
            "phenotype_context": context,
            "penetrance_data": {"total_carriers_observed": 3, "affected_count": 2},
        },
        preserve_existing_evidence=True,
        verified_phenotype_context=True,
    )


def test_roundtrip_distinct_contexts_with_variant_and_publication(tmp_path):
    db = tmp_path / "gvf.db"
    con = create_database_schema(str(db))
    for ctx in (PARTITION, PERSON, PARTITION, PERSON):
        add_variant(con, "111", "p.Val254Met", ctx)
    add_variant(con, "111", "p.Ala341Val")
    add_variant(con, "222", "p.Val254Met")
    assert con.execute("SELECT COUNT(*) FROM variant_phenotype_context").fetchone() == (
        2,
    )
    con.commit()
    con.close()

    rows, _ = rows_for_gene(db, {"111", "222"}, set(), trust_mode="trusted")
    (row,) = [r for r in rows["111"] if "phenotype_context" in r]
    assert "254" in row["variant"]
    assert row["unaffected"] is None
    contexts = [row["phenotype_context"], *row["additional_phenotype_contexts"]]
    assert len(contexts) == 2 and PARTITION in contexts and PERSON in contexts
    assert "phenotype_context" not in rows["222"][0]

    # Existing production databases without the new table remain readable.
    with sqlite3.connect(db) as con:
        con.execute("DROP TABLE variant_phenotype_context")
    legacy, _ = rows_for_gene(db, {"111"}, set(), trust_mode="trusted")
    assert all("phenotype_context" not in r for r in legacy["111"])


def test_masked_field_excluded_paper_and_rejected_identity_hold_context(tmp_path):
    db = tmp_path / "gvf.db"
    con = create_database_schema(str(db))
    matched = add_variant(con, "111", "p.Val254Met", PARTITION)
    add_variant(con, "222", "p.Val254Met", PERSON)
    rejected = add_variant(con, "111", "p.Ala341Val", PERSON)
    con.execute(
        "CREATE TABLE vf_enrichment (variant_id INTEGER, matched INTEGER, fp_class TEXT)"
    )
    con.executemany(
        "INSERT INTO vf_enrichment VALUES (?,?,?)",
        [
            (matched, 1, None),
            (rejected, 0, "residue_unverified"),
        ],
    )
    con.execute(
        """UPDATE penetrance_data SET trust_tier='quarantine',
                   field_trust='{"affected":"trusted","unaffected":"quarantine"}',
                   unaffected_count=1 WHERE variant_id=? AND pmid='111'""",
        (matched,),
    )
    con.execute("""INSERT INTO extraction_metadata (pmid, paper_scope_exclusion_reason)
                   VALUES ('222', 'nonhuman_target_gene_ortholog')""")
    con.commit()
    con.close()

    raw, _ = rows_for_gene(db, {"111", "222"}, set())
    assert all(r.get("phenotype_context") for records in raw.values() for r in records)
    trusted, _ = rows_for_gene(
        db,
        {"111", "222"},
        set(),
        trust_mode="trusted",
        identity_mode="trusted",
    )
    assert len(trusted["111"]) == 1
    assert "222" not in trusted
    assert (
        trusted["111"][0]["affected"] == 2 and trusted["111"][0]["unaffected"] is None
    )
    assert all(
        "phenotype_context" not in r for records in trusted.values() for r in records
    )


def test_context_survives_alias_merge_without_contaminating_another_projection():
    counts = {
        "carriers": None,
        "affected": None,
        "unaffected": None,
        "source_layer": "llm_text",
    }
    first = {"variant": "p.Val254Met", **counts, "unaffected": 1}
    second = {
        "variant": "p.V254M",
        "phenotype_context": PERSON,
        **counts,
        "withheld_primary_fields": ["unaffected"],
    }
    (merged,) = merge_same_variant([first, second], "SCN5A")
    assert merged["phenotype_context"] == PERSON
    assert merged["unaffected"] is None
    (original,) = merge_same_variant([first], "SCN5A")
    assert "phenotype_context" not in original
    assert original["unaffected"] == 1


def test_additive_reload_respects_null_fields_and_replacement_removes_old_context(
    tmp_path,
):
    db = tmp_path / "gvf.db"
    pmid = "29709101"
    path = tmp_path / f"SCN5A_PMID_{pmid}.json"
    base = {
        "gene_symbol": "SCN5A",
        "protein_notation": "p.Val254Met",
        "source_layer": "llm_text",
        "penetrance_data": {"total_carriers_observed": 3},
    }
    con = create_database_schema(str(db))

    def load(changes, *, replace, verified=False):
        doc = {
            "paper_metadata": {"pmid": pmid, "title": "Clinical observations"},
            "extraction_metadata": {"source_sha256": "a" * 64},
            "variants": [{**base, **changes}],
        }
        path.write_text(json.dumps(doc))
        ok, message = migrate_extraction_file(
            con.cursor(),
            path,
            replace_existing_paper=replace,
            verified_phenotype_documents=frozenset([phenotype_evidence_digest(doc)])
            if verified
            else frozenset(),
        )
        assert ok, message
        con.commit()
        rows, _ = rows_for_gene(db, {pmid}, set(), trust_mode="trusted")
        return rows[pmid][0]

    load({"phenotype_context": PARTITION}, replace=False, verified=True)
    bare_counts = {
        "penetrance_data": {"total_carriers_observed": 3, "unaffected_count": 1}
    }
    additive = load(bare_counts, replace=False)
    assert additive["phenotype_context"] == PARTITION
    assert additive["unaffected"] is None
    replaced = load(bare_counts, replace=True)
    assert "phenotype_context" not in replaced
    assert replaced["unaffected"] == 1
    held = load(
        {"unverified_primary_unaffected": True, "unverified_primary_affected": True},
        replace=False,
        verified=True,
    )
    assert held["unaffected"] is None
    assert set(held["withheld_primary_fields"]) == {"affected", "unaffected"}
    assert "phenotype_context" not in held
    con.close()


def test_only_unchanged_verified_v3_output_can_introduce_trusted_context(tmp_path):
    source = tmp_path / "paper.md"
    quote = "| p.Val254Met | 2 | 1 |"
    source.write_text(
        "# Brugada syndrome study\n\n| Variant | BrS+ | BrS− |\n|---|---|---|\n" + quote
    )
    ctx = {
        **PARTITION,
        "reported_partition": {**PARTITION["reported_partition"], "quote": quote},
    }
    raw = {
        "gene": "SCN5A",
        "pmid": "29709101",
        "request_binding": {
            "prompt_version": "v3",
            "target_disease": "Brugada syndrome",
        },
        "variants": [
            {
                "variant": "p.Val254Met",
                "evidence_quote": quote,
                "source_location": "Table 2",
                "carriers": None,
                "affected": None,
                "unaffected": None,
                "uncertain": None,
                "phenotype_context": ctx,
            }
        ],
    }
    doc, _ = adapt_whole_paper_result(raw, source_path=source)
    assert (
        doc["variants"][0]["phenotype_context"]["reported_partition"]["negative"] == 1
    )
    gated = load_and_gate_gene("SCN5A", [doc], tmp_path / "verified")
    assert gated["idempotency"]["idempotent"]
    (saved,) = gated["post_trust_rows"]["29709101"]
    assert saved["phenotype_context"]["reported_partition"] == ctx["reported_partition"]

    # Both a legacy JSON pretending to be verified and an edited genuine
    # adapter result must pass source validation again to introduce claims.
    plain = json.loads(json.dumps(doc))
    plain["phenotype_evidence_sha256"] = phenotype_evidence_digest(plain)
    plain["variants"][0]["verified_phenotype_context"] = True
    path = tmp_path / "SCN5A_PMID_29709101.json"
    path.write_text(json.dumps(plain))
    con = create_database_schema(str(tmp_path / "legacy.db"))
    ok, message = migrate_extraction_file(con.cursor(), path)
    assert ok, message
    assert con.execute("SELECT COUNT(*) FROM variant_phenotype_context").fetchone() == (
        0,
    )
    con.close()

    copied = load_and_gate_gene("SCN5A", [plain], tmp_path / "copy")
    assert "phenotype_context" not in copied["post_trust_rows"]["29709101"][0]
    doc["variants"][0]["phenotype_context"]["reported_partition"]["negative"] = 99
    with pytest.raises(ValueError, match="changed after source verification"):
        load_and_gate_gene("SCN5A", [doc], tmp_path / "edited")
