"""A compact Structured Outputs wire format for source-backed whole-paper variant rows."""

import json

from .whole_paper import (
    ASCERTAINMENT_VALUES,
    COUNT_TYPE_VALUES,
    ENDPOINT_GUIDANCE,
    STUDY_DESIGN_VALUES,
    parse_response,
)
from .phenotype_context import PhenotypeContext

TEXT = {"type": "string"}
MAYBE_TEXT = {"type": ["string", "null"]}
COUNT = {"type": ["integer", "null"]}
FIELDS = {"n": "carriers", "f": "affected", "u": "unaffected", "t": "uncertain"}


def record(properties):
    return {
        "type": "object",
        "additionalProperties": False,
        "properties": properties,
        "required": list(properties),
    }


def array(items):
    return {"type": "array", "items": items}


PROOF = record(
    {
        "k": array({"type": "string", "enum": list(FIELDS)}),
        "q": TEXT,
        "l": TEXT,
        "h": TEXT,
        "type": TEXT,
        "audit": MAYBE_TEXT,
    }
)
PROOF_V2 = record(
    {
        "k": array({"type": "string", "enum": list(FIELDS)}),
        "q": TEXT,
        "l": TEXT,
        "h": TEXT,
        "type": {"type": "string", "enum": list(COUNT_TYPE_VALUES)},
        "audit": MAYBE_TEXT,
    }
)
ROW = record(
    {
        "v": TEXT,
        "a": array(TEXT),
        "c": MAYBE_TEXT,
        "p": MAYBE_TEXT,
        "q": TEXT,
        "l": TEXT,
        **dict.fromkeys(FIELDS, COUNT),
        "e": array(PROOF),
    }
)
ROW_V2 = record(
    {
        "v": TEXT,
        "a": array(TEXT),
        "c": MAYBE_TEXT,
        "p": MAYBE_TEXT,
        "q": TEXT,
        "l": TEXT,
        **dict.fromkeys(FIELDS, COUNT),
        "e": array(PROOF_V2),
    }
)
FORMAT = {
    "type": "json_schema",
    "name": "publication_variants",
    "strict": True,
    "schema": record(
        {
            "gene": TEXT,
            "pmid": TEXT,
            "study_type": TEXT,
            "coverage_notes": TEXT,
            "source_limitations": array(TEXT),
            "rows": array(ROW),
        }
    ),
}
FORMAT_V2 = {
    "type": "json_schema",
    "name": "publication_variants_v2",
    "strict": True,
    "schema": record(
        {
            "gene": TEXT,
            "pmid": TEXT,
            "study_type": TEXT,
            "study_design": {"type": "string", "enum": list(STUDY_DESIGN_VALUES)},
            "ascertainment": {"type": "string", "enum": list(ASCERTAINMENT_VALUES)},
            "coverage_notes": TEXT,
            "source_limitations": array(TEXT),
            "rows": array(ROW_V2),
        }
    ),
}


# Azure's strict subset uses the same records and enums as the parser.
# Numeric bounds and nonempty-text checks are applied by the local model.
def wire_schema(schema):
    if isinstance(schema, list):
        return [wire_schema(value) for value in schema]
    if isinstance(schema, dict):
        return {
            key: wire_schema(value)
            for key, value in schema.items()
            if key not in {"title", "minimum", "minLength"}
        }
    return schema


context_schema = wire_schema(PhenotypeContext.model_json_schema())
context_types = context_schema.pop("$defs")
ROW_V3 = record(
    {
        **ROW_V2["properties"],
        "phenotype_context": {"anyOf": [context_schema, {"type": "null"}]},
    }
)
VARIANT_CLASS_ENUM = [
    "missense",
    "nonsense",
    "frameshift",
    "inframe_indel",
    "synonymous",
    "start_loss",
    "stop_loss",
    "utr_regulatory",
    "splice",
    "deep_intronic",
    "large_deletion",
    "large_duplication",
    "cnv",
    "exon_deletion",
    "exon_duplication",
    "complex",
    "other",
]
ROW_V2_COMPREHENSIVE = record(
    {
        **ROW_V2["properties"],
        "s": MAYBE_TEXT,
        "vc": {"type": ["string", "null"], "enum": [*VARIANT_CLASS_ENUM, None]},
        "sd": MAYBE_TEXT,
        "g": MAYBE_TEXT,
    }
)
FORMAT_V2_COMPREHENSIVE = {
    "type": "json_schema",
    "name": "publication_variants_v2_comprehensive",
    "strict": True,
    "schema": record(
        {
            **FORMAT_V2["schema"]["properties"],
            "rows": array(ROW_V2_COMPREHENSIVE),
        }
    ),
}
FORMAT_V3 = {
    "type": "json_schema",
    "name": "publication_variants_v3",
    "strict": True,
    "schema": {
        **record({**FORMAT_V2["schema"]["properties"], "rows": array(ROW_V3)}),
        "$defs": context_types,
    },
}

WIRE_GUIDANCE = """
Return the extraction using the supplied structured wire format. Preserve all the study, attribution, evidence and counting rules. Each named row contains v=variant, a=aliases, c=cDNA, p=protein, q=verbatim identity evidence, l=the printed source section, table/figure and row locator, n=number of carriers, f=affected, u=unaffected, t=uncertain. Unknown counts are null. e is a list of proofs for the numeric counts. One proof may cover fields sharing the identical evidence. k lists covered field keys from n/f/u/t; q and l give the count quote and locator (use '=' to reuse the row's quote or locator), h is the count column/heading, type is the semantic count type and audit is a short derivation when doing arithmetic. For a row with no numbers return an empty e list. Give proofs for every numeric field. List every identity in an individual named row; no implicit defaults, row arrays, samples or generated code. For large tables use concise exact excerpts and compact locators. The application expands the field names deterministically.
"""

WIRE_GUIDANCE_V2 = """
Return the extraction using the supplied structured wire format (v2). Set study_design and ascertainment using the closed enums accurately for the human clinical evidence in the paper. Preserve all single-gene attribution, evidence and counting rules; never emit variants of neighboring genes or external databases, and do not copy carriers onto affected on referral tables without an explicit diagnosis column. Each named row contains v=variant, a=aliases, c=cDNA, p=protein, q=verbatim identity evidence, l=the printed source section, table/figure and row locator, n=number of carriers, f=affected, u=unaffected, t=uncertain (ensure f+u+t <= n whenever n is non-null). Unknown counts are null. e is a list of proofs for the numeric counts. One proof may cover fields sharing the identical evidence. k lists covered field keys from n/f/u/t; q and l give the count quote and locator (use '=' to reuse the row's quote or locator), h is the count column/heading, type uses the closed semantic count_type enum (distinguishing family_count from per_variant_carrier), and audit is a short derivation when doing arithmetic. For a row with no numbers return an empty e list. Give proofs for every numeric field. List every identity in an individual named row; no implicit defaults, row arrays, samples or generated code. For large tables use concise exact excerpts and compact locators. The application expands the field names deterministically.
"""


WIRE_GUIDANCE_V2_COMPREHENSIVE = (
    WIRE_GUIDANCE_V2.replace("(v2)", "(v2_clinical_comprehensive)")
    + "\nAdditional non-missense row fields: s=verbatim source_notation as printed "
    "(or null), vc=closed variant_class enum (missense|nonsense|frameshift|inframe_indel|"
    "synonymous|start_loss|stop_loss|utr_regulatory|splice|deep_intronic|large_deletion|"
    "large_duplication|cnv|exon_deletion|exon_duplication|complex|other or null), "
    "sd=canonical structural_description for exon/whole-gene/CNV events (e.g. 'deletion "
    "of exon 3', 'duplication of exons 9-14', 'whole-gene deletion', or null), and "
    "g=genomic_position or cytogenetic band when no c./p. applies (or null).\n"
)

WIRE_GUIDANCE_V3 = WIRE_GUIDANCE_V2.replace("(v2)", "(v3)") + ENDPOINT_GUIDANCE
FORMATS = {
    "v1": FORMAT,
    "v2": FORMAT_V2,
    "v2_clinical": FORMAT_V2,
    "v2_clinical_patient": FORMAT_V2,
    "v2_clinical_comprehensive": FORMAT_V2_COMPREHENSIVE,
    "v2_scoped": FORMAT_V2,
    "v2_evidence": FORMAT_V2,
    "v3": FORMAT_V3,
}


def decode(
    text, gene, pmid, *, prompt_version: str = "v1", target_disease: str | None = None
):
    wire = json.loads(text)
    # Preserve the model's actual paper binding for parse_response to verify.
    paper = {k: v for k, v in wire.items() if k != "rows"}
    paper["variants"] = []
    for r in wire["rows"]:
        evidence = {}
        for proof in r["e"]:
            if not proof["q"].strip() or not proof["l"].strip():
                raise ValueError("Missing count evidence or locator")
            item = {
                "quote": proof["q"],
                "locator": proof["l"],
                "column": proof["h"],
                "count_type": proof["type"],
            }
            if proof["audit"]:
                item["audit"] = proof["audit"]
            for key in proof["k"]:
                field = FIELDS[key]
                if field in evidence:
                    raise ValueError("Ambiguous duplicate count evidence")
                evidence[field] = item
        counts = {field: r[k] for k, field in FIELDS.items()}
        if set(evidence) != {key for key, v in counts.items() if v is not None}:
            raise ValueError("Numeric fields and their evidence do not reconcile")
        paper["variants"].append(
            {
                "variant": r["v"],
                "aliases": r["a"],
                "cdna_notation": r["c"],
                "protein_notation": r["p"],
                **(
                    {
                        "source_notation": r.get("s"),
                        "variant_class": r.get("vc"),
                        "structural_description": r.get("sd"),
                        "genomic_position": r.get("g"),
                    }
                    if prompt_version == "v2_clinical_comprehensive"
                    else {}
                ),
                "evidence_quote": r["q"],
                "source_location": r["l"],
                **counts,
                "count_evidence": evidence,
                **(
                    {"phenotype_context": r["phenotype_context"]}
                    if "phenotype_context" in r and prompt_version == "v3"
                    else {}
                ),
            }
        )
    return parse_response(
        json.dumps(paper),
        gene,
        pmid,
        prompt_version=prompt_version,
        target_disease=target_disease,
    )
