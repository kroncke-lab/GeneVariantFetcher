#!/usr/bin/env python3
"""Write the corrected Cardiac4 penetrance scripts from the originals.

The three scripts live with their outputs, outside git, under
``results/cardiac4_penetrance_handoff_20261220`` and
``results/cardiac4_penetrance_e2e_20261220``. This file is the record of what
changed in them: it reads the originals (kept, with checksums, in
``results/cardiac4_penetrance_rerun_20261220/original_scripts_backup``), checks
each against its SHA-256, applies the replacements below, each of which must
match exactly once, and writes the result.

What changes:

* **Allele mapping.** A simple protein change is tied to its gnomAD alleles
  from its label alone, the same way for the reference and every automated
  stage, and every allele that encodes it is summed
  (``scripts.enrich_from_variantfeatures.protein_label_alleles``, which also
  holds the SCN5A Q1077 numbering proof). The handoff records the mapping in
  ``MANIFEST.json`` (``allele_resolver``) and lists every allele of a row in a
  new column, ``vf_variant_ids``.
* **One variant per allele set.** Two labels that resolve to the same alleles
  (SCN5A A1427S on the 2,015-residue numbering and A1428S on the 2,016-residue
  one) are one row in the variant tables, under the higher-numbered label;
  ``merged_labels`` lists the other.
* **Crosswalk.** When the handoff used that mapping, the density script (a) no
  longer credits a reader row to a reference variant by cDNA string when both
  are missense labels at different residues that resolve to different alleles,
  and (b) gives a reference variant the reader has no row for the gnomAD count
  of the variant itself instead of the count of one allele.
* **Reproducibility.** ``PEN_ALLELE_RESOLVER=original`` restores the published
  mapping, and the density script follows the manifest, so the published
  numbers can be regenerated.
* **Plumbing.** Output folders come from ``PEN_HANDOFF_ROOT`` and
  ``PEN_E2E_ROOT`` (defaults: the published folders). ``PEN_STAGES`` selects
  stages and may name four replay stages (06 to 09). The gene filter uses the
  indexed symbol. The fit script takes its stage keys from the stage ids and
  skips the stage-03/05 spotlight table when those stages are absent.

The ablation script and the two figure builders that read these scripts' output
are corrected by the companion ``fix_downstream_scripts.py``.

Usage: fix_penetrance_scripts.py <originals_dir> <handoff_dir> <e2e_dir>
"""

from __future__ import annotations

import hashlib
import sys
from pathlib import Path

ORIGINAL_SHA256 = {
    "build_penetrance_handoff.py": "235b8c3294718e82",
    "run_stage_b_penetrance_density.py": "f4840795c481751e",
    "run_stage_c_bayesian_penetrance.py": "f50db64d1ee359dc",
}


def patch(text: str, edits: list[tuple[str, str]], name: str) -> str:
    for old, new in edits:
        if text.count(old) != 1:
            raise SystemExit(
                f"{name}: expected one match, got {text.count(old)}: {old[:70]!r}"
            )
        text = text.replace(old, new)
    return text


HANDOFF_EDITS = [
    (
        'Never mutates any source database or frozen benchmark artifact.\n"""\n',
        '''Never mutates any source database or frozen benchmark artifact.

Environment (2026-12-20; with none set, the six published stages are written to
the published folder):
  PEN_HANDOFF_ROOT     output folder.
  PEN_STAGES           comma-separated stage ids to build; may name the replay
                       stages in EXTRA_STAGES.
  PEN_ALLELE_RESOLVER  protein_all_alleles (default): a simple protein change is
                       tied to its gnomAD alleles from its label alone, the same
                       way for the reference and every stage, and every allele
                       that encodes it is summed. original: the mapping the
                       numbers published on 2026-12-20 were made with.
"""
''',
    ),
    (
        'OUT_ROOT = REPO / "results" / "cardiac4_penetrance_handoff_20261220"\n',
        "OUT_ROOT = Path(\n"
        '    os.environ.get("PEN_HANDOFF_ROOT")\n'
        '    or REPO / "results" / "cardiac4_penetrance_handoff_20261220"\n'
        ")\n"
        'RESOLVER = os.environ.get("PEN_ALLELE_RESOLVER", "protein_all_alleles")\n'
        'assert RESOLVER in {"original", "protein_all_alleles"}, RESOLVER\n',
    ),
    (
        "from utils.gene_metadata import default_variantfeatures_db_path\n",
        "from scripts.enrich_from_variantfeatures import (\n"
        "    PRINTED_POSITION,\n"
        "    protein_label_alleles,\n"
        "    scn5a_q1077del_reference_active,\n"
        ")\n"
        "from utils.gene_metadata import (\n"
        "    default_variantfeatures_db_path,\n"
        "    resolve_variantfeatures_gene_symbols,\n"
        ")\n",
    ),
    (
        "AA3_TO_1 = {\n",
        """REPLAY = REPO / "results" / "cardiac4_reader_projection_replay_20261220"


def _replay_stage(stage_id: str, label: str, description: str, arm: str) -> dict[str, Any]:
    return {
        "stage_id": stage_id,
        "label": label,
        "kind": "gvf_sqlite",
        "description": description,
        "source_paths": {
            g: REPLAY / f"{arm}/{g}/20261220_table_cohort_projection/{g}.db" for g in GENES
        },
    }


# $0 replays of the saved stage-04 readings. Built only when named in PEN_STAGES.
EXTRA_STAGES = [
    _replay_stage(
        "stage_06_sol62_replay_as_run",
        "Sol standalone, saved readings re-adapted with unchanged code",
        "Harness check: must equal stage_04 at the count level.",
        "projection_off",
    ),
    _replay_stage(
        "stage_07_sol62_case_table_projection",
        "Sol standalone + reader-lane case-table projection",
        "Saved readings re-adapted with the case-table projection only.",
        "projection_on",
    ),
    _replay_stage(
        "stage_08_sol62_all_changes",
        "Sol standalone + projection, compendium rule and false-high fixes",
        "Saved readings re-adapted with the case-table projection, the "
        "referral-compendium title rule, whole-row control-arm masking and the "
        "variantFeatures allele-matching fixes.",
        "with_compendium_title_rule/projection_on",
    ),
    _replay_stage(
        "stage_09_sol62_three_rereads",
        "Stage 08 with three papers re-read after their supplement text was restored",
        "As stage_08, with new readings of SCN5A 27566755, SCN5A 25904541 and RYR2 28404607.",
        "with_three_rereads/projection_on",
    ),
]
_KEEP = [s for s in os.environ.get("PEN_STAGES", "").split(",") if s]
if _KEEP:
    _known = {s["stage_id"] for s in STAGES + EXTRA_STAGES}
    assert set(_KEEP) <= _known, sorted(set(_KEEP) - _known)
    STAGES = [s for s in STAGES + EXTRA_STAGES if s["stage_id"] in _KEEP]

AA3_TO_1 = {
""",
    ),
    (
        """        WHERE UPPER(c.gene_symbol) = ?
        \"\"\",
        (gene.upper(),),
    ).fetchall()
""",
        """        WHERE c.gene_symbol IN ({symbols})
        ORDER BY c.rowid  -- the table-scan order of the original query: ties keep their winner
        \"\"\".format(symbols=",".join("?" * len(_symbols))),
        _symbols,
    ).fetchall()
""",
    ),
    (
        "    conn.row_factory = sqlite3.Row\n\n    rows = conn.execute(\n",
        "    conn.row_factory = sqlite3.Row\n"
        "    _symbols = resolve_variantfeatures_gene_symbols(conn, gene)\n"
        "    assert _symbols, gene\n\n    rows = conn.execute(\n",
    ),
    (
        """    return {
        "by_vid": by_vid,
        "by_short_p": dict(by_short_p),
        "by_cdna": dict(by_cdna),
        "qc_pass_pop_pool": qc_pass_pop_only_pool,
    }
""",
        """    # Reference residue by position, to tell which SCN5A numbering a label uses.
    residues: dict[int, set[str]] = defaultdict(set)
    for d in best_by_vid.values():
        if d["aa_ref"] and d["aa_pos"]:
            residues[int(d["aa_pos"])].add(str(d["aa_ref"]).upper())
    max_pos = max(residues, default=0)
    return {
        "by_vid": by_vid,
        "by_short_p": dict(by_short_p),
        "by_cdna": dict(by_cdna),
        "qc_pass_pop_pool": qc_pass_pop_only_pool,
        "residues": dict(residues),
        "q1077del_reference": gene.upper() == "SCN5A"
        and scn5a_q1077del_reference_active(max_pos, dict(residues)),
    }


def resolve_protein_alleles(vf_index: dict[str, Any], key: str) -> tuple[list[int], str]:
    \"\"\"Every warehouse allele that encodes one simple protein change.

    The answer depends only on the gene and the protein label, so the reference
    and every automated stage get the same gnomAD carriers for the same variant.
    The rule, including which numbering an SCN5A label past residue 1077 uses,
    is ``protein_label_alleles`` in ``scripts/enrich_from_variantfeatures.py``
    (unit-tested there). A tandem-residue tie is decided on gnomAD carriers.
    \"\"\"
    found = protein_label_alleles(
        key,
        vf_index["by_short_p"],
        vf_index["by_vid"],
        residues=vf_index["residues"],
        q1077del_reference=vf_index["q1077del_reference"],
        weight=lambda rec: rec["gnomad_carriers"],
    )
    how = "protein_all_alleles" if found.reading == PRINTED_POSITION else found.reading
    return list(found.vf_ids), how
""",
    ),
    (
        """    \"\"\"Resolve one variant to matching VariantFeatures record(s) with SCN5A Q1077 tandem awareness.\"\"\"
    by_vid = vf_index["by_vid"]
""",
        """    \"\"\"Resolve one variant to matching VariantFeatures record(s).

    ``protein_all_alleles`` resolves a simple protein change from the label
    alone, identically for the reference and every stage, and returns every
    allele that encodes it; other variants use the cDNA string, then the
    stage's own id. ``original`` keeps the order the published numbers were
    made with (stage's own id, cDNA string, then protein), under which the two
    sides of one variant could carry different gnomAD counts.
    \"\"\"
    by_vid = vf_index["by_vid"]
    if RESOLVER == "protein_all_alleles":
        for cand in (hgvs_p, variant):
            key = to_short_protein(cand).upper()
            if key and P1_MISSENSE_RE.match(key):
                vids, how = resolve_protein_alleles(vf_index, key)
                return [by_vid[v] for v in vids], (how if vids else "unmatched")
        if hgvs_c:
            vids = vf_index["by_cdna"].get(hgvs_c.split(":")[-1].strip().lower())
            if vids:
                return [by_vid[v] for v in vids], "cdna_exact"
        if vf_vid is not None and int(vf_vid) in by_vid:
            return [by_vid[int(vf_vid)]], "vf_variant_id"
        return [], "unmatched"
""",
    ),
    (
        """    # Build variant-level donor rows
    donor_fields = [
""",
        """    # One variant per allele set. SCN5A papers print one allele under two
    # residue numbers (A1427S on the 2,015-residue numbering is A1428S on the
    # 2,016-residue one). Both labels resolve to the same alleles, so their rows
    # are one variant. It keeps the higher-numbered label, the numbering of the
    # structure. In the other genes two labels never share an allele.
    labels_merged = 0
    if RESOLVER == "protein_all_alleles":
        labels_by_alleles: dict[tuple[int, ...], list[str]] = defaultdict(list)
        for gkey, slot in agg_by_key.items():
            if slot["vf_recs_by_vid"] and P1_MISSENSE_RE.match(gkey):
                labels_by_alleles[tuple(sorted(slot["vf_recs_by_vid"]))].append(gkey)
        for gkeys in labels_by_alleles.values():
            gkeys.sort(key=lambda k: int(P1_MISSENSE_RE.match(k).group(2)), reverse=True)
            keep = agg_by_key[gkeys[0]]
            for other_key in gkeys[1:]:
                other = agg_by_key.pop(other_key)
                for field in ("a_vals", "u_vals", "c_vals"):
                    keep[field].extend(other[field])
                keep["pmids"] |= other["pmids"]
                keep["layers"] |= other["layers"]
                keep.setdefault("merged_labels", []).append(other["canonical_variant"])
                labels_merged += 1

    # Build variant-level donor rows
    donor_fields = [
""",
    ),
    (
        """        "vf_variant_id", "canonical_grch38_key", "n_pmids", "pmids",
    ]
""",
        """        "vf_variant_id", "canonical_grch38_key", "n_pmids", "pmids",
        "vf_variant_ids",  # every allele summed into gnomad_carriers; vf_variant_id is the most carried
        "merged_labels",  # other labels of the same alleles folded into this row
    ]
""",
    ),
    (
        """                "pmids": ";".join(sorted(s["pmids"], key=lambda x: int(x) if x.isdigit() else 999999999)),
            }
""",
        """                "pmids": ";".join(sorted(s["pmids"], key=lambda x: int(x) if x.isdigit() else 999999999)),
                "vf_variant_ids": ";".join(str(v) for v in sorted(s["vf_recs_by_vid"])),
                "merged_labels": ";".join(sorted(s.get("merged_labels", []))),
            }
""",
    ),
    (
        """                "n_pmids": 0,
                "pmids": "",
            }
""",
        """                "n_pmids": 0,
                "pmids": "",
                "vf_variant_ids": str(vid),
                "merged_labels": "",
            }
""",
    ),
    (
        '        "unique_lit_variants": len(lit_donor_rows),\n',
        '        "unique_lit_variants": len(lit_donor_rows),\n'
        '        "labels_merged_by_allele": labels_merged,\n',
    ),
    (
        '        "handoff_root": str(OUT_ROOT),\n',
        '        "allele_resolver": RESOLVER,\n        "handoff_root": str(OUT_ROOT),\n',
    ),
]

STAGE_B_EDITS = [
    (
        "Outputs live strictly under:\n"
        "  /Users/kronckbm/GitRepos/GeneVariantFetcher/results/cardiac4_penetrance_e2e_20261220/\n"
        '"""\n',
        '''Outputs live strictly under PEN_E2E_ROOT, by default:
  /Users/kronckbm/GitRepos/GeneVariantFetcher/results/cardiac4_penetrance_e2e_20261220/
The handoff is read from PEN_HANDOFF_ROOT (default: the published handoff).

The reference-to-stage crosswalk follows the handoff's ``allele_resolver``. A
handoff made with ``protein_all_alleles`` gets the two 2026-12-20 corrections in
``match_gold_to_stage``; a handoff without the key, or made with ``original``,
is matched exactly as published.
"""
''',
    ),
    (
        'HANDOFF_MANIFEST = (\n    GVF_REPO / "results/cardiac4_penetrance_handoff_20261220/MANIFEST.json"\n)\n',
        "import os as _os\n\n"
        "HANDOFF_MANIFEST = (\n"
        "    Path(\n"
        '        _os.environ.get("PEN_HANDOFF_ROOT")\n'
        '        or GVF_REPO / "results/cardiac4_penetrance_handoff_20261220"\n'
        "    )\n"
        '    / "MANIFEST.json"\n'
        ")\n",
    ),
    (
        'OUT_ROOT = GVF_REPO / "results/cardiac4_penetrance_e2e_20261220"\n',
        "OUT_ROOT = Path(\n"
        '    _os.environ.get("PEN_E2E_ROOT") or GVF_REPO / "results/cardiac4_penetrance_e2e_20261220"\n'
        ")\n",
    ),
    (
        "def match_gold_to_stage(gold_df: pd.DataFrame, stage_df: pd.DataFrame) -> pd.DataFrame:\n"
        '    """Deterministic crosswalk mapping every count-bearing Gold row to stage_s rows.\n',
        '''def _vf_id_set(rec: dict[str, Any]) -> frozenset[int]:
    """Every warehouse allele of one handoff row (handoffs before 2026-12-20 list one)."""
    raw = rec.get("vf_variant_ids")
    if raw is None or pd.isna(raw) or not str(raw).strip():
        raw = rec.get("vf_vid_int")
    if raw is None or pd.isna(raw):
        return frozenset()
    return frozenset(int(float(x)) for x in str(raw).split(";") if x.strip())


def _cdna_match_contradicts_labels(gold: dict[str, Any], stage: dict[str, Any]) -> bool:
    """True when two missense labels at different residues resolve to different alleles.

    Their cDNA strings can still be equal. SCN5A papers number past residue 1077
    on either isoform, three bases apart, so one string can sit on two rows whose
    labels resolve to neighbouring alleles: the reader's E1780G row carried
    c.5339A>G, the string the warehouse holds for the allele of reference E1781G.
    The label has already decided the allele on each side, and the reader row is
    the reference's E1780G.
    """
    m_gold = P1_MISSENSE_RE.match(str(gold["canon_upper"]))
    m_stage = P1_MISSENSE_RE.match(str(stage["canon_upper"]))
    if not (m_gold and m_stage) or m_gold.group(2) == m_stage.group(2):
        return False
    ids_gold, ids_stage = _vf_id_set(gold), _vf_id_set(stage)
    return bool(ids_gold and ids_stage and ids_gold.isdisjoint(ids_stage))


def match_gold_to_stage(
    gold_df: pd.DataFrame, stage_df: pd.DataFrame, consistent_alleles: bool = False
) -> pd.DataFrame:
    """Deterministic crosswalk mapping every count-bearing Gold row to stage_s rows.

    ``consistent_alleles`` (set when the handoff resolved alleles from the
    protein label) refuses a cDNA-string match that contradicts the labels, and
    gives a Gold literature variant with no stage literature row the gnomAD
    count of the variant itself. Without it a missed variant took the count of
    one allele from the stage's gnomAD-only pool, while the Gold side summed
    every allele of the label.
''',
    ),
    (
        """            elif nc and nc in lit_by_c:
                matched_rec = lit_by_c[nc]
""",
        """            elif (
                nc
                and nc in lit_by_c
                and not (consistent_alleles and _cdna_match_contradicts_labels(g, lit_by_c[nc]))
            ):
                matched_rec = lit_by_c[nc]
""",
    ),
    (
        """                    "G_stage": 0.0,
                    "N_stage": 0.0,
                }
            )
    return pd.DataFrame(rows)
""",
        """                    "G_stage": 0.0,
                    "N_stage": 0.0,
                }
            )
        if consistent_alleles and not is_gno and not matched_in_lit:
            # No literature row in this stage. The population count belongs to
            # the variant, not to the extraction: every allele of the label.
            g_own = float(g["gnomad_carriers_num"])
            rows[-1].update(
                {
                    "A_stage": 0.0,
                    "A_lit_stage": 0.0,
                    "U_lit_stage": 0.0,
                    "G_stage": g_own,
                    "U_stage": g_own,
                    "N_stage": g_own,
                }
            )
    return pd.DataFrame(rows)
""",
    ),
    (
        '    manifest = json.load(HANDOFF_MANIFEST.open())\n    stages = manifest["stages"]\n\n'
        '    print("=== Step 1: Building FIXED',
        '    manifest = json.load(HANDOFF_MANIFEST.open())\n    stages = manifest["stages"]\n'
        '    allele_resolver = manifest.get("allele_resolver", "original")\n'
        '    consistent_alleles = allele_resolver != "original"\n'
        '    print(f"Handoff allele resolver: {allele_resolver}", flush=True)\n\n'
        '    print("=== Step 1: Building FIXED',
    ),
    (
        "            cw = match_gold_to_stage(gold_df, stage_df)\n",
        "            cw = match_gold_to_stage(gold_df, stage_df, consistent_alleles=consistent_alleles)\n",
    ),
]

STAGE_C_EDITS = [
    (
        'HANDOFF_MANIFEST = GVF_REPO / "results/cardiac4_penetrance_handoff_20261220/MANIFEST.json"\n',
        "HANDOFF_MANIFEST = (\n"
        "    Path(\n"
        '        os.environ.get("PEN_HANDOFF_ROOT")\n'
        '        or GVF_REPO / "results/cardiac4_penetrance_handoff_20261220"\n'
        "    )\n"
        '    / "MANIFEST.json"\n'
        ")\n",
    ),
    (
        'OUT_ROOT = GVF_REPO / "results/cardiac4_penetrance_e2e_20261220"\n',
        "OUT_ROOT = Path(\n"
        '    os.environ.get("PEN_E2E_ROOT") or GVF_REPO / "results/cardiac4_penetrance_e2e_20261220"\n'
        ")\n",
    ),
    (
        '    "stage_05_sol62_hybrid_final": "s05",\n',
        '    "stage_05_sol62_hybrid_final": "s05",\n'
        '    "stage_06_sol62_replay_as_run": "s06",\n'
        '    "stage_07_sol62_case_table_projection": "s07",\n'
        '    "stage_08_sol62_all_changes": "s08",\n'
        '    "stage_09_sol62_three_rereads": "s09",\n',
    ),
    (
        '    common_all = wide_df[wide_df["is_common_af05"]].copy()\n',
        '    _spot_cols = [f"{c}_{k}" for c in ("A", "final_pen") for k in ("s03", "s04", "s05")]\n'
        "    _have_spot = all(c in wide_df.columns for c in _spot_cols)\n"
        '    common_all = wide_df[wide_df["is_common_af05"]].copy() if _have_spot else None\n'
        '    summary_out["common_polymorphism_spotlight"] = []\n'
        "    if _have_spot:\n"
        "        _write_spotlight(common_all, summary_out)\n\n"
        "    tidy_df = pd.DataFrame(tidy_rows)\n"
        '    tidy_df.to_csv(OUT_ROOT / "e2e_stage_comparison_table.csv", index=False)\n'
        '    (OUT_ROOT / "e2e_penetrance_summary.json").write_text(json.dumps(summary_out, indent=2) + "\\n")\n'
        "    _print_summary(stages, summary_out, t_start)\n\n\n"
        "def _write_spotlight(common_all, summary_out) -> None:\n",
    ),
    (
        "    tidy_df = pd.DataFrame(tidy_rows)\n"
        '    tidy_df.to_csv(OUT_ROOT / "e2e_stage_comparison_table.csv", index=False)\n'
        '    (OUT_ROOT / "e2e_penetrance_summary.json").write_text(json.dumps(summary_out, indent=2) + "\\n")\n\n'
        "    # Print clean executive summary",
        "\n\ndef _print_summary(stages, summary_out, t_start) -> None:\n"
        "    # Print clean executive summary",
    ),
]


def main() -> int:
    originals, handoff_dir, e2e_dir = (Path(a) for a in sys.argv[1:4])
    jobs = (
        ("build_penetrance_handoff.py", HANDOFF_EDITS, handoff_dir),
        ("run_stage_b_penetrance_density.py", STAGE_B_EDITS, e2e_dir),
        ("run_stage_c_bayesian_penetrance.py", STAGE_C_EDITS, e2e_dir),
    )
    for name, edits, out_dir in jobs:
        raw = (originals / name).read_bytes()
        digest = hashlib.sha256(raw).hexdigest()
        if not digest.startswith(ORIGINAL_SHA256[name]):
            raise SystemExit(f"{name}: not the original ({digest[:16]})")
        text = patch(raw.decode("utf-8"), edits, name)
        compile(text, name, "exec")
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / name).write_text(text, encoding="utf-8")
        print(f"wrote {out_dir / name} ({len(edits)} edits)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
