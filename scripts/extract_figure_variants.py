#!/usr/bin/env python3
"""CLI: extract gene variants from figure images using a vision LLM.

Walks ``{pmc_fulltext_dir}/{pmid}_figures/`` for each requested PMID, asks a
multimodal model to read every image for variants of the given gene, and
writes one JSON report per PMID. Optionally appends the discovered variants
to a SQLite DB so they show up in recall comparisons.

Typical use::

    # Read figures for one PMID, just print JSON
    python scripts/extract_figure_variants.py \\
        --gene KCNH2 --pmid 24667783 \\
        --pmc-dir corpus/KCNH2 \\
        --out /tmp/figure_reads

    # Process the top blockers and inject into the recall DB
    python scripts/extract_figure_variants.py \\
        --gene KCNH2 \\
        --pmid 29650123 --pmid 24667783 --pmid 19038855 \\
        --pmc-dir corpus/KCNH2 \\
        --out recall_metrics/figure_reads_$(date +%Y%m%d) \\
        --db validation_runs/canonical_baseline/KCNH2.db

With ``--pedigrees`` (passed by ``run_all_layers.py`` when ``EXTRACT_PEDIGREES``
is on), an image whose caption names a pedigree, kindred, family tree or
segregation is read by the pedigree roster reader instead of the variant
reader. Its roster (every person, their genotype evidence, their legend-defined
status) is saved under ``pedigree_lane`` in the per-PMID report, and the
genotype-positive counts of each family are stored, under the ``pedigree`` key
of ``variant_papers.additional_notes``, only on a variant that the caption or
the pedigree names, with no other variant beside it, and that the paper's text
or tables already carry. A pedigree never creates a variant.
``pipeline.count_repair`` adopts and audits those counts at gvf-run Step 3.45.

An empty workload (no PMID with figure images on disk) is a successful pass that
reads nothing. With ``--pedigrees``, a paper with no pedigree-captioned image
leaves only the roster reader idle: the variant reader still reads its figures.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import logging
import os
import re
import sqlite3
import sys
from pathlib import Path
from typing import Iterable, List, Optional, Tuple

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT))

from harvesting.figure_variant_reader import (  # noqa: E402
    PEDIGREE_CAPTION_KEYWORDS,
    FigureReadResult,
    PMIDFigureReport,
    find_pmid_figures,
    load_figure_captions,
    read_figures_for_pmid,
    read_images,
)
from pipeline.count_recovery import VariantGap  # noqa: E402
from pipeline.count_repair import (  # noqa: E402
    PEDIGREE_NOTE_KEY,
    PEDIGREE_ROSTER_VERSION,
    scan_names_only_target,
)
from pipeline.pedigree_extractor import (  # noqa: E402
    PedigreeExtractor,
    combine_family_counts,
)
from utils.source_layers import (  # noqa: E402
    combine_source_layers,
    normalize_source_layer,
    source_layer_tokens,
)
from utils.paper_scope import (  # noqa: E402
    db_paper_scope_exclusions,
    paper_scope_exclusion_reason,
    purge_excluded_paper_evidence,
)
from utils.redact import redact_sensitive_text  # noqa: E402
from utils.variant_normalizer import VariantNormalizer, variants_match  # noqa: E402


logger = logging.getLogger("extract_figure_variants")

# Exit code when all papers were processed and summary.json was written, but
# at least one figure or pedigree image read failed, truncated, or returned
# unusable output. Matches run_all_layers.EXIT_LAYER_FAILURES (3).
EXIT_IMAGE_READ_FAILURES = 3


# ---------------------------------------------------------------------------
# Figure-variant precision gate
#
# Vision/figure reads are noisy: the model sees pedigree legends, comparator
# genes, axis labels, and OCR artifacts, and the reader returns *no* confidence
# score. Without a gate, anything with a non-empty cdna/protein string is
# written RAW into the DB, and because figures run on every normal ``gvf-run``
# (via the recovery layer) this contaminates every new DB with potential false
# variants.
#
# ``GVF_FIGURE_VARIANT_GATE`` controls how aggressively figure variants are
# filtered before insertion. It is read fresh on every ingest call so tests and
# callers can flip it per-run:
#
#   off         - today's raw behavior: accept any variant with a non-empty
#                 cdna OR protein string. No validation. Use to reproduce the
#                 pre-gate baseline.
#   validate    - (DEFAULT) cheap sanity gate. Reject variants that (a) carry no
#                 well-formed cdna or protein notation, (b) sit at a protein
#                 position outside the gene's known length, or (c) are known
#                 non-target / oncology hotspot artifacts. Pure-text, no network.
#   corroborate - validate + a documented hook for future text-corroboration
#                 (require the variant to also appear in the assembled full
#                 text). NOT YET IMPLEMENTED: currently behaves exactly like
#                 ``validate``. See ``_figure_variant_passes_gate``.
#
# Unknown / empty values fall back to ``validate`` (the safe default).
# ---------------------------------------------------------------------------
FIGURE_VARIANT_GATE_ENV = "GVF_FIGURE_VARIANT_GATE"
_FIGURE_GATE_MODES = {"off", "validate", "corroborate"}
_FIGURE_GATE_DEFAULT = "validate"


def _figure_variant_gate_mode() -> str:
    """Return the active gate mode, defaulting to ``validate``.

    Read live (not cached) so a single process can score multiple runs under
    different policies. Unknown values warn once and fall back to the default.
    """
    raw = (os.environ.get(FIGURE_VARIANT_GATE_ENV) or "").strip().lower()
    if not raw:
        return _FIGURE_GATE_DEFAULT
    if raw not in _FIGURE_GATE_MODES:
        logger.warning(
            "Unknown %s=%r; falling back to %r (valid: %s)",
            FIGURE_VARIANT_GATE_ENV,
            raw,
            _FIGURE_GATE_DEFAULT,
            ", ".join(sorted(_FIGURE_GATE_MODES)),
        )
        return _FIGURE_GATE_DEFAULT
    return raw


def _figure_variant_passes_gate(
    gene: str,
    cdna: str | None,
    protein: str | None,
    mode: str | None = None,
) -> Tuple[bool, str]:
    """Decide whether a single figure-reader variant may enter the DB.

    Returns ``(passed, reason)``. ``reason`` is a short, stable token used for
    the dropped-variant breakdown log; on pass it is ``"ok"`` (or ``"gate_off"``
    when the gate is disabled).

    Reuses the canonical validators in ``utils.variant_normalizer``:
      * ``normalize_cdna`` / ``normalize_to_single_letter`` -> well-formedness.
      * ``is_non_target_variant`` -> hotspot + out-of-range rejection.
      * ``validate_position`` (via ``PROTEIN_LENGTHS``) -> protein-position
        bounds. No-ops for genes of unknown length (cold-start genes), so the
        gate never over-rejects an unfamiliar gene.
    """
    if mode is None:
        mode = _figure_variant_gate_mode()

    # ``off`` reproduces the historical behavior exactly: a non-empty cdna OR
    # protein string is enough. The empty-check itself lives in the caller, so
    # by the time we are here at least one of the two is non-empty.
    if mode == "off":
        return True, "gate_off"

    normalizer = VariantNormalizer(gene)

    # 1) Well-formed notation. A non-empty string is not enough; it must parse
    #    as a c.-style cdna OR a protein substitution/indel/frameshift/stop.
    cdna_ok = bool(cdna) and normalizer.normalize_cdna(cdna) is not None
    protein_ok = bool(protein) and (
        normalizer.normalize_to_single_letter(protein) is not None
        or normalizer.normalize_protein(protein) is not None
    )
    if not (cdna_ok or protein_ok):
        return False, "malformed_notation"

    # 2) Non-target / out-of-range protein artifacts. ``is_non_target_variant``
    #    folds in both the oncology-hotspot list and the position>length check.
    if protein:
        is_non_target, _reason = normalizer.is_non_target_variant(protein)
        if is_non_target:
            return False, "non_target"

        # 3) Explicit protein-position bound (belt-and-suspenders; also catches
        #    in-range hotspots' siblings that parse but fall outside length).
        pos = normalizer.extract_position(protein)
        if pos is not None and not normalizer.validate_position(pos):
            return False, "position_out_of_range"

    if mode == "corroborate":
        # TODO(corroborate): require the variant to also appear in the assembled
        # full text for this PMID before accepting. Extension point: thread the
        # PMID's text here and confirm presence of the normalized cdna/protein
        # form. Until that lands, ``corroborate`` == ``validate`` (the checks
        # above), so enabling it is safe but not yet stricter.
        return True, "ok"

    return True, "ok"


def _discover_pmids_with_figures(pmc_dir: Path) -> List[str]:
    """Find PMIDs with images in a flat run cache or nested corpus."""
    from harvesting.figure_variant_reader import is_image_path  # noqa: E402

    pmids: List[str] = []
    if not pmc_dir.is_dir():
        return pmids
    fig_dirs = list(pmc_dir.glob("*_figures"))
    fig_dirs.extend(pmc_dir.glob("*/*_figures"))
    for fig_dir in sorted(fig_dirs):
        if not fig_dir.is_dir():
            continue
        if any(is_image_path(p) for p in fig_dir.iterdir() if p.is_file()):
            pmid = fig_dir.name.replace("_figures", "")
            if pmid.isdigit():
                pmids.append(pmid)
    return pmids


def _load_pmid_list(args: argparse.Namespace, pmc_dir: Path) -> List[str]:
    """PMIDs to read, from every source the caller named.

    Naming no source at all is a usage error. A named source that yields no
    PMID -- typically ``--auto-pmids`` over a harvest with no figure images --
    is an empty workload, which the caller treats as a successful pass.
    """
    if not (args.pmid or args.pmid_file or args.missing_csv or args.auto_pmids):
        sys.exit(
            "No PMIDs provided. Use --pmid, --pmid-file, --missing-csv, "
            "or --auto-pmids to walk the pmc-dir for any PMID with figures."
        )
    pmids: List[str] = list(args.pmid or [])
    if args.pmid_file:
        for line in Path(args.pmid_file).read_text().splitlines():
            line = line.strip()
            if line and not line.startswith("#"):
                pmids.append(line.split()[0])
    if args.missing_csv:
        import csv

        with Path(args.missing_csv).open() as f:
            seen = set()
            for row in csv.DictReader(f):
                pid = (row.get("pmid") or "").strip()
                if pid and pid not in seen:
                    seen.add(pid)
                    pmids.append(pid)
    if args.auto_pmids:
        pmids.extend(_discover_pmids_with_figures(pmc_dir))
    seen = set()
    out: List[str] = []
    for p in pmids:
        if p not in seen:
            seen.add(p)
            out.append(p)
    return out


def _ensure_paper(con: sqlite3.Connection, pmid: str, gene: str) -> None:
    if con.execute("SELECT 1 FROM papers WHERE pmid=?", (pmid,)).fetchone():
        return
    con.execute(
        "INSERT OR IGNORE INTO papers (pmid, gene_symbol, extraction_summary) "
        "VALUES (?, ?, 'figure-reader stub')",
        (pmid, gene),
    )


def _variant_is_private_to(con: sqlite3.Connection, variant_id: int, pmid: str) -> bool:
    """Whether no paper other than *pmid* already asserts this variant identity."""
    row = con.execute(
        "SELECT 1 FROM variant_papers WHERE variant_id=? AND pmid<>? LIMIT 1",
        (variant_id, pmid),
    ).fetchone()
    return row is None


def _ensure_variant(
    con: sqlite3.Connection, gene: str, cdna: str | None, protein: str | None, pmid: str
) -> int:
    row = con.execute(
        """SELECT variant_id FROM variants
           WHERE gene_symbol=? AND cdna_notation IS ?
             AND protein_notation IS ? AND genomic_position IS NULL""",
        (gene, cdna, protein),
    ).fetchone()
    if row:
        return row[0]

    # Figure readers frequently recover the notation that the text path omitted
    # (for example cDNA + protein after a protein-only extraction). Reuse a
    # single compatible identity and fill its missing notation instead of
    # minting a second variant solely because one side was NULL.
    compatible = []
    for candidate in con.execute(
        """SELECT variant_id, cdna_notation, protein_notation FROM variants
           WHERE gene_symbol=? AND genomic_position IS NULL
             AND ((? IS NOT NULL AND cdna_notation=?)
                  OR (? IS NOT NULL AND protein_notation=?))""",
        (gene, cdna, cdna, protein, protein),
    ):
        candidate_id, stored_cdna, stored_protein = candidate
        cdna_matches = cdna is not None and stored_cdna == cdna
        protein_matches = protein is not None and stored_protein == protein
        other_compatible = (
            stored_cdna is None or cdna is None or stored_cdna == cdna
        ) and (stored_protein is None or protein is None or stored_protein == protein)
        if (cdna_matches or protein_matches) and other_compatible:
            compatible.append((candidate_id, stored_cdna, stored_protein))
    if len(compatible) == 1:
        candidate_id, stored_cdna, stored_protein = compatible[0]
        # `variants` rows are shared across papers, so filling a blank notation
        # rewrites the identity every other linked paper asserts — on the word of
        # one vision read, in the layer with the weakest identity precision. Reuse
        # the row either way (that is the point: do not mint a duplicate), but
        # only rewrite it when this paper is the sole claimant.
        fills_a_blank = (stored_cdna is None and cdna is not None) or (
            stored_protein is None and protein is not None
        )
        if fills_a_blank and _variant_is_private_to(con, int(candidate_id), pmid):
            con.execute(
                "UPDATE variants SET cdna_notation=?, protein_notation=? "
                "WHERE variant_id=?",
                (stored_cdna or cdna, stored_protein or protein, candidate_id),
            )
        return int(candidate_id)

    cur = con.execute(
        "INSERT INTO variants (gene_symbol, cdna_notation, protein_notation) VALUES (?, ?, ?)",
        (gene, cdna, protein),
    )
    return int(cur.lastrowid)


def _ensure_source_layer_column(con: sqlite3.Connection) -> None:
    columns = {row[1] for row in con.execute("PRAGMA table_info(variant_papers)")}
    if "source_layer" not in columns:
        con.execute("ALTER TABLE variant_papers ADD COLUMN source_layer TEXT")
    if "observed_source_layers" not in columns:
        con.execute("ALTER TABLE variant_papers ADD COLUMN observed_source_layers TEXT")
    if "count_provenance" not in columns:
        con.execute("ALTER TABLE variant_papers ADD COLUMN count_provenance TEXT")


def _json_object(raw: str | None) -> dict:
    if not raw:
        return {}
    try:
        parsed = json.loads(raw)
    except (TypeError, ValueError):
        return {"prior_notes": raw}
    return parsed if isinstance(parsed, dict) else {"prior_notes": raw}


def _figure_note(existing: str | None, candidate: dict, source_tag: str) -> str:
    note = _json_object(existing)
    note["source"] = "figure"
    note["source_location"] = source_tag
    for key in ("carriers", "affected", "unaffected"):
        if candidate.get(key) is not None and note.get(key) is None:
            note[key] = candidate[key]
    if candidate.get("context") is not None:
        note["context"] = candidate["context"]
    return json.dumps(note, sort_keys=True)


def _figure_count_provenance(
    existing: str | None,
    candidate: dict,
    source_tag: str,
    adoptable_fields: set[str],
) -> str | None:
    provenance = _json_object(existing)
    roles = {
        "carriers": "per_variant_carriers",
        "affected": "per_variant_affected",
        "unaffected": "per_variant_unaffected",
    }
    wrote = False
    for field, role in roles.items():
        value = candidate.get(field)
        if (
            field not in adoptable_fields
            or not isinstance(value, int)
            or isinstance(value, bool)
            or value < 0
        ):
            continue
        wrote = True
        provenance.setdefault(f"{field}_column_label", source_tag)
        provenance.setdefault(f"{field}_count_type", role)
        provenance.setdefault(f"{field}_source", "figure")
        provenance.setdefault(
            f"{field}_figure",
            {
                "context": candidate.get("context"),
                "source_location": source_tag,
            },
        )
    return json.dumps(provenance, sort_keys=True) if wrote or provenance else None


def _adoptable_figure_fields(
    con: sqlite3.Connection, variant_id: int, pmid: str
) -> set[str]:
    """Return fields a later count-repair pass can safely fill from this figure."""
    try:
        rows = con.execute(
            """SELECT total_carriers_observed, affected_count, unaffected_count
               FROM penetrance_data WHERE variant_id=? AND pmid=?""",
            (variant_id, pmid),
        ).fetchall()
    except sqlite3.OperationalError:
        # Minimal/legacy databases may not have materialized the count table yet.
        rows = []
    if len(rows) > 1:
        # Count repair also fails closed for multiple cohort parents. Do not
        # attach generic provenance that could be mistaken for either cohort.
        return set()
    stored = rows[0] if rows else (None, None, None)
    return {
        field
        for field, value in zip(
            ("carriers", "affected", "unaffected"), stored, strict=True
        )
        if value is None
    }


def _with_figure_layers(
    existing_primary: str | None, existing_observed: str | None
) -> tuple[str, str]:
    """Preserve the originating layer and record figure corroboration."""

    primary = normalize_source_layer(existing_primary) or "figure"
    observed = combine_source_layers(
        primary,
        existing_observed,
        existing_primary,
        "figure",
    )
    return primary, observed or primary


def ingest_report(
    report: PMIDFigureReport, db_path: Path, source_tag: str = "figure-reader"
) -> int:
    """Write extracted variants to *db_path* and return links written or enriched."""
    if not report.distinct_variants:
        return 0
    return ingest_cached_variants(
        pmid=report.pmid,
        gene=report.gene,
        distinct=report.distinct_variants,
        db_path=db_path,
        source_tag=source_tag,
    )


def ingest_cached_variants(
    pmid: str,
    gene: str,
    distinct: list,
    db_path: Path,
    source_tag: str = "figure-reader (cached)",
) -> int:
    """Write or enrich a pre-deduped variant list in *db_path*.

    Each candidate passes through ``_figure_variant_passes_gate`` (controlled by
    ``GVF_FIGURE_VARIANT_GATE``, default ``validate``) *before* it is written.
    Dropped variants are counted by reason and logged — never silently
    truncated. With ``GVF_FIGURE_VARIANT_GATE=off`` the gate is a no-op and the
    historical raw behavior is reproduced.
    """
    if not distinct:
        return 0
    gate_mode = _figure_variant_gate_mode()
    con = sqlite3.connect(str(db_path))
    try:
        reason = paper_scope_exclusion_reason(con, pmid)
        if reason:
            purged = purge_excluded_paper_evidence(con)
            con.commit()
            logger.warning(
                "PMID %s: skipped figure ingestion (%s); purged %d prior link(s)",
                pmid,
                reason,
                purged,
            )
            return 0
        _ensure_source_layer_column(con)
        _ensure_paper(con, pmid, gene)
        added = 0
        dropped: dict[str, int] = {}
        for v in distinct:
            cdna = (v.get("cdna") or "").strip() or None
            protein = (v.get("protein") or "").strip() or None
            if not (cdna or protein):
                dropped["empty_notation"] = dropped.get("empty_notation", 0) + 1
                continue
            passed, reason = _figure_variant_passes_gate(
                gene, cdna, protein, mode=gate_mode
            )
            if not passed:
                dropped[reason] = dropped.get(reason, 0) + 1
                logger.debug(
                    "PMID %s: gate(%s) dropped figure variant cdna=%r protein=%r (%s)",
                    pmid,
                    gate_mode,
                    cdna,
                    protein,
                    reason,
                )
                continue
            vid = _ensure_variant(con, gene, cdna, protein, pmid)
            existing = con.execute(
                """SELECT additional_notes, source_layer, count_provenance,
                          observed_source_layers
                   FROM variant_papers WHERE variant_id=? AND pmid=?""",
                (vid, pmid),
            ).fetchone()
            note = _figure_note(existing[0] if existing else None, v, source_tag)
            provenance = _figure_count_provenance(
                existing[2] if existing else None,
                v,
                source_tag,
                _adoptable_figure_fields(con, vid, pmid),
            )
            if existing:
                primary_layer, observed_layers = _with_figure_layers(
                    existing[1], existing[3]
                )
                con.execute(
                    """UPDATE variant_papers
                       SET additional_notes=?, source_layer=?, count_provenance=?,
                           observed_source_layers=?
                       WHERE variant_id=? AND pmid=?""",
                    (
                        note,
                        primary_layer,
                        provenance,
                        observed_layers,
                        vid,
                        pmid,
                    ),
                )
                added += 1
                continue
            con.execute(
                """INSERT INTO variant_papers
                   (variant_id, pmid, source_location, additional_notes, key_quotes,
                    count_provenance, source_layer, observed_source_layers)
                   VALUES (?, ?, ?, ?, ?, ?, 'figure', 'figure')""",
                (vid, pmid, source_tag, note, "[]", provenance),
            )
            added += 1
        con.commit()
        if dropped:
            total_dropped = sum(dropped.values())
            breakdown = ", ".join(
                f"{reason}={count}" for reason, count in sorted(dropped.items())
            )
            logger.info(
                "PMID %s: figure gate(%s) accepted %d, dropped %d (%s)",
                pmid,
                gate_mode,
                added,
                total_dropped,
                breakdown,
            )
        return added
    finally:
        con.close()


# ---------------------------------------------------------------------------
# Pedigree lane (--pedigrees)
# ---------------------------------------------------------------------------

#: Caption keywords that send an image to the pedigree roster reader instead of
#: the variant reader: the caption-triage pedigree lexicon without "proband" and
#: " generation", which also caption ECGs, chromatograms and next-generation
#: sequencing panels whose identity reads the variant reader would then lose.
PEDIGREE_ROUTE_KEYWORDS = tuple(
    keyword
    for keyword in PEDIGREE_CAPTION_KEYWORDS
    if keyword.strip() not in {"proband", "generation"}
)
#: Layers meaning the paper's own text or tables name the variant. A pedigree
#: may attach counts only to such a variant; it never creates one.
TEXT_OR_TABLE_LAYERS = frozenset({"llm_text", "llm_table", "regex_text", "regex_table"})
_FAMILY_PREFIX_RE = re.compile(r"^(?:family|fam|kindred|pedigree)")


def pedigree_route_keyword(caption: Optional[str]) -> Optional[str]:
    """The pedigree keyword a caption names, or None to use the variant reader."""
    low = (caption or "").lower()
    for keyword in PEDIGREE_ROUTE_KEYWORDS:
        if keyword in low:
            return keyword.strip()
    return None


def read_pedigree_images(
    pmid: str,
    gene: str,
    routed: List[Tuple[Path, str]],
    captions: dict,
    model: Optional[str] = None,
) -> List[dict]:
    """Read each pedigree-captioned image once; return one record per image.

    A byte-identical copy of an image already read for this paper is recorded
    as a duplicate and not read again. A failed read leaves its digest
    unclaimed, so a copy still gets a second chance. No image, no model call.
    """
    records: List[dict] = []
    extractor: Optional[PedigreeExtractor] = None
    read_digests: dict = {}
    for image, keyword in routed:
        caption = captions.get(image.name.lower())
        record = {
            "image": image.name,
            "image_path": str(image),
            "route_keyword": keyword,
            "caption": caption,
            "sha256": None,
            "duplicate_of": None,
            "error": None,
            "legend": None,
            "families": [],
        }
        records.append(record)
        try:
            digest = hashlib.sha256(image.read_bytes()).hexdigest()
        except OSError as exc:
            record["error"] = f"read_image: {exc}"
            continue
        record["sha256"] = digest
        if digest in read_digests:
            record["duplicate_of"] = read_digests[digest]
            continue
        if extractor is None:
            extractor = PedigreeExtractor(model=model, gene=gene, pmid=pmid)
        read = extractor.extract_pedigree(image, caption=caption)
        if read is None:
            status = redact_sensitive_text(
                extractor.last_failure or "pedigree read failed"
            )
            detail = redact_sensitive_text(
                getattr(extractor, "last_failure_detail", None)
            )
            record["error"] = (
                f"{status}: {detail}" if detail and detail != status else status
            )
            continue
        read_digests[digest] = image.name
        record["legend"] = read["legend"]
        record["families"] = read["families"]
    return records


def _scanned_variants(text: Optional[str], gene: str) -> list:
    """The variants a caption or a family's printed labels name.

    Only a scan that completed counts: one that failed or ran out of time
    cannot show which variants the text names, so it names none.
    """
    if not text:
        return []
    from utils.variant_scanner import scan_document_for_variants

    try:
        scan = scan_document_for_variants(text, gene, source="figure_caption")
    except Exception as exc:  # noqa: BLE001 - unreadable text names nothing
        logger.debug("figure variant-label scan failed: %s", exc)
        return []
    return list(scan.variants) if scan.status == "complete" else []


def _variant_tokens(variants: list) -> List[str]:
    """Scanned variant notations, as written and as normalized."""
    tokens: List[str] = []
    for variant in variants:
        for token in (variant.raw_text, variant.normalized):
            if token and token not in tokens:
                tokens.append(token)
    return tokens


def _notation_matches(label: str, notation: str, gene: str) -> bool:
    for form in dict.fromkeys((label, label.replace("(", "").replace(")", ""))):
        try:
            if variants_match(form, notation, gene):
                return True
        except Exception:  # noqa: BLE001 - an unparseable label binds nothing
            continue
    return False


def _text_or_table_variants(con: sqlite3.Connection, pmid: str) -> List[dict]:
    """Variants the paper's own text or tables carry, with their notations.

    A row with no explicit origin layer is skipped: its layer is inferred from
    its notes, and writing a figure roster into them could change that.
    """
    candidates = []
    for variant_id, primary, observed, protein, cdna in con.execute(
        """SELECT vp.variant_id, vp.source_layer, vp.observed_source_layers,
                  v.protein_notation, v.cdna_notation
           FROM variant_papers vp JOIN variants v ON v.variant_id = vp.variant_id
           WHERE vp.pmid = ?""",
        (pmid,),
    ):
        if normalize_source_layer(primary) is None:
            continue
        if not source_layer_tokens(primary, observed) & TEXT_OR_TABLE_LAYERS:
            continue
        notations = [n for n in (protein, cdna) if n]
        if notations:
            candidates.append({"variant_id": int(variant_id), "notations": notations})
    return candidates


def _bind_variant(
    printed: List[str],
    scanned: list,
    text: str,
    candidates: List[dict],
    gene: str,
) -> Tuple[Optional[int], str]:
    """``(variant_id, outcome)``: the one existing variant a family is named by.

    ``printed`` are the family's own printed variant labels (empty when the
    caption names it), ``scanned`` the variants a complete scan of the naming
    ``text`` found. The names must match exactly one variant from the paper's
    text or tables, and every variant named must denote that one
    (``count_repair.scan_names_only_target``): a caption or label that also
    names another variant leaves the family unbound whether or not the paper's
    text carries it, and so does a printed label that names nothing readable.
    """
    labels = list(dict.fromkeys([*printed, *_variant_tokens(scanned)]))
    if not labels:
        return None, "no_variant_named"
    matched = {
        candidate["variant_id"]: candidate["notations"]
        for candidate in candidates
        if any(
            _notation_matches(label, notation, gene)
            for label in labels
            for notation in candidate["notations"]
        )
    }
    if not matched:
        return None, "variant_not_in_text_or_tables"
    if len(matched) > 1:
        return None, "ambiguous_variant"
    (variant_id, notations), *_ = matched.items()
    target = VariantGap(variant_id, " ".join(notations), [], parts=tuple(notations))
    if not scan_names_only_target(scanned, target, gene, text):
        return None, "another_variant_named"
    for label in printed:
        if not any(
            _notation_matches(label, notation, gene) for notation in notations
        ) and not any(
            variant.raw_text and variant.raw_text in label for variant in scanned
        ):
            return None, "another_variant_named"
    return variant_id, "bound"


def _family_key(variant_id: int, family: dict) -> tuple:
    """Identity of one family: its printed label, else its panel and roster."""
    label = re.sub(r"[^a-z0-9]", "", (family.get("family_label") or "").casefold())
    label = _FAMILY_PREFIX_RE.sub("", label)
    if label:
        return (variant_id, "label", label)
    roster = tuple(
        sorted(
            (str(p.get("id")), bool(p.get("carrier")), str(p.get("status")))
            for p in family.get("individuals") or []
        )
    )
    return (variant_id, "roster", family.get("panel"), roster)


def _family_roster(
    record: dict, family: dict, labels: List[str], named_by: str
) -> dict:
    legend = record.get("legend") or {}
    return {
        "image": record["image"],
        "sha256": record.get("sha256"),
        "panel": family.get("panel"),
        "family_label": family.get("family_label"),
        "caption": record.get("caption"),
        "variant_labels": labels,
        "named_by": named_by,
        "legend": {
            key: legend.get(key)
            for key in ("source", "text", "captured", "uncaptured_reason")
        },
        "status_categories": list(legend.get("status_categories") or []),
        "individuals": family.get("individuals") or [],
        "counts": family.get("counts") or {},
    }


def _variant_roster(families: List[dict]) -> dict:
    """One variant's roster: its distinct families and their combined counts."""
    return {
        "version": PEDIGREE_ROSTER_VERSION,
        "context": "pedigree roster",
        "counts": combine_family_counts([family["counts"] for family in families]),
        "families": families,
    }


def bind_pedigree_families(
    records: List[dict], candidates: List[dict], gene: str
) -> Tuple[List[dict], dict]:
    """Attach each family read to one variant the paper already carries.

    A family is named by its own printed variant labels, or else by the
    variants its figure's caption names. It binds only when those names match
    exactly one variant from the paper's text or tables and name no other
    variant (``_bind_variant``). A family seen again (same printed label, or
    same panel and roster) for the same variant counts once; a read with no
    genotype-positive person counts for nothing. Returns the per-family
    outcomes and ``{variant_id: roster}`` for every variant with at least one
    genotype-positive person.
    """
    bindings: List[dict] = []
    first_seen: dict = {}
    by_variant: dict = {}
    for record in records:
        if record.get("error") or record.get("duplicate_of"):
            continue
        caption = record.get("caption") or ""
        caption_variants = _scanned_variants(caption, gene)
        for family in record.get("families") or []:
            printed = list(family.get("variant_labels") or [])
            named_by = "family_labels" if printed else "caption"
            text = "; ".join(printed) if printed else caption
            scanned = _scanned_variants(text, gene) if printed else caption_variants
            labels = list(dict.fromkeys([*printed, *_variant_tokens(scanned)]))
            variant_id, outcome = _bind_variant(
                printed, scanned, text, candidates, gene
            )
            binding = {
                "image": record["image"],
                "family_label": family.get("family_label"),
                "panel": family.get("panel"),
                "named_by": named_by,
                "variant_id": variant_id,
                "outcome": outcome,
                "carriers": (family.get("counts") or {}).get("carriers"),
            }
            bindings.append(binding)
            if variant_id is None:
                continue
            if not binding["carriers"]:
                # Nothing to count, and it must not claim the family: another
                # read of the same family may show the genotypes this one lacks.
                binding["outcome"] = "no_genotyped_carrier"
                continue
            key = _family_key(variant_id, family)
            if key in first_seen:
                binding["outcome"] = "duplicate_family"
                binding["duplicate_of"] = first_seen[key]
                continue
            first_seen[key] = record["image"]
            by_variant.setdefault(variant_id, []).append(
                _family_roster(record, family, labels, named_by)
            )
    return bindings, {
        variant_id: _variant_roster(families)
        for variant_id, families in by_variant.items()
    }


def ingest_pedigree_reads(
    pmid: str, gene: str, records: List[dict], db_path: Path
) -> Tuple[List[dict], int]:
    """Store bound pedigree rosters on existing variant links; never add a link."""
    con = sqlite3.connect(str(db_path))
    try:
        reason = paper_scope_exclusion_reason(con, pmid)
        if reason:
            logger.warning("PMID %s: skipped pedigree ingestion (%s)", pmid, reason)
            return [], 0
        _ensure_source_layer_column(con)
        bindings, rosters = bind_pedigree_families(
            records, _text_or_table_variants(con, pmid), gene
        )
        written = 0
        for variant_id, roster in sorted(rosters.items()):
            row = con.execute(
                "SELECT additional_notes FROM variant_papers "
                "WHERE variant_id=? AND pmid=?",
                (variant_id, pmid),
            ).fetchone()
            if row is None:
                continue
            note = _json_object(row[0])
            note[PEDIGREE_NOTE_KEY] = roster
            con.execute(
                "UPDATE variant_papers SET additional_notes=? "
                "WHERE variant_id=? AND pmid=?",
                (json.dumps(note, sort_keys=True), variant_id, pmid),
            )
            written += 1
        con.commit()
        return bindings, written
    finally:
        con.close()


def _read_with_pedigree_lane(
    pmid: str, args: argparse.Namespace, pmc_dir: Path, images: List[Path]
) -> Tuple[PMIDFigureReport, List[dict]]:
    """Route pedigree-captioned images to the roster reader, the rest as usual."""
    captions = load_figure_captions(pmc_dir, pmid)
    routed = [
        (image, keyword)
        for image in images
        if (keyword := pedigree_route_keyword(captions.get(image.name.lower())))
    ]
    routed_keywords = {str(image): keyword for image, keyword in routed}
    ordinary = read_images(
        [image for image in images if str(image) not in routed_keywords],
        args.gene,
        pmid=pmid,
        model=args.model,
        captions=captions,
    )
    pedigree_records = read_pedigree_images(
        pmid, args.gene, routed, captions, model=args.model
    )
    if routed:
        logger.info(
            "PMID %s: %d pedigree-captioned image(s) read by the roster reader",
            pmid,
            len(routed),
        )
    by_path = {result.image_path: result for result in ordinary.per_figure}
    report = PMIDFigureReport(pmid=pmid, gene=args.gene)
    for image in images:
        keyword = routed_keywords.get(str(image))
        report.per_figure.append(
            FigureReadResult(image_path=str(image), skipped=f"pedigree_lane:{keyword}")
            if keyword
            else by_path[str(image)]
        )
    return report, pedigree_records


def _pedigree_outcome(pmid: str, args: argparse.Namespace, records: List[dict]) -> dict:
    """Ingest one paper's pedigree reads (with --db) and summarize them."""
    outcome = {
        "pedigree_images": len(records),
        "pedigree_reads": sum(
            1 for r in records if not r.get("error") and not r.get("duplicate_of")
        ),
        "pedigree_families": [],
        "pedigree_variants_written": 0,
    }
    if args.db and records:
        bindings, written = ingest_pedigree_reads(
            pmid, args.gene, records, Path(args.db)
        )
        outcome["pedigree_families"] = bindings
        outcome["pedigree_variants_written"] = written
    return outcome


def _report_read_failures(
    report_payload: dict, *, include_pedigrees: bool
) -> List[dict]:
    """Return failed/truncated/unusable image reads recorded in a per-PMID report."""
    failures: List[dict] = []
    for fig in report_payload.get("per_figure") or []:
        if not isinstance(fig, dict):
            continue
        raw_err = fig.get("error")
        if raw_err is not None:
            err = redact_sensitive_text(str(raw_err).strip()) or "unknown_error"
            failures.append(
                {
                    "image": Path(str(fig.get("image_path") or "")).name,
                    "lane": "figure",
                    "error": err,
                }
            )
    if include_pedigrees:
        lane = report_payload.get("pedigree_lane") or {}
        for rec in lane.get("images") or []:
            if not isinstance(rec, dict):
                continue
            raw_err = rec.get("error")
            if raw_err is not None:
                err = redact_sensitive_text(str(raw_err).strip()) or "unknown_error"
                failures.append(
                    {
                        "image": str(
                            rec.get("image")
                            or Path(str(rec.get("image_path") or "")).name
                        ),
                        "lane": "pedigree",
                        "error": err,
                    }
                )
    return failures


def _lane_changes_report(
    cached: dict, pmc_dir: Path, pmid: str, images: List[Path]
) -> bool:
    """Whether a report written with the pedigree lane in the other state differs.

    The lane changes only which reader sees a pedigree-captioned image. A
    report written with the lane on that routed no image, or one written with
    it off for a paper none of whose images the lane routes, holds the same
    variant reads either way, so it is reused. Any other report is re-read in
    full.
    """
    if "pedigree_lane" in cached:
        return bool((cached.get("pedigree_lane") or {}).get("images"))
    captions = load_figure_captions(pmc_dir, pmid)
    return any(
        pedigree_route_keyword(captions.get(image.name.lower())) for image in images
    )


def run(args: argparse.Namespace) -> int:
    pmc_dir = Path(args.pmc_dir).expanduser()
    pmids = _load_pmid_list(args, pmc_dir)
    out_dir = Path(args.out).expanduser()
    out_dir.mkdir(parents=True, exist_ok=True)

    summary = {
        "gene": args.gene,
        "pmc_dir": str(pmc_dir),
        "model": args.model,
        "pmids": [],
    }
    if not pmids:
        logger.info("No eligible figure images under %s; nothing to read", pmc_dir)

    total_variants = 0
    total_db_added = 0
    total_pedigree_written = 0
    cached_pmids = 0
    all_failed_reads: List[dict] = []
    excluded_pmids: dict[str, str] = {}
    if args.db:
        with sqlite3.connect(str(Path(args.db).expanduser())) as con:
            excluded_pmids = db_paper_scope_exclusions(con)
            purged = purge_excluded_paper_evidence(con)
            if purged:
                con.commit()
                logger.warning(
                    "Purged %d prior evidence link(s) from paper-scope exclusions",
                    purged,
                )
    for pmid in pmids:
        if pmid in excluded_pmids:
            logger.warning(
                "PMID %s: skipped figure model and ingestion (%s)",
                pmid,
                excluded_pmids[pmid],
            )
            summary["pmids"].append(
                {
                    "pmid": pmid,
                    "figures": 0,
                    "variants": 0,
                    "db_added": 0,
                    "cached": False,
                    "paper_scope_excluded": True,
                    "exclusion_reason": excluded_pmids[pmid],
                }
            )
            continue
        images = find_pmid_figures(pmc_dir, pmid)
        if not images:
            logger.warning("PMID %s: no figures on disk under %s", pmid, pmc_dir)
            summary["pmids"].append(
                {
                    "pmid": pmid,
                    "figures": 0,
                    "variants": 0,
                    "db_added": 0,
                    "cached": False,
                }
            )
            continue

        if args.max_images is not None:
            images = images[: args.max_images]

        report_file = out_dir / f"{pmid}.json"
        if report_file.exists() and not args.force:
            try:
                cached = json.loads(report_file.read_text())
                if ("pedigree_lane" in cached) != bool(
                    args.pedigrees
                ) and _lane_changes_report(cached, pmc_dir, pmid, images):
                    # Which images the variant reader saw depends on the lane,
                    # so a report written under the other setting is stale.
                    raise ValueError(
                        "report was written with the pedigree lane "
                        + ("on" if "pedigree_lane" in cached else "off")
                    )
                lane = cached.get("pedigree_lane") or {}
                if (
                    args.pedigrees
                    and lane.get("images")
                    and lane.get("roster_version") != PEDIGREE_ROSTER_VERSION
                ):
                    # Its rosters were counted under other carrier and status
                    # rules, and the cached people cannot be recounted.
                    raise ValueError(
                        "pedigree rosters were counted under "
                        f"{lane.get('roster_version') or 'an earlier roster version'}"
                    )
                cached_failures = _report_read_failures(
                    cached, include_pedigrees=bool(args.pedigrees)
                )
                if cached_failures:
                    raise ValueError(
                        f"cached report contains {len(cached_failures)} "
                        "failed/unusable image read(s)"
                    )
                logger.info(
                    "PMID %s: cached report at %s, skipping (use --force to re-run)",
                    pmid,
                    report_file,
                )
                cached_pmids += 1
                variants = cached.get("distinct_variants", [])
                total_variants += len(variants)
                db_added = 0
                if args.db and variants:
                    db_added = ingest_cached_variants(
                        pmid=cached.get("pmid", pmid),
                        gene=cached.get("gene", args.gene),
                        distinct=variants,
                        db_path=Path(args.db),
                    )
                    total_db_added += db_added
                entry = {
                    "pmid": pmid,
                    "figures": len(images),
                    "variants": len(variants),
                    "db_added": db_added,
                    "cached": True,
                }
                if args.pedigrees:
                    entry.update(
                        _pedigree_outcome(
                            pmid,
                            args,
                            (cached.get("pedigree_lane") or {}).get("images") or [],
                        )
                    )
                    total_pedigree_written += entry["pedigree_variants_written"]
                summary["pmids"].append(entry)
                continue
            except Exception as exc:
                logger.warning(
                    "PMID %s: cached read failed (%s); re-running", pmid, exc
                )

        logger.info("PMID %s: reading %d figure(s)", pmid, len(images))
        pedigree_records: List[dict] = []
        if args.pedigrees:
            report, pedigree_records = _read_with_pedigree_lane(
                pmid, args, pmc_dir, images
            )
        else:
            report = read_figures_for_pmid(
                pmid=pmid,
                gene=args.gene,
                pmc_fulltext_dir=pmc_dir,
                model=args.model,
                max_images=args.max_images,
            )

        report_payload = report.to_dict()
        if args.pedigrees:
            report_payload["pedigree_lane"] = {
                "images": pedigree_records,
                "roster_version": PEDIGREE_ROSTER_VERSION,
            }
        report_file.write_text(json.dumps(report_payload, indent=2))
        variants = report.distinct_variants
        total_variants += len(variants)
        db_added = 0
        if args.db and variants:
            db_added = ingest_report(report, Path(args.db))
            total_db_added += db_added
        logger.info(
            "PMID %s: %d distinct variant(s), %d link(s) written or enriched",
            pmid,
            len(variants),
            db_added,
        )
        entry = {
            "pmid": pmid,
            "figures": len(images),
            "variants": len(variants),
            "db_added": db_added,
            "cached": False,
        }
        if args.pedigrees:
            entry.update(_pedigree_outcome(pmid, args, pedigree_records))
            total_pedigree_written += entry["pedigree_variants_written"]
        pmid_failures = _report_read_failures(
            report_payload, include_pedigrees=bool(args.pedigrees)
        )
        if pmid_failures:
            entry["failed_reads"] = len(pmid_failures)
            entry["read_failures"] = pmid_failures
            for item in pmid_failures:
                all_failed_reads.append({"pmid": pmid, **item})
            logger.warning(
                "PMID %s: %d failed/unusable image read(s): %s",
                pmid,
                len(pmid_failures),
                "; ".join(
                    f"{item['image']} [{item['lane']}]: {item['error']}"
                    for item in pmid_failures
                ),
            )
        summary["pmids"].append(entry)
    summary["cached_pmids"] = cached_pmids

    summary["total_variants"] = total_variants
    summary["total_db_added"] = total_db_added
    if args.pedigrees:
        summary["total_pedigree_variants_written"] = total_pedigree_written
    if all_failed_reads:
        failed_pmids = sorted({item["pmid"] for item in all_failed_reads})
        summary["total_failed_reads"] = len(all_failed_reads)
        summary["failed_pmids"] = failed_pmids
        summary["failed_reads"] = all_failed_reads
    summary_file = out_dir / "summary.json"
    summary_file.write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))
    if all_failed_reads:
        sample = "; ".join(
            f"PMID {item['pmid']} {item['image']} [{item['lane']}]: {item['error']}"
            for item in all_failed_reads[:10]
        )
        if len(all_failed_reads) > 10:
            sample += f"; ... (+{len(all_failed_reads) - 10} more)"
        logger.error(
            "Figure extraction completed with %d failed/unusable image read(s) "
            "across %d PMID(s): %s",
            len(all_failed_reads),
            len(summary["failed_pmids"]),
            sample,
        )
        return EXIT_IMAGE_READ_FAILURES
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    p.add_argument("--gene", required=True, help="Gene symbol, e.g. KCNH2")
    p.add_argument(
        "--pmc-dir",
        required=True,
        help="Directory containing {PMID}_figures/ subdirectories",
    )
    p.add_argument(
        "--out", required=True, help="Output directory for per-PMID JSON reports"
    )
    p.add_argument(
        "--pmid",
        action="append",
        default=None,
        help="PMID to process (repeat for multiple)",
    )
    p.add_argument(
        "--pmid-file", help="File with one PMID per line ('#' comments allowed)"
    )
    p.add_argument(
        "--missing-csv",
        help="CSV with a 'pmid' column (e.g. recall missing_in_sqlite.csv)",
    )
    p.add_argument(
        "--auto-pmids",
        action="store_true",
        help="Auto-discover PMIDs by walking pmc-dir for any {PMID}_figures/ "
        "subdirectory with at least one image file. Composable with the other "
        "PMID sources.",
    )
    p.add_argument(
        "--force",
        action="store_true",
        help="Re-run the vision LLM even when a cached per-PMID report exists "
        "at {out}/{PMID}.json. Default: skip cached PMIDs.",
    )
    p.add_argument(
        "--db",
        help="Optional SQLite DB to insert extracted variants into",
    )
    p.add_argument(
        "--model",
        default=None,
        help="Vision model override (defaults to config.settings.get_vision_model)",
    )
    p.add_argument(
        "--max-images",
        type=int,
        default=None,
        help="Per-PMID image cap (default: all)",
    )
    p.add_argument(
        "--pedigrees",
        action="store_true",
        help="Read images whose caption names a pedigree, kindred, family tree "
        "or segregation with the pedigree roster reader instead of the variant "
        "reader, and store each family's genotype-positive counts on a variant "
        "the paper's text or tables already carry. run_all_layers.py passes "
        "this when EXTRACT_PEDIGREES is on.",
    )
    p.add_argument("--verbose", "-v", action="store_true")
    return p


def main() -> int:
    args = build_parser().parse_args()
    logging.basicConfig(
        level=logging.DEBUG if args.verbose else logging.INFO,
        format="%(asctime)s %(levelname)s %(name)s: %(message)s",
    )
    return run(args)


if __name__ == "__main__":
    sys.exit(main())
