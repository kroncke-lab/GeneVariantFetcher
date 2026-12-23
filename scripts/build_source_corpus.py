#!/usr/bin/env python3
"""Build / incrementally update the consolidated source corpus.

The corpus is the single deduplicated home for fetched source:

    corpus/<GENE>/<PMID>/{PMID}_FULL_CONTEXT.md   # best usable full text
                         {PMID}_CLEANED.md          # (if present)
                         {PMID}_artifacts.json      # (if present)
                         {PMID}_figures/            # richest figure set
                         {PMID}_supplements/        # richest supplement set
    corpus/INDEX.json / INDEX.csv                   # gene -> pmid -> status
    corpus/MANIFEST.sha256                          # integrity for zip/transfer

Idempotent + incremental + never-downgrade. It scans EVERY ``*_FULL_CONTEXT.md``
under the source roots (not just ``pmc_fulltext/`` dirs, so recovery/acquisition
dirs are picked up too), treats the current corpus copy as one more candidate,
and for each (gene, PMID) keeps:

* full text: prefer reusable, then usable packets. Prefer a smaller rendering
  with the missing main tables when it also preserves the original prose.
  Otherwise prefer size, retaining the current corpus file on ties.
* figures / supplements: the copy with the most files. A supplement file
  counts only when it is a supplement: a service error saved under an archive
  name, an empty archive or a login page saved as a document is a stub
  (``harvesting/supplement_integrity.py``). Stubs stay on disk and are never
  counted, so they cannot stand in for a supplement in ``n_supplement_files``
  or displace a folder that holds real ones.

A category is only rewritten when a strictly better candidate appears (e.g. a
new publisher key unlocks a body, or a supplement finally downloads), so:

* re-running with no new source is a no-op;
* changing a key + re-running only ADDS new papers and UPGRADES compromised
  categories, never touching already-complete ones.

Default is a dry-run; pass ``--apply`` to write. ``--verify`` checks corpus
integrity against MANIFEST.sha256. ``--rebuild`` wipes the corpus first.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import re
import shutil
import sys
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from harvesting.table_repair import table_state  # noqa: E402
from harvesting.supplement_integrity import (  # noqa: E402
    count_usable_supplements,
)
from pipeline.source_quality import (  # noqa: E402
    is_reusable_fulltext_source,
    is_usable_fulltext_source,
)
from utils.bootstrap import initialize_runtime  # noqa: E402
from utils.local_storage import (  # noqa: E402
    LocalStorageError,
    recorded_storage_path,
    require_external_storage,
)

DEFAULT_ROOTS = ["results", "validation_runs"]
KNOWN_GENES = {
    "KCNH2",
    "KCNQ1",
    "SCN5A",
    "RYR2",
    "KCNE1",
    "KCNE2",
    "KCNJ2",
    "CACNA1C",
    "GJA5",
    "KCNA5",
    "NPPA",
    "PITX2",
}
SUFFIX = "_FULL_CONTEXT.md"
IMG_EXT = {".png", ".jpg", ".jpeg", ".gif", ".tif", ".tiff", ".webp", ".bmp"}
INDEX_DETAIL_KEYS = (
    "fulltext",
    "fulltext_bytes",
    "source_sha256",
    "full_text_status",
    "main_tables",
    "n_figures",
    "n_supplement_files",
    "n_source_copies",
    "chosen_from",
)


def index_rel_path(path: Path, fallback: Path) -> str:
    """Repo-relative string when ``path`` is inside the repo, else ``fallback``.

    The corpus usually lives outside the repo — the ``corpus`` symlink points at
    an external volume, or ``--out`` names another disk — where
    ``relative_to(REPO)`` raises ValueError.
    """
    try:
        return str(path.relative_to(REPO))
    except ValueError:
        return str(fallback)


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def looks_like_gene_dir(name: str) -> bool:
    """Return True for path components that plausibly name a gene."""
    cand = name.upper()
    return cand in KNOWN_GENES or (
        cand == name and any(ch.isalpha() for ch in cand) and len(cand) <= 12
    )


def infer_gene(
    p: Path,
    pmid: str,
    corpus_pmid_genes: dict[str, set[str]],
    source_bases: list[Path],
    assume_gene: str | None = None,
) -> str | None:
    for base in source_bases:
        try:
            rel = p.relative_to(base)
        except ValueError:
            continue
        for part in rel.parts[:-1]:
            if looks_like_gene_dir(part):
                return part.upper()
    up = p.as_posix().upper()
    for g in KNOWN_GENES:
        if f"/{g}/" in up or f"_{g}_" in up or f"_{g}." in up:
            return g
    # The caller knows which gene this run fetched for (gvf-run's scoped
    # run-dir sync, where the gene never appears below the root). This explicit
    # scope must beat PMID reuse: biomedical papers routinely occur under more
    # than one gene in the corpus.
    if assume_gene:
        return assume_gene
    # Already-known, unambiguous PMID -> reuse its gene (handles gene-less
    # manual dirs). An arbitrary first gene would silently misfile shared-PMID
    # source, so ambiguous corpus membership deliberately falls through.
    known_genes = corpus_pmid_genes.get(pmid, set())
    if len(known_genes) == 1:
        return next(iter(known_genes))
    # Last resort: scan the body for a single known gene token.
    try:
        head = p.read_text(encoding="utf-8", errors="replace")[:8192].upper()
        hits = {g for g in KNOWN_GENES if g in head}
        if len(hits) == 1:
            return next(iter(hits))
    except OSError:
        pass
    return None


def count_files(d: Path | None, exts: set[str] | None = None) -> int:
    if not d or not d.is_dir():
        return 0
    return sum(
        1
        for f in d.rglob("*")
        if f.is_file() and (exts is None or f.suffix.lower() in exts)
    )


def candidate(ft: Path):
    """Build a candidate record for one {PMID}_FULL_CONTEXT.md file."""
    d, pmid = ft.parent, ft.name[: -len(SUFFIX)]
    figd, supd = d / f"{pmid}_figures", d / f"{pmid}_supplements"
    return {
        "ft": ft,
        "ft_size": ft.stat().st_size,
        "usable": is_usable_fulltext_source(ft),
        "reusable": is_reusable_fulltext_source(ft),
        "cleaned": (d / f"{pmid}_CLEANED.md")
        if (d / f"{pmid}_CLEANED.md").exists()
        else None,
        "art": (d / f"{pmid}_artifacts.json")
        if (d / f"{pmid}_artifacts.json").exists()
        else None,
        "figs": figd if figd.is_dir() else None,
        "nfigs": count_files(figd, IMG_EXT),
        "suppl": supd if supd.is_dir() else None,
        "nsuppl": count_usable_supplements(supd),
    }


# A corpus packet whose folded or recovered supplement block is at least this
# long is not replaced by a candidate that keeps less than FOLD_KEEP_SHARE of
# it. SCN5A 27566755 is the case: a 2026-12-16 re-acquisition from PMC XML
# brought the main table bodies and no supplement, and replaced a packet whose
# recovered supplement text held the paper's whole mutation table. That block
# existed nowhere else in the corpus, and its columns were space-aligned, so
# the ``folded_table_rows`` comparison below read it as zero rows.
FOLD_KEEP_MIN_CHARS = 500
FOLD_KEEP_SHARE = 0.5
FOLD_LOSS_REFUSED: list[str] = []


def _fold_chars(path: Path) -> int:
    from scripts.reader_source_screen import folded_supplement_text

    try:
        text = path.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return 0
    return len("".join(folded_supplement_text(text).split()))


def best_fulltext(records: list[dict]) -> dict:
    """The best copy by content, unless it would drop the corpus copy's supplement.

    The corpus copy is the one a replacement overwrites. When it carries a
    supplement block the chosen candidate lacks, keep it and record the pair in
    ``FOLD_LOSS_REFUSED`` so the block can be merged into the candidate first.
    """
    chosen = _best_by_content(records)
    current = next((r for r in records if r.get("_corpus")), None)
    if current is None or chosen is current:
        return chosen
    kept = _fold_chars(current["ft"])
    if (
        kept >= FOLD_KEEP_MIN_CHARS
        and _fold_chars(chosen["ft"]) < kept * FOLD_KEEP_SHARE
    ):
        FOLD_LOSS_REFUSED.append(f"{current['ft']} <- {chosen['ft']}")
        return current
    return chosen


def _best_by_content(records: list[dict]) -> dict:
    """Avoid rewarding duplicate paragraphs over the same body with real tables.

    Do not let a table fragment displace an article or a folded supplement.
    Inspect text only when two or more equally usable copies compete. A table
    citation alone is a review signal, never permission to delete a source.
    """
    quality = max((r["reusable"], r["usable"]) for r in records)
    tied = [r for r in records if (r["reusable"], r["usable"]) == quality]
    tied.sort(key=lambda r: (r["ft_size"], r.get("_corpus", False)), reverse=True)
    largest = tied[0]
    if len(tied) == 1 or not largest["usable"]:
        return largest
    from scripts.reader_source_screen import screen_packet

    original = largest["ft"].read_text(encoding="utf-8", errors="replace")
    old = screen_packet(original)
    # Never let a screened hold stub (e.g. login_abstract, consent_dominated,
    # export_abstract) beat a real non-hold article packet purely on byte size.
    if old["action"] == "hold":
        for r in tied[1:]:
            cand_text = r["ft"].read_text(encoding="utf-8", errors="replace")
            if screen_packet(cand_text)["action"] != "hold":
                return r
    if (not old["main_table_refs"] and not old["main_table_heading"]) or old[
        "main_table_rows"
    ]:
        return largest

    # Compare article prose before trailing References / Caption / Fold blocks so
    # an older dump with a 20 KB bibliography or duplicated subsections does not
    # beat a clean, table-bearing conversion of the same article.
    end_prose_re = re.compile(
        r"(?im)^[ \t]*(?:#{1,6}[ \t]*)?(?:references|bibliography|cited by|"
        r"figure captions|table captions|supplement descriptions|"
        r"<!-- GVF_FOLDED_SUPPLEMENTS_BEGIN -->|"
        r"# SUPPLEMENTAL FILE 1:)"
    )

    def prose_only(text: str) -> str:
        return end_prose_re.split(text, maxsplit=1)[0]

    def line_set(text: str) -> set[str]:
        lines = set()
        for line in prose_only(text).splitlines():
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            alnum = re.sub(r"[^a-z0-9]+", "", line.lower())
            if alnum:
                lines.add(alnum)
        return lines

    def word_set(text: str) -> set[str]:
        return set(re.findall(r"[a-z0-9]{4,}", prose_only(text).lower()))

    required = line_set(original)
    if not required:
        return largest
    old_words = word_set(original)
    for r in tied[1:]:
        text = r["ft"].read_text(encoding="utf-8", errors="replace")
        candidate_screen = screen_packet(text)
        if (
            candidate_screen["action"] != "pass"
            or candidate_screen["main_table_rows"] < 2
            or candidate_screen["folded_table_rows"] < old["folded_table_rows"]
        ):
            continue
        cand_lines = line_set(text)
        if required.issubset(cand_lines):
            return r
        # Cross-format recovery (e.g. clean XML or PDF replacing an older
        # line-wrapped or duplicate-section copy): require substantial prose
        # and high distinct-word retention.
        cand_prose = prose_only(text)
        if len(cand_prose) >= 8_000 and old_words:
            retention = len(old_words & word_set(text)) / len(old_words)
            if retention >= 0.85:
                return r
    return largest


def load_index(out: Path) -> list[dict]:
    """Load and validate existing rows before a scoped run touches payloads."""

    path = out / "INDEX.json"
    if not path.is_file():
        return []
    try:
        payload = json.loads(path.read_text())
    except (OSError, json.JSONDecodeError) as exc:
        raise RuntimeError(f"cannot safely load existing corpus index: {path}") from exc
    genes = payload.get("genes") if isinstance(payload, dict) else None
    if not isinstance(genes, dict):
        raise RuntimeError(f"cannot safely load existing corpus index: {path}")
    rows: list[dict] = []
    for gene, pmids in genes.items():
        if not isinstance(gene, str) or not gene or not isinstance(pmids, dict):
            raise RuntimeError(f"cannot safely load existing corpus index: {path}")
        for pmid, details in pmids.items():
            if isinstance(details, dict):
                # Added 2026-12-23; rows written before then have no value yet.
                details = {**details, "main_tables": details.get("main_tables", "")}
            if (
                not isinstance(pmid, str)
                or not pmid
                or not isinstance(details, dict)
                or any(key not in details for key in INDEX_DETAIL_KEYS)
            ):
                raise RuntimeError(
                    f"cannot safely load existing corpus index row: {gene}/{pmid}"
                )
            rows.append({"gene": gene, "pmid": pmid, **details})
    return rows


def validate_scoped_manifest(out: Path) -> None:
    """Refuse scoped mutation when its delta baseline is absent or malformed."""

    manifest = out / "MANIFEST.sha256"
    csv_path = out / "INDEX.csv"
    if not manifest.is_file() or not csv_path.is_file():
        raise RuntimeError(
            "scoped corpus sync requires existing INDEX.csv and MANIFEST.sha256; "
            "run an unscoped apply to repair the corpus first"
        )
    totals: dict[str, int] = {}
    try:
        for line in manifest.read_text().splitlines():
            if line.startswith("# total_files"):
                totals["files"] = int(line.split()[-1])
            elif line.startswith("# total_bytes"):
                totals["bytes"] = int(line.split()[-1])
    except (OSError, ValueError) as exc:
        raise RuntimeError(
            f"cannot safely load existing corpus manifest: {manifest}"
        ) from exc
    if set(totals) != {"files", "bytes"} or any(value < 0 for value in totals.values()):
        raise RuntimeError(f"cannot safely load existing corpus manifest: {manifest}")


def tree_stats(path: Path) -> tuple[int, int]:
    """Return file/byte totals for one deliberately bounded subtree."""

    if not path.exists():
        return 0, 0
    files = [item for item in path.rglob("*") if item.is_file()]
    return len(files), sum(item.stat().st_size for item in files)


def file_stats(paths: list[Path]) -> tuple[int, int]:
    existing = [path for path in paths if path.is_file()]
    return len(existing), sum(path.stat().st_size for path in existing)


def main() -> int:
    # The repo .env (GVF_ALLOW_LOCAL_CORPUS, GVF_CORPUS_DIR) applies to a
    # standalone run as it does to gvf-run's corpus sync, which passes its
    # already-loaded environment on.
    initialize_runtime()
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    ap.add_argument(
        "--apply", action="store_true", help="Write changes (default: dry-run)."
    )
    ap.add_argument(
        "--rebuild", action="store_true", help="Wipe corpus/ before merging."
    )
    ap.add_argument(
        "--verify",
        action="store_true",
        help="Check corpus against MANIFEST.sha256 and exit.",
    )
    ap.add_argument(
        "--out",
        default=os.environ.get("GVF_CORPUS_DIR", "").strip() or str(REPO / "corpus"),
        help="Corpus dir (default: GVF_CORPUS_DIR, else <repo>/corpus).",
    )
    ap.add_argument(
        "--roots",
        nargs="*",
        default=DEFAULT_ROOTS,
        help=(
            "Source roots to scan (default: results validation_runs). "
            "Pass legacy/ad-hoc roots explicitly when needed."
        ),
    )
    ap.add_argument(
        "--assume-gene",
        help=(
            "File gene-less candidates under this gene after path/corpus "
            "inference fails (gvf-run passes the run's gene: a scoped run-dir "
            "root has no gene component below it, so a NEW gene's papers were "
            "silently skipped)."
        ),
    )
    ap.add_argument(
        "--gene",
        help=(
            "Scope an incremental sync to this gene. Source roots and only the "
            "matching corpus paper directories are inspected; unrelated corpus "
            "payloads and index entries are preserved."
        ),
    )
    args = ap.parse_args()
    # Guard before resolve(): resolve() rewrites <repo>/corpus to its on-volume
    # target, which would hide a missing link from the guard.
    out_arg = recorded_storage_path(Path(args.out).expanduser())
    try:
        require_external_storage(out_arg)
    except LocalStorageError as e:
        print(f"ERROR: {e}", file=sys.stderr)
        return 2
    out = out_arg.resolve()
    dry = not args.apply
    source_bases = [recorded_storage_path(REPO / r).resolve() for r in args.roots]
    scope_gene = str(args.gene or "").strip().upper() or None
    assume_gene = str(args.assume_gene or "").strip().upper() or None
    if scope_gene and assume_gene and scope_gene != assume_gene:
        print(
            "ERROR: --gene and --assume-gene must name the same gene", file=sys.stderr
        )
        return 2
    if scope_gene:
        assume_gene = scope_gene

    if args.verify:
        return verify(out)

    if scope_gene and args.rebuild:
        print(
            "ERROR: --rebuild cannot be combined with --gene; a scoped run "
            "must preserve unrelated corpus payloads",
            file=sys.stderr,
        )
        return 2

    existing_index_rows: list[dict] = []
    if scope_gene and args.apply and out.exists():
        index_path = out / "INDEX.json"
        if not index_path.is_file() and any(item.is_dir() for item in out.iterdir()):
            print(
                "ERROR: scoped apply found corpus payloads without INDEX.json; "
                "refusing to replace unknown unrelated entries",
                file=sys.stderr,
            )
            return 2
        try:
            existing_index_rows = load_index(out)
            validate_scoped_manifest(out)
        except RuntimeError as exc:
            print(f"ERROR: {exc}", file=sys.stderr)
            return 2

    if args.rebuild and args.apply and out.exists():
        shutil.rmtree(out)

    # Map existing corpus PMID -> gene (for gene-less source dirs) and current entries.
    corpus_pmid_gene: dict[str, set[str]] = defaultdict(set)
    if out.exists() and not scope_gene:
        for ft in out.rglob("*" + SUFFIX):
            corpus_pmid_gene[ft.parts[-2]].add(ft.parts[-3])

    # Gather candidates per (gene, pmid) from all source roots.
    cand: dict[tuple[str, str], list[dict]] = defaultdict(list)
    skipped_no_gene: list[str] = []
    for base in source_bases:
        if not base.exists():
            continue
        for ft in base.rglob("*" + SUFFIX):
            if not ft.is_file() or "/corpus/" in ft.as_posix():
                continue  # skip broken symlinks / dirs
            pmid = ft.name[: -len(SUFFIX)]
            if not pmid.isdigit():
                continue
            gene = infer_gene(
                ft.resolve(),
                pmid,
                corpus_pmid_gene,
                source_bases,
                assume_gene=assume_gene,
            )
            if not gene:
                skipped_no_gene.append(ft.as_posix())
                continue
            if scope_gene and gene != scope_gene:
                continue
            cand[(gene, pmid)].append(candidate(ft))

    # Add the current corpus copy as a candidate so we never downgrade.
    if scope_gene:
        for gene, pmid in list(cand):
            dest = out / gene / pmid
            for ft in dest.glob("*" + SUFFIX) if dest.exists() else []:
                if ft.is_file():
                    cand[(gene, pmid)].append({**candidate(ft), "_corpus": True})
    else:
        for ft in out.rglob("*" + SUFFIX) if out.exists() else []:
            if ft.is_file():
                cand[(ft.parts[-3], ft.parts[-2])].append(
                    {**candidate(ft), "_corpus": True}
                )

    actions = Counter()
    index: list[dict] = []
    changed_before: dict[Path, tuple[int, int]] = {}
    for (gene, pmid), recs in sorted(cand.items()):
        # A complete body with inspected supplement surface outranks a larger
        # body-only JATS rescue; otherwise the incomplete copy can become a
        # permanent cache hit and suppress every future acquisition attempt.
        best_ft = best_fulltext(recs)
        best_fig = max(recs, key=lambda r: r["nfigs"])
        best_sup = max(recs, key=lambda r: r["nsuppl"])
        dest = out / gene / pmid
        cur = dest / best_ft["ft"].name
        cur_sha = sha256_file(cur) if cur.exists() else None
        new_sha = sha256_file(best_ft["ft"])

        ft_change = new_sha != cur_sha and not best_ft.get("_corpus")
        cur_nfig = (
            count_files(dest / f"{pmid}_figures", IMG_EXT) if dest.exists() else 0
        )
        cur_nsup = (
            count_usable_supplements(dest / f"{pmid}_supplements")
            if dest.exists()
            else 0
        )
        fig_change = best_fig["nfigs"] > cur_nfig and not best_fig.get("_corpus")
        sup_change = best_sup["nsuppl"] > cur_nsup and not best_sup.get("_corpus")

        if not dest.exists():
            action = "add"
        elif ft_change or fig_change or sup_change:
            action = "upgrade"
        else:
            action = "noop"
        actions[action] += 1

        if not dry and action != "noop":
            changed_before[dest] = tree_stats(dest)
            dest.mkdir(parents=True, exist_ok=True)
            if ft_change or action == "add":
                shutil.copy2(best_ft["ft"], dest / best_ft["ft"].name)
                for k in ("cleaned", "art"):
                    if best_ft[k]:
                        shutil.copy2(best_ft[k], dest / best_ft[k].name)
            for key, changed in (
                ("figs", fig_change or action == "add"),
                ("suppl", sup_change or action == "add"),
            ):
                src = best_fig[key] if key == "figs" else best_sup[key]
                if src and changed:
                    dst = dest / src.name
                    if dst.exists():
                        shutil.rmtree(dst)
                    shutil.copytree(src, dst)

        index.append(
            {
                "gene": gene,
                "pmid": pmid,
                "fulltext": index_rel_path(
                    dest / best_ft["ft"].name,
                    Path("corpus") / gene / pmid / best_ft["ft"].name,
                ),
                "fulltext_bytes": best_ft["ft_size"],
                "source_sha256": new_sha,
                "full_text_status": (
                    "ok"
                    if best_ft["reusable"]
                    else "body_only"
                    if best_ft["usable"]
                    else "stub"
                ),
                "main_tables": (
                    table_state(
                        best_ft["ft"].read_text(encoding="utf-8", errors="replace")
                    )
                    if best_ft["usable"]
                    else ""
                ),
                "n_figures": max(best_fig["nfigs"], cur_nfig),
                "n_supplement_files": max(best_sup["nsuppl"], cur_nsup),
                "n_source_copies": sum(1 for r in recs if not r.get("_corpus")),
                "chosen_from": index_rel_path(
                    best_ft["ft"].parent, best_ft["ft"].parent
                )
                if not best_ft.get("_corpus")
                else "corpus",
            }
        )

    if not dry and index:
        if scope_gene:
            # A scoped run owns only the touched (gene, PMID) keys. Merge those
            # records into the existing index without walking or re-hashing the
            # rest of the external corpus. A true no-op leaves index/manifest
            # mtimes unchanged.
            if changed_before:
                index_paths = [out / "INDEX.json", out / "INDEX.csv"]
                index_before = file_stats(index_paths)
                merged = {
                    (row["gene"], row["pmid"]): row for row in existing_index_rows
                }
                merged.update({(row["gene"], row["pmid"]): row for row in index})
                merged_index = [merged[key] for key in sorted(merged)]
                write_index(out, merged_index)
                index_after = file_stats(index_paths)
                changed_after = {dest: tree_stats(dest) for dest in changed_before}
                update_manifest_scoped(
                    out,
                    changed_before=changed_before,
                    changed_after=changed_after,
                    index_before=index_before,
                    index_after=index_after,
                )
        else:
            write_index(out, index)
            write_manifest(out)

    # Summary
    per_gene = Counter(r["gene"] for r in index)
    complete = [r for r in index if r["full_text_status"] == "ok"]
    body_only = [r for r in index if r["full_text_status"] == "body_only"]
    stubs = [r for r in index if r["full_text_status"] == "stub"]
    print(
        "MODE:",
        "DRY-RUN (nothing written; pass --apply)" if dry else f"APPLIED -> {out}",
    )
    print(
        f"actions: add={actions['add']} upgrade={actions['upgrade']} noop={actions['noop']}"
    )
    print(
        f"corpus (gene,PMID) entries: {len(index)}  "
        + " ".join(f"{g}={c}" for g, c in sorted(per_gene.items()))
    )
    print(
        f"full_text ok: {len(complete)}  body-only/retry: {len(body_only)}  "
        f"stub/compromised: {len(stubs)}"
    )
    print(
        f"with figures: {sum(1 for r in index if r['n_figures'])}  "
        f"with supplements: {sum(1 for r in index if r['n_supplement_files'])}"
    )
    no_tables = Counter(
        r["main_tables"] for r in index if r["main_tables"] not in {"", "present"}
    )
    if no_tables:
        print(
            "main tables not in the text: "
            + " ".join(f"{state}={n}" for state, n in sorted(no_tables.items()))
        )
    if skipped_no_gene:
        print(
            f"WARN: {len(skipped_no_gene)} FULL_CONTEXT files skipped (gene not inferable), e.g. {skipped_no_gene[:3]}"
        )
    if FOLD_LOSS_REFUSED:
        print(
            f"KEPT: {len(FOLD_LOSS_REFUSED)} corpus packet(s) hold a supplement "
            "block the better-ranked candidate lacks and were not replaced. "
            "Merge the block into the candidate, then re-run. "
            f"e.g. {FOLD_LOSS_REFUSED[:3]}"
        )
    if stubs and not dry:
        print(
            f"NOTE: {len(stubs)} entries are still stub-only (no usable full text found anywhere)."
        )
    return 0


def write_index(out: Path, index: list[dict]) -> None:
    out.mkdir(parents=True, exist_ok=True)
    by_gene: dict[str, dict] = defaultdict(dict)
    for r in index:
        by_gene[r["gene"]][r["pmid"]] = {k: r[k] for k in INDEX_DETAIL_KEYS}
    (out / "INDEX.json").write_text(
        json.dumps(
            {
                "description": "Consolidated, deduplicated, quality-gated GVF source corpus; best usable copy per (gene, PMID).",
                "genes": by_gene,
            },
            indent=2,
        )
    )
    with (out / "INDEX.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(index[0].keys()))
        w.writeheader()
        w.writerows(index)


def write_manifest(out: Path) -> None:
    """sha256 of every FULL_CONTEXT.md + a corpus-wide file/byte summary."""
    lines, total_files, total_bytes = [], 0, 0
    for f in sorted(out.rglob("*")):
        if f.is_file() and f.name not in {"MANIFEST.sha256"}:
            total_files += 1
            total_bytes += f.stat().st_size
            if f.name.endswith(SUFFIX):
                lines.append(f"{sha256_file(f)}  {f.relative_to(out)}")
    header = [f"# total_files {total_files}", f"# total_bytes {total_bytes}"]
    (out / "MANIFEST.sha256").write_text("\n".join(header + lines) + "\n")


def update_manifest_scoped(
    out: Path,
    *,
    changed_before: dict[Path, tuple[int, int]],
    changed_after: dict[Path, tuple[int, int]],
    index_before: tuple[int, int],
    index_after: tuple[int, int],
) -> None:
    """Update a manifest using bounded subtree deltas.

    Existing unrelated hash lines are retained byte-for-byte. The global file
    and byte totals move only by the changed paper directories and INDEX files,
    avoiding a stat/hash walk over a multi-gigabyte external corpus.
    """

    manifest = out / "MANIFEST.sha256"
    if not manifest.is_file():
        write_manifest(out)
        return

    lines = manifest.read_text().splitlines()
    total_files = total_bytes = None
    payload_lines: list[str] = []
    for line in lines:
        if line.startswith("# total_files"):
            total_files = int(line.split()[-1])
        elif line.startswith("# total_bytes"):
            total_bytes = int(line.split()[-1])
        else:
            payload_lines.append(line)
    if total_files is None or total_bytes is None:
        write_manifest(out)
        return

    total_files += sum(
        changed_after[path][0] - before[0] for path, before in changed_before.items()
    )
    total_bytes += sum(
        changed_after[path][1] - before[1] for path, before in changed_before.items()
    )
    total_files += index_after[0] - index_before[0]
    total_bytes += index_after[1] - index_before[1]

    touched_prefixes = {
        f"{path.relative_to(out).as_posix().rstrip('/')}/" for path in changed_before
    }
    current_hashes: dict[str, str] = {}
    for path in changed_before:
        for fulltext in path.rglob("*" + SUFFIX):
            if fulltext.is_file():
                rel = fulltext.relative_to(out).as_posix()
                current_hashes[rel] = sha256_file(fulltext)

    updated_payload: list[str] = []
    consumed: set[str] = set()
    for line in payload_lines:
        if not line or line.startswith("#") or "  " not in line:
            updated_payload.append(line)
            continue
        _sha, rel = line.split("  ", 1)
        if any(rel.startswith(prefix) for prefix in touched_prefixes):
            if rel in current_hashes:
                updated_payload.append(f"{current_hashes[rel]}  {rel}")
                consumed.add(rel)
            continue
        updated_payload.append(line)
    for rel in sorted(set(current_hashes) - consumed):
        updated_payload.append(f"{current_hashes[rel]}  {rel}")

    header = [f"# total_files {total_files}", f"# total_bytes {total_bytes}"]
    manifest.write_text("\n".join(header + updated_payload) + "\n")


def verify(out: Path) -> int:
    man = out / "MANIFEST.sha256"
    if not man.exists():
        print("ERROR: no MANIFEST.sha256; run with --apply first.")
        return 1
    exp_files = exp_bytes = None
    ft_sha: dict[str, str] = {}
    for line in man.read_text().splitlines():
        if line.startswith("# total_files"):
            exp_files = int(line.split()[-1])
        elif line.startswith("# total_bytes"):
            exp_bytes = int(line.split()[-1])
        elif line and not line.startswith("#"):
            sha, rel = line.split("  ", 1)
            ft_sha[rel] = sha
    bad = [
        rel
        for rel, sha in ft_sha.items()
        if not (out / rel).exists() or sha256_file(out / rel) != sha
    ]
    act_files = sum(
        1 for f in out.rglob("*") if f.is_file() and f.name != "MANIFEST.sha256"
    )
    act_bytes = sum(
        f.stat().st_size
        for f in out.rglob("*")
        if f.is_file() and f.name != "MANIFEST.sha256"
    )
    ok = not bad and act_files == exp_files and act_bytes == exp_bytes
    print(f"full-text files checked: {len(ft_sha)}  mismatched/missing: {len(bad)}")
    print(f"total files: {act_files}/{exp_files}  total bytes: {act_bytes}/{exp_bytes}")
    print("VERIFY OK" if ok else "VERIFY FAILED")
    if bad:
        print("  e.g.", bad[:5])
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
