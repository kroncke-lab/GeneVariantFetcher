#!/usr/bin/env python3
"""Collect articles from a browser or a folder of returned volunteer downloads.

Use `gvf manual-downloads RUN_DIR` to issue or resume a volunteer batch.
Use `python -m cli.fetch_manager QUEUE.csv` for interactive collection.
Choose the files for the displayed PMID, identify the main article, and
resume the same queue after quitting. Named inbox imports preserve originals.
"""

import codecs
import csv
import filecmp
import hashlib
import io
import json
import logging
import os
import re
import stat
import sys
import tempfile
import webbrowser
from pathlib import Path
from tempfile import TemporaryDirectory
from typing import Optional

import pandas as pd

from harvesting.manual_downloads import (
    ALL_TRACKED_EXTENSIONS,
    generate_new_filename,
    get_downloads_snapshot,
    identify_new_files,
    move_and_rename_files,
)

# Import converters and scout (optional - for --convert and --run-scout flags)
try:
    from harvesting.format_converters import FormatConverter

    CONVERTER_AVAILABLE = True
except ImportError:
    CONVERTER_AVAILABLE = False
    FormatConverter = None

try:
    from config.settings import get_settings
    from pipeline.data_scout import GeneticDataScout

    SCOUT_AVAILABLE = True
except ImportError:
    SCOUT_AVAILABLE = False
    GeneticDataScout = None
    get_settings = None

# Setup logging
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s - %(levelname)s - %(message)s",
    datefmt="%H:%M:%S",
)
logger = logging.getLogger(__name__)


# Default configuration
DEFAULT_DOWNLOADS_DIR = Path.home() / "Downloads"
# Default target directory - use current working directory to avoid hardcoded paths
# Users can override with --target-dir flag
DEFAULT_TARGET_DIR = Path.cwd() / "manual_retrieval"


def _retire_rendering(path: Path) -> None:
    """Keep the previous derived file outside extraction's preferred source names."""
    if not path.is_file():
        return
    backup = path.with_name(path.name + ".pre_manual")
    if not backup.exists():
        path.rename(backup)
    else:
        # This is a regenerated derivative. Its original pre-import copy survives.
        path.unlink()


def _organize_manual_supplements(pmid: str, directory: Path) -> list[Path]:
    """Put only the fetch manager's named supplements in GVF's normal fold directory."""
    supplements = directory / f"{pmid}_supplements"
    pattern = re.compile(rf"{pmid}_(?:supp|supplement)_", re.IGNORECASE)
    loose = [p for p in directory.iterdir() if p.is_file() and pattern.match(p.name)]
    if supplements.is_symlink():
        # corpus_to_harvest bridges these directories as read-only links.
        raise ValueError(
            f"Manual conversion requires a writable run-local supplement directory: {supplements}"
        )
    if any(p.is_symlink() for p in loose) or any(
        p.is_symlink() for p in supplements.rglob("*")
    ):
        raise ValueError("A manual supplement is a symbolic link; use a run-local file")
    for source in loose:
        supplements.mkdir(exist_ok=True)
        dest = supplements / source.name
        try:
            os.link(source, dest)
        except FileExistsError:
            if not filecmp.cmp(source, dest, shallow=False):
                raise ValueError(
                    f"Different files share the name {dest}. Keep both under distinct names."
                )
        source.unlink()
    if not supplements.is_dir():
        return []
    return sorted(
        p for p in supplements.iterdir() if p.is_file() and pattern.match(p.name)
    )


def _check_folded_downloads(
    pmid: str, target: Path, sources: list[Path], packet: str
) -> None:
    """Keep rejected bytes outside the fold and make their names available for retry."""
    from harvesting.format_converters import ARCHIVE_SUFFIXES

    rejected = target / f"{pmid}_manual_rejected"
    if rejected.is_symlink():
        raise ValueError(f"Rejected-download directory is a symbolic link: {rejected}")
    labels = re.findall(r"(?m)^# SUPPLEMENTAL FILE [0-9]+: (.+)$", packet)
    for source in sources:
        if source.name in labels or any(
            label.startswith(source.stem + "/") for label in labels
        ):
            continue
        with source.open("rb") as handle:
            digest = hashlib.file_digest(handle, "sha256").hexdigest()
        slot = rejected / source.name
        destination = slot / digest
        if slot.is_symlink() or destination.is_symlink():
            raise ValueError(
                f"Rejected-download destination is a symbolic link: {destination}"
            )
        destination.mkdir(parents=True, exist_ok=True)
        saved = destination / source.name
        if saved.exists():
            if saved.is_symlink() or not filecmp.cmp(source, saved, shallow=False):
                raise ValueError(f"Conflicting file at {saved}")
            source.unlink()
        else:
            source.rename(saved)
        expanded = source.with_suffix("")
        if source.suffix.lower() in ARCHIVE_SUFFIXES and expanded.is_dir():
            # Never reuse a failed archive's expanded members for a new delivery.
            expanded.rename(destination / expanded.name)
        logger.error(
            "No readable text in %s; original retained at %s", source.name, saved
        )

    if rejected.exists():
        active = {source.name for source in sources if source.is_file()}
        awaiting = sorted(
            slot.name
            for slot in rejected.iterdir()
            if slot.is_dir() and slot.name not in active
        )
        if awaiting:
            raise ValueError(
                f"Awaiting readable replacement(s) for {', '.join(awaiting)}; rejected originals in {rejected}"
            )


def _manual_article(path: Path, converter) -> str:
    from harvesting.manual_downloads import (
        extract_manual_pdf_text,
        validate_manual_article_text,
    )

    suffix = path.suffix.lower()
    if suffix in {".md", ".txt"}:
        body = path.read_text(encoding="utf-8")
    elif suffix == ".pdf":
        # Prefer the table-aware converter. The intake's plain page text is a
        # verified fallback when this build's converter emits an error marker.
        try:
            body = converter.pdf_to_markdown(path)
            validate_manual_article_text(body)
        except Exception:
            body = extract_manual_pdf_text(path)
    elif suffix == ".docx":
        body = converter.docx_to_markdown(path)
    elif suffix == ".doc":
        body = converter.doc_to_markdown(path)
    else:
        raise ValueError(f"Unsupported article format: {path.name}")
    validate_manual_article_text(body)
    return f"# MAIN TEXT\n\n{body.strip()}\n"


def _record_manual_sources(
    manifest: dict, main: Path | None, article: str | None, supplements: list[Path]
) -> None:
    """Update the harvest sidecar without losing publisher metadata or link inventory."""
    if main and article:
        manifest["source"] = "manual_download"
        manifest["main_text"] = {
            "source": "manual_download",
            "chars": len(article),
            "path": str(main),
        }
        manifest.setdefault("summary", {})["main_text_chars"] = len(article)
    if supplements:
        entries = manifest.setdefault("supplements", [])
        by_name = {entry.get("filename"): entry for entry in entries}
        for path in supplements:
            if path.name not in by_name:
                by_name[path.name] = {
                    "filename": path.name,
                    "source": "manual_download",
                }
                entries.append(by_name[path.name])
            by_name[path.name].update(
                path=str(path), size_bytes=path.stat().st_size, converted=True
            )
        summary = manifest.setdefault("summary", {})
        summary["supplement_count"] = len(entries)
        summary["supplements_converted"] = sum(
            bool(row.get("converted")) for row in entries
        )


def convert_to_markdown(pmid: str, target_dir: Path) -> Optional[str]:
    """Validate the article and fold delivered supplements into its extraction source."""
    from cli.manual_downloads import has_manual_article_body
    from harvesting.persistence import write_pmid_status_file
    from harvesting.supplement_fold import (
        FOLD_BEGIN,
        fold_supplements_into_full_context,
    )
    from pipeline.source_quality import (
        demote_empty_full_context,
        is_usable_fulltext_source,
        prefer_richer_sibling,
    )

    if not CONVERTER_AVAILABLE or not re.fullmatch(r"[0-9]+", pmid):
        logger.error("Manual conversion requires FormatConverter and a numeric PMID")
        return None
    output = target_dir / f"{pmid}_FULL_CONTEXT.md"
    artifacts = target_dir / f"{pmid}_artifacts.json"
    try:
        main = sorted(
            path for path in target_dir.glob(f"{pmid}_Main_Text*") if path.is_file()
        )
        if len(main) > 1:
            raise ValueError(
                f"Choose one main article for PMID {pmid}: {', '.join(p.name for p in main)}"
            )
        if (
            any(path.is_symlink() for path in main)
            or (target_dir / "pmid_status").is_symlink()
        ):
            raise ValueError(
                "Manual articles and the pmid_status directory must be run-local"
            )
        converter = FormatConverter()
        article = _manual_article(main[0], converter) if main else None
        manual_supps = _organize_manual_supplements(pmid, target_dir)
        if not article and not manual_supps:
            _check_folded_downloads(pmid, target_dir, [], "")
            raise ValueError("No downloaded article or manual supplements")
        old = output.read_text(encoding="utf-8") if output.exists() else ""
        existing = (
            output
            if article
            else prefer_richer_sibling(demote_empty_full_context(output))
        )
        base = existing.read_text(encoding="utf-8") if existing.is_file() else ""
        use_manual = bool(article) and (
            not has_manual_article_body(existing) or base.startswith(article.rstrip())
        )
        if use_manual and not base.startswith(article.rstrip()):
            # A previously inaccessible article can have usable supplements already
            # embedded in its markdown with no local copy of the original attachment.
            tail = re.search(
                rf"(?m)^(?:{re.escape(FOLD_BEGIN)}|# SUPPLEMENTAL FILE 1:)", base
            )
            base = article + ("\n" + base[tail.start() :] if tail else "")
        if not use_manual and not is_usable_fulltext_source(existing):
            raise ValueError("A usable article body is required to attach supplements")
        if article and not use_manual:
            logger.info("Retaining existing usable article for PMID %s", pmid)

        manifest = (
            json.loads(artifacts.read_text(encoding="utf-8"))
            if artifacts.exists()
            else {"pmid": pmid}
        )
        # Fold against a temporary packet so rejected input cannot replace live sources.
        with TemporaryDirectory(prefix=f".{pmid}-manual-", dir=target_dir) as work:
            stage = Path(work)
            packet = stage / output.name
            packet.write_text(base, encoding="utf-8")
            (stage / artifacts.name).write_text(json.dumps(manifest), encoding="utf-8")
            fold_supplements_into_full_context(
                pmid,
                stage,
                supplements_dir=target_dir / f"{pmid}_supplements",
                converter=converter,
                preserve_embedded_only=True,
            )
            final = packet.read_text(encoding="utf-8")
            _check_folded_downloads(pmid, target_dir, manual_supps, final)
            if not is_usable_fulltext_source(packet):
                raise ValueError(
                    "Converted packet is ineligible for full-text extraction"
                )

            if not (use_manual or manual_supps):
                logger.info("Usable source already available for PMID %s", pmid)
                return str(output)
            _record_manual_sources(
                manifest, main[0] if use_manual else None, article, manual_supps
            )
            meta = stage / artifacts.name
            payload = json.dumps(manifest, indent=2) + "\n"
            meta.write_text(payload, encoding="utf-8")

            status = target_dir / "pmid_status" / f"{pmid}.json"
            if use_manual:
                prior = (
                    json.loads(status.read_text(encoding="utf-8"))
                    if status.exists()
                    else {}
                )
                if prior.get("source") != "manual_download":
                    write_pmid_status_file(
                        stage, pmid, "downloaded", {"source": "manual_download"}
                    )
                    status.parent.mkdir(exist_ok=True)

            if final != old:
                for suffix in ("_CLEANED.md", "_DATA_ZONES.md", "_DATA_ZONES.json"):
                    _retire_rendering(target_dir / f"{pmid}{suffix}")
                packet.replace(output)
            if (
                not artifacts.exists()
                or artifacts.read_text(encoding="utf-8") != payload
            ):
                meta.replace(artifacts)
            staged_status = stage / "pmid_status" / status.name
            if staged_status.exists():
                staged_status.replace(status)
        logger.info("Manual source ready: %s", output)
        return str(output)
    except Exception as exc:
        logger.error("Manual conversion failed for PMID %s: %s", pmid, exc)
        return None


def run_data_scout(pmid: str, target_dir: Path, gene_symbol: str) -> Optional[str]:
    """Generate the same full report and condensed markdown as the ordinary scout."""
    from pipeline.source_quality import is_usable_fulltext_source

    if not SCOUT_AVAILABLE or not re.fullmatch(r"[0-9]+", pmid):
        return None
    source = target_dir / f"{pmid}_FULL_CONTEXT.md"
    markdown = target_dir / f"{pmid}_DATA_ZONES.md"
    metadata = markdown.with_suffix(".json")
    try:
        if not is_usable_fulltext_source(source):
            raise ValueError("No usable FULL_CONTEXT")
        settings = get_settings()
        scout = GeneticDataScout(
            gene_symbol=gene_symbol,
            min_relevance_score=settings.scout_min_relevance,
            max_zones=settings.scout_max_zones,
        )
        text = source.read_text(encoding="utf-8")
        report = scout.scan(text, pmid=pmid)
        if report.scan_truncated:
            raise ValueError("Scout budget exhausted; use the full article")
        with TemporaryDirectory(prefix=f".{pmid}-scout-", dir=target_dir) as work:
            stage = Path(work)
            (stage / markdown.name).write_text(
                scout.format_markdown(report, text), encoding="utf-8"
            )
            (stage / metadata.name).write_text(
                scout.to_full_json(report), encoding="utf-8"
            )
            (stage / metadata.name).replace(metadata)
            (stage / markdown.name).replace(markdown)
        return str(markdown)
    except Exception as exc:
        # Extraction prefers a condensed sibling by name, even after a failed rescan.
        _retire_rendering(markdown)
        _retire_rendering(metadata)
        logger.error("Data scout failed for PMID %s: %s", pmid, exc)
        return None


class _Queue:
    """Read CSV fields as text and checkpoint each row without losing another editor's work."""

    def __init__(self, path: Path, pmid_column: str, status_column: str):
        self.path = path
        self.original = path.read_bytes()
        self.rows = pd.read_csv(
            io.BytesIO(self.original), dtype=str, keep_default_na=False
        )
        columns = {name.strip().casefold(): name for name in self.rows.columns}
        self.pmid = columns.get(pmid_column.strip().casefold())
        if self.pmid is None:
            raise ValueError(f"{path} has no {pmid_column!r} column")
        self.status = columns.get(status_column.strip().casefold(), status_column)
        if self.status not in self.rows:
            self.rows[self.status] = ""

    def checkpoint(self, idx: int, status: str) -> None:
        from cli.manual_downloads import queue_lock

        if self.rows.at[idx, self.status] == status:
            return
        with queue_lock(self.path):
            if self.path.read_bytes() != self.original:
                raise ValueError(
                    f"{self.path} changed during collection. Rerun to read the latest queue."
                )
            self.rows.at[idx, self.status] = status
            encoding = (
                "utf-8-sig" if self.original.startswith(codecs.BOM_UTF8) else "utf-8"
            )
            data = self.rows.to_csv(index=False).encode(encoding)
            _replace_bytes(self.path, data)
            self.original = data


def _replace_bytes(path: Path, data: bytes) -> None:
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as tmp:
        tmp_path = Path(tmp.name)
        try:
            tmp.write(data)
            tmp.close()
            if path.exists():
                tmp_path.chmod(stat.S_IMODE(path.stat().st_mode))
            tmp_path.replace(path)
        finally:
            tmp_path.unlink(missing_ok=True)


def _field(row: pd.Series, *keys: str) -> str:
    for name, value in row.items():
        if (
            str(name).strip().casefold() in keys
            and pd.notna(value)
            and str(value).strip()
        ):
            return str(value).strip()
    return ""


def _article_doi(row: pd.Series, doi_column: Optional[str]) -> str:
    from harvesting.manual_downloads import validated_manual_doi

    return validated_manual_doi(_field(row, (doi_column or "doi").strip().casefold()))


def construct_url(
    row: pd.Series, doi_column: Optional[str] = None, pmid_column: str = "PMID"
) -> str:
    """Use a web link from the queue or fall back to the paper's PubMed record."""
    from cli.manual_downloads import safe_article_url
    from harvesting.doi_resolver import encode_doi_for_url

    doi = _article_doi(row, doi_column)
    for candidate in (
        _field(row, doi_column.strip().casefold()) if doi_column and not doi else "",
        _field(row, "url") if not doi_column else "",
        f"https://doi.org/{encode_doi_for_url(doi)}" if doi else "",
        *(
            _field(row, key)
            for key in ("url", "oa_pdf_url", "oa_landing_url", "doi_url", "pubmed_url")
        ),
    ):
        if url := safe_article_url(candidate):
            return url
    pmid = _field(row, pmid_column.strip().casefold())
    return (
        f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"
        if re.fullmatch(r"[0-9]+", pmid)
        else ""
    )


def _ask(prompt: str) -> str:
    try:
        return input(prompt).strip().lower()
    except (EOFError, KeyboardInterrupt):
        return "q"


def wait_for_user_action() -> str:
    return _ask("Press Enter after downloading, n to skip, or q to quit: ")


def _interactive_files(row, pmid, url, downloads_dir, csv_file, supplement_only):
    """Watch one browser visit. Keep the original baseline until the operator moves on."""
    before = get_downloads_snapshot(downloads_dir)
    print(f"\nPMID {pmid}  {_field(row, 'title')}\n{url}")
    if reason := _field(row, "reason"):
        print(reason)
    if advice := _field(row, "next_step"):
        print(advice)
    if not webbrowser.open(url):
        print("Open the link above in your browser.")
    while True:
        answer = wait_for_user_action()
        if answer in {"n", "q"}:
            return answer, [], None
        if answer:
            continue
        candidates = [
            path
            for path in identify_new_files(
                before, get_downloads_snapshot(downloads_dir)
            )
            if path.resolve() != csv_file.resolve()
        ]
        if not candidates:
            print(
                "No completed downloads detected. Finish the download and press Enter to check again."
            )
            continue
        for n, path in enumerate(candidates, 1):
            print(f"  {n}. {path.name}")
        choice = _ask(
            "Enter to select this file, r to rescan, or q: "
            if len(candidates) == 1
            else "Select file numbers for this PMID (e.g. 1,3), type all, r to rescan, or q: "
        )
        if choice == "q":
            return "q", [], None
        if choice == "r":
            continue
        if choice == "all" or (not choice and len(candidates) == 1):
            selected = candidates
        else:
            try:
                indices = [int(part.strip()) for part in choice.split(",")]
            except ValueError:
                indices = []
            if not indices or any(i < 1 or i > len(candidates) for i in indices):
                print("Choose numbers from the displayed list.")
                continue
            selected = [candidates[i - 1] for i in dict.fromkeys(indices)]
        if supplement_only:
            return "", selected, None
        pdfs = [path for path in selected if path.suffix.lower() == ".pdf"]
        if not pdfs:
            return "", selected, None
        # Ask about the main even for a single PDF: a supplement may itself be a PDF.
        for n, path in enumerate(pdfs, 1):
            print(f"  {n}. {path.name}")
        role = _ask("Main article PDF number, s for supplements only, or q to quit: ")
        if role == "q":
            return "q", [], None
        if role == "s":
            return "", selected, None
        if role.isascii() and role.isdigit() and 1 <= int(role) <= len(pdfs):
            return "", selected, pdfs[int(role) - 1]
        print("Choose the main PDF by number or enter s.")


def _named_files(incoming: Path) -> dict[str, list[Path]]:
    """Index files with a PMID delivery name. Report unsupported types during import."""
    files = {}
    for path in sorted(incoming.iterdir()):
        if not path.is_file() or path.is_symlink():
            continue
        match = re.fullmatch(
            r"([0-9]+)(_S[1-9][0-9]*)?(\.[a-z0-9]+)",
            path.name,
            re.IGNORECASE | re.ASCII,
        )
        if match and (match[3].lower() == ".pdf" or match[2]):
            files.setdefault(match[1], []).append(path)
        else:
            logger.info("Leaving unrecognized inbox file %s", path.name)
    return files


def _can_convert_files(files: list[Path]) -> bool:
    # Compressed RAR and gzip files can be archived by the legacy raw collector.
    # The extraction converter reads ZIP or the individual table/document files.
    for path in files:
        if path.suffix.lower() not in ALL_TRACKED_EXTENSIONS - {".rar", ".gz"}:
            logger.error(
                "Cannot convert %s. Return the readable PDF, table or document with its original extension, or a ZIP containing it.",
                path.name,
            )
            return False
    return True


def _read_manual_sources(path: Path) -> dict[str, str]:
    if not path.exists():
        return {}
    with path.open(encoding="utf-8", newline="") as existing:
        return {row["pmid"]: row["source_path"] for row in csv.DictReader(existing)}


def _record_manual_source(queue_path: Path, pmid: str, source: Path) -> None:
    """Keep converted papers available to staged refresh after they leave the volunteer queue."""
    from cli.manual_downloads import MANUAL_QUEUE_CSV, queue_lock

    if queue_path.parts[-2:] != MANUAL_QUEUE_CSV.parts:
        return
    path = queue_path.with_name("manual_source_override.csv")
    with queue_lock(path):
        sources = _read_manual_sources(path)
        sources[pmid] = str(source.resolve())
        buf = io.StringIO(newline="")
        writer = csv.writer(buf)
        writer.writerow(("pmid", "source_path"))
        writer.writerows(sorted(sources.items()))
        data = buf.getvalue().encode("utf-8")
        if not path.exists() or path.read_bytes() != data:
            _replace_bytes(path, data)


def _import_late_supplements(
    pmid: str, files: list[Path], target: Path, source: Path
) -> bool:
    """Allow further tables for an article previously imported into this same run."""
    if (
        source.resolve() != (target / f"{pmid}_FULL_CONTEXT.md").resolve()
        or not source.is_file()
    ):
        logger.error(
            "Manual receipt for PMID %s no longer points to its run-local source", pmid
        )
        return False
    supplements = [p for p in files if p.stem != pmid]
    for main in (p for p in files if p.stem == pmid):
        original = target / f"{pmid}_Main_Text.pdf"
        if not original.is_file() or not filecmp.cmp(main, original, shallow=False):
            logger.error(
                "Returned main PDF differs from the accepted article for PMID %s", pmid
            )
            return False
    if not supplements:
        return True
    if not _can_convert_files(supplements):
        return False
    imported = move_and_rename_files(
        supplements, pmid, target, main_pdf=None, keep_source=True
    )
    if len(imported) != len(supplements):
        return False
    # A volunteer may leave earlier returns in the same inbox. Skip rendering
    # only when every returned attachment already appears in the accepted packet.
    manifest = target / f"{pmid}_artifacts.json"
    if manifest.is_file():
        entries = (
            json.loads(manifest.read_text(encoding="utf-8")).get("supplements") or []
        )
        recorded = {item.get("filename") for item in entries if item.get("converted")}
        if all(
            dest.parent.name == f"{pmid}_supplements" and dest.name in recorded
            for _, dest in imported
        ):
            return True
    return bool(convert_to_markdown(pmid, target))


def _postprocess_files(
    csv_file: Path,
    pmid: str,
    target_dir: Path,
    convert: bool,
    run_scout: bool,
    gene_symbol: Optional[str],
) -> tuple[bool, bool]:
    converted = False
    if convert:
        output = convert_to_markdown(pmid, target_dir)
        if not output:
            return False, False
        _record_manual_source(csv_file, pmid, Path(output))
        converted = True
    scouted = bool(
        run_scout and gene_symbol and run_data_scout(pmid, target_dir, gene_symbol)
    )
    return converted, scouted


def process_completed_downloads(
    csv_file: Path,
    target_dir: Path,
    gene_symbol: Optional[str] = None,
    convert: bool = False,
    run_scout: bool = False,
    pmid_column: str = "PMID",
    status_column: str = "Status",
) -> tuple[int, int]:
    """Convert or scout previously downloaded rows and return successful operation counts."""
    queue = _Queue(csv_file, pmid_column, status_column)
    converted_count = scouted_count = 0
    for _, row in queue.rows.iterrows():
        pmid = row[queue.pmid].strip()
        if row[queue.status].strip().lower() not in {
            "downloaded",
            "done",
        } or not re.fullmatch(r"[0-9]+", pmid):
            continue
        converted, scouted = _postprocess_files(
            csv_file, pmid, target_dir, convert, run_scout, gene_symbol
        )
        converted_count += converted
        scouted_count += scouted
    return converted_count, scouted_count


def run_fetch_manager(
    csv_file: Path,
    downloads_dir: Path = DEFAULT_DOWNLOADS_DIR,
    target_dir: Optional[Path] = None,
    doi_column: Optional[str] = None,
    pmid_column: str = "PMID",
    status_column: str = "Status",
    start_index: int = 0,
    convert: bool = False,
    run_scout: bool = False,
    gene_symbol: Optional[str] = None,
    process_only: bool = False,
    incoming: Optional[Path] = None,
) -> int:
    """Collect or import queued papers. Return a nonzero exit code on any rejected import."""
    from cli.manual_downloads import MANUAL_QUEUE_CSV, queue_lock

    generated_queue = csv_file.parts[-2:] == MANUAL_QUEUE_CSV.parts
    convert = convert or generated_queue or incoming is not None
    queue = _Queue(csv_file, pmid_column, status_column)
    if start_index < 0:
        raise ValueError("--start must be zero or greater")
    if process_only and incoming is not None:
        raise ValueError("--process-only and --incoming select different input modes")
    if incoming is not None:
        if not incoming.is_dir():
            raise ValueError(f"Incoming directory does not exist: {incoming}")
    elif not process_only and not downloads_dir.is_dir():
        raise ValueError(f"Downloads directory does not exist: {downloads_dir}")
    if run_scout and (not gene_symbol or not SCOUT_AVAILABLE):
        raise ValueError("--run-scout requires --gene and the Data Scout dependencies")
    if convert and not CONVERTER_AVAILABLE:
        raise ValueError("Markdown converter dependencies are missing")
    if target_dir is None:
        parent = csv_file.parent
        if parent.name == "source_qc":
            target_dir = parent.parent / "pmc_fulltext"
        elif parent.name == "pmc_fulltext":
            target_dir = parent
        else:
            target_dir = DEFAULT_TARGET_DIR
    target_dir.mkdir(parents=True, exist_ok=True)

    inbox = _named_files(incoming) if incoming is not None else {}
    errors = 0
    if incoming is not None:
        known = {str(value).strip() for value in queue.rows[queue.pmid]}
        receipts = (
            _read_manual_sources(csv_file.with_name("manual_source_override.csv"))
            if generated_queue
            else {}
        )
        for pmid in sorted(inbox.keys() - known):
            if pmid in receipts:
                with queue_lock(target_dir / pmid):
                    if not _import_late_supplements(
                        pmid, inbox[pmid], target_dir, Path(receipts[pmid])
                    ):
                        errors += 1
            else:
                logger.info(
                    "PMID %s is outside this queue. Leaving returned files in %s",
                    pmid,
                    incoming,
                )

    completed = 0
    for idx, row in queue.rows.iloc[start_index:].iterrows():
        pmid = row[queue.pmid].strip()
        status = row[queue.status].strip().casefold()
        if not re.fullmatch(r"[0-9]+", pmid):
            logger.error("Invalid PMID %r at CSV row %d", pmid, idx + 2)
            errors += 1
            continue
        if process_only:
            if status not in {"done", "downloaded"} or not (convert or run_scout):
                continue
        elif incoming is not None:
            if pmid not in inbox:
                continue
        elif status in {"done", "skipped"}:
            continue

        selected: list[Path] = []
        main_pdf = None
        supplement_only = _field(row, "classification").upper() == "SUPPLEMENT_ONLY"
        if not process_only and (incoming is not None or status != "downloaded"):
            if incoming is not None:
                selected = inbox[pmid]
                mains = [f for f in selected if f.name.lower() == f"{pmid}.pdf"]
                if len(mains) > 1:
                    logger.error("Multiple main PDFs supplied for PMID %s", pmid)
                    errors += 1
                    continue
                main_pdf = mains[0] if mains else None
                if supplement_only:
                    selected = [f for f in selected if f != main_pdf]
                    main_pdf = None
                    if not selected:
                        continue
            else:
                url = construct_url(row, doi_column, pmid_column=queue.pmid)
                action, selected, main_pdf = _interactive_files(
                    row, pmid, url, downloads_dir, csv_file, supplement_only
                )
                if action == "q":
                    break
                if action == "n":
                    queue.checkpoint(idx, "skipped")
                    continue

        with queue_lock(target_dir / pmid):
            if selected:
                if convert and not _can_convert_files(selected):
                    errors += 1
                    continue
                if not supplement_only and main_pdf is None:
                    from cli.manual_downloads import has_manual_article_body

                    if (
                        not has_manual_article_body(
                            target_dir / f"{pmid}_FULL_CONTEXT.md"
                        )
                        and not (target_dir / f"{pmid}_Main_Text.pdf").is_file()
                    ):
                        logger.error(
                            "PMID %s still needs a main article PDF. Its queue row stays open.",
                            pmid,
                        )
                        errors += 1
                        continue
                moved = move_and_rename_files(
                    selected,
                    pmid,
                    target_dir,
                    main_pdf=main_pdf,
                    keep_source=incoming is not None,
                    expected_title=_field(row, "title"),
                    expected_doi=_article_doi(row, doi_column),
                )
                if len(moved) != len(selected):
                    logger.error(
                        "PMID %s imported %d/%d selected files. Retry the remaining files.",
                        pmid,
                        len(moved),
                        len(selected),
                    )
                    errors += 1
                    continue
                if convert or run_scout:
                    queue.checkpoint(idx, "downloaded")
            # A downloaded checkpoint represents saved originals still awaiting processing.
            # Resuming without repeating the original flags must not silently complete it.
            should_convert = convert or status == "downloaded"
            converted, scouted = _postprocess_files(
                csv_file, pmid, target_dir, should_convert, run_scout, gene_symbol
            )
            if (should_convert and not converted) or (run_scout and not scouted):
                logger.error(
                    "Processing incomplete for PMID %s. Raw files are in %s.",
                    pmid,
                    target_dir,
                )
                errors += 1
            else:
                queue.checkpoint(idx, "done")
                completed += 1

    print(f"{completed} queue row(s) completed, {errors} error(s). Files: {target_dir}")
    return 1 if errors else 0


def main():
    """Main entry point."""
    import argparse

    parser = argparse.ArgumentParser(
        description="Semi-manual literature retrieval workflow assistant",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  # Process a paywalled_missing.csv from workflow output
  python -m cli.fetch_manager output/GENE/run/pmc_fulltext/paywalled_missing.csv

  # Use a custom CSV with DOI column
  python -m cli.fetch_manager my_papers.csv --doi-column DOI

  # Specify custom Downloads and target directories
  python -m cli.fetch_manager papers.csv --downloads ~/Downloads --target-dir ~/Papers

  # Resume from a specific row (0-indexed)
  python -m cli.fetch_manager papers.csv --start 10

  # Convert downloaded files to markdown and run scout (for re-extraction)
  python -m cli.fetch_manager paywalled_missing.csv --convert --run-scout --gene SCN5A

  # Only process already-completed downloads (no download loop)
  python -m cli.fetch_manager paywalled_missing.csv --process-only --convert --run-scout --gene TTR
        """,
    )

    parser.add_argument(
        "csv_file",
        type=Path,
        help="Path to CSV file containing PMID (and optionally DOI) columns",
    )
    parser.add_argument(
        "--downloads",
        "-d",
        type=Path,
        default=DEFAULT_DOWNLOADS_DIR,
        help=f"Path to Downloads folder to monitor (default: {DEFAULT_DOWNLOADS_DIR})",
    )
    parser.add_argument(
        "--target-dir",
        "-t",
        type=Path,
        default=None,
        help="Target directory for renamed files (auto-detected from CSV path if in pmc_fulltext/)",
    )
    parser.add_argument(
        "--doi-column",
        type=str,
        default=None,
        help="Name of DOI column in CSV (if present, DOI URLs are preferred)",
    )
    parser.add_argument(
        "--pmid-column",
        type=str,
        default="PMID",
        help="Name of PMID column in CSV (default: PMID)",
    )
    parser.add_argument(
        "--status-column",
        type=str,
        default="Status",
        help="Name of status column for progress tracking (default: Status)",
    )
    parser.add_argument(
        "--start",
        type=int,
        default=0,
        help="Row index to start from (for resuming interrupted sessions)",
    )
    parser.add_argument(
        "--verbose", "-v", action="store_true", help="Enable verbose logging"
    )
    parser.add_argument(
        "--convert",
        "-c",
        action="store_true",
        help="Convert downloaded files to FULL_CONTEXT.md format for extraction",
    )
    parser.add_argument(
        "--run-scout",
        action="store_true",
        help="Run Data Scout to create DATA_ZONES.md files (requires --gene)",
    )
    parser.add_argument(
        "--gene",
        "-g",
        type=str,
        default=None,
        help="Gene symbol for Data Scout relevance scoring (required with --run-scout)",
    )
    parser.add_argument(
        "--process-only",
        action="store_true",
        help="Skip download loop, only process already-completed downloads",
    )

    parser.add_argument(
        "--incoming",
        type=Path,
        help="Copy named <PMID>.pdf and <PMID>_S1.* returns from this folder and convert them offline",
    )
    args = parser.parse_args()

    if args.verbose:
        logging.getLogger().setLevel(logging.DEBUG)

    # Validate CSV file exists
    if not args.csv_file.exists():
        logger.error(f"CSV file not found: {args.csv_file}")
        sys.exit(1)

    try:
        return run_fetch_manager(
            csv_file=args.csv_file,
            downloads_dir=args.downloads,
            target_dir=args.target_dir,
            doi_column=args.doi_column,
            pmid_column=args.pmid_column,
            status_column=args.status_column,
            start_index=args.start,
            convert=args.convert,
            run_scout=args.run_scout,
            gene_symbol=args.gene,
            process_only=args.process_only,
            incoming=args.incoming,
        )
    except (OSError, ValueError) as exc:
        parser.exit(1, f"{exc}\n")


if __name__ == "__main__":
    sys.exit(main())
