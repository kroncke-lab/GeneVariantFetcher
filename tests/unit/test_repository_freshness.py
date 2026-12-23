"""Mechanical guards against stale repository references and status claims."""

from __future__ import annotations

import json
import re
import subprocess
from functools import lru_cache
from pathlib import Path, PurePosixPath
from typing import Optional
from urllib.parse import unquote


REPO = Path(__file__).resolve().parents[2]
MARKDOWN_LINK_RE = re.compile(r"(?<!!)\[[^\]]+\]\(([^)]+)\)")


@lru_cache(maxsize=1)
def _tracked_paths() -> Optional[frozenset[str]]:
    """Repository-relative paths git tracks: every file and its parent folders.

    Returns ``None`` outside a git checkout of this repository (an sdist or an
    exported tree) or when git is unavailable; link checks then fall back to
    existence on disk.
    """
    try:
        top = subprocess.run(
            ["git", "-C", str(REPO), "rev-parse", "--show-toplevel"],
            capture_output=True,
            text=True,
            check=True,
            timeout=30,
        ).stdout.strip()
        if not top or Path(top).resolve() != REPO.resolve():
            return None
        listing = subprocess.run(
            ["git", "-C", str(REPO), "ls-files", "-z"],
            capture_output=True,
            check=True,
            timeout=60,
        ).stdout.decode("utf-8", "surrogateescape")
    except (OSError, subprocess.SubprocessError):
        return None
    paths = {"."}
    for name in filter(None, listing.split("\0")):
        path = PurePosixPath(name)
        paths.add(path.as_posix())
        paths.update(parent.as_posix() for parent in path.parents)
    return frozenset(paths)


def _link_target_is_published(
    resolved: Path, tracked: Optional[frozenset[str]], repo: Path = REPO
) -> bool:
    """True when a fresh clone would contain the linked path.

    Ignored or untracked trees (``results/``, ``reports/``, ``corpus/``,
    ``tmp/``) and absolute paths outside the repository exist only on the
    machine that wrote the link, so they fail here even when present locally.
    """
    if tracked is None:
        return resolved.exists()
    try:
        relative = resolved.relative_to(repo.resolve())
    except ValueError:
        return False
    return relative.as_posix() in tracked


def _documentation_files() -> list[Path]:
    roots = list(REPO.glob("*.md"))
    for directory in (
        "benchmarks",
        "gvf_data",
        "docs",
        "gene_variant_fetcher_gold_standard",
        "scripts",
    ):
        roots.extend((REPO / directory).rglob("*.md"))
    embedded_evidence_dirs = {"runs", "sources", "pmc_fulltext", "scout_output"}
    return sorted(
        path
        for path in roots
        if path.is_file()
        and not embedded_evidence_dirs.intersection(path.relative_to(REPO).parts)
    )


def test_local_markdown_links_resolve_without_editor_line_suffixes():
    tracked = _tracked_paths()
    broken: list[str] = []
    for document in _documentation_files():
        for raw_target in MARKDOWN_LINK_RE.findall(
            document.read_text(encoding="utf-8", errors="replace")
        ):
            target = raw_target.strip().strip("<>").split("#", 1)[0]
            if not target or re.match(r"^[a-z][a-z0-9+.-]*:", target, re.I):
                continue
            if re.search(r":\d+$", target):
                broken.append(f"{document.relative_to(REPO)} -> {raw_target}")
                continue
            resolved = (document.parent / unquote(target)).resolve()
            if not _link_target_is_published(resolved, tracked):
                broken.append(f"{document.relative_to(REPO)} -> {raw_target}")
    assert broken == [], (
        "local Markdown links must point at git-tracked paths; write paths into "
        "ignored or workstation-only trees as inline code instead:\n"
        + "\n".join(broken)
    )


def test_link_targets_must_be_tracked_not_merely_present(tmp_path):
    (tmp_path / "docs").mkdir()
    (tmp_path / "docs" / "guide.md").write_text("tracked")
    (tmp_path / "results").mkdir()
    (tmp_path / "results" / "run.md").write_text("ignored, present locally")
    tracked = frozenset({".", "docs", "docs/guide.md"})

    def published(relative: str, paths=tracked) -> bool:
        return _link_target_is_published(
            (tmp_path / relative).resolve(), paths, repo=tmp_path
        )

    assert published("docs/guide.md")
    assert published("docs")
    assert not published("results/run.md")
    assert not published("docs/missing.md")
    assert not _link_target_is_published(
        (tmp_path.parent / "elsewhere.md").resolve(), tracked, repo=tmp_path
    )
    # Outside a git checkout (sdist, exported tree) only existence can be checked.
    assert published("results/run.md", paths=None)
    assert not published("docs/missing.md", paths=None)


def test_public_dashboard_is_explicitly_labeled_historical_until_rescore():
    status = (REPO / "docs" / "RECALL_STATUS.md").read_text(encoding="utf-8")
    dashboard = (REPO / "docs" / "dashboard" / "index.html").read_text(encoding="utf-8")
    strategy = json.loads(
        (REPO / "docs" / "dashboard" / "strategy.json").read_text(encoding="utf-8")
    )

    assert "Historical view" in status
    assert 'data-dashboard-status="historical"' in dashboard
    assert strategy["status"] == "historical pre-correction snapshot"


def test_runtime_sources_do_not_reference_retired_claude_35_haiku():
    offenders: list[str] = []
    for root_name in (
        "pipeline",
        "harvesting",
        "config",
        "utils",
        "gene_literature",
        "cli",
        "scripts",
    ):
        for path in (REPO / root_name).rglob("*.py"):
            if "claude-3-5-haiku-20241022" in path.read_text(
                encoding="utf-8", errors="replace"
            ):
                offenders.append(str(path.relative_to(REPO)))
    assert offenders == []


def test_tasks_is_the_single_forward_checklist_with_active_goal_progress():
    tasks = (REPO / "TASKS.md").read_text(encoding="utf-8")
    headings = re.findall(r"^## (.+)$", tasks, flags=re.MULTILINE)

    assert headings == [
        "Whole-paper reader scale-up — 2026-12-01",
        "Turnkey literature phenotype/genotype pipeline, second round — 2026-11-15",
        "Recall/precision plan from the GCF brief — 2026-10-17",
        "Active grant continuation — 2026-09-19",
        "Grant penetrance interpretation and next analysis gate",
        "Completed $150 model-routing tests; derived-count acceptance gate",
        "Previous $100 improvement campaign",
        "1. Re-establish the scientific baseline",
        "2. Recover missing source before adding inference",
        "3. Measure count semantics and recovery",
        "4. Finish the trust and fleet boundary",
        "4a. Shared pipeline reliability (landed 2026-09-02)",
        "4b. Measurement-artifact integrity (opened 2026-08-17, all $0)",
        "4c. Cross-gene attribution: re-extract and republish (opened 2026-08-18)",
        "5. Engineering handoff follow-ups",
        "Deliberate decisions and non-goals",
    ]
    assert "- [x]" in tasks.lower()
    assert "- [ ]" in tasks.lower()
    assert "START HERE" not in tasks
    assert "Completed" not in headings
    assert "## Active Tasks" not in tasks


def test_current_docs_do_not_restore_retired_cohort_or_output_labels():
    current_docs = [
        REPO / "README.md",
        REPO / "CLAUDE.md",
        REPO / "CONTRIBUTING.md",
        REPO / "TASKS.md",
        REPO / "docs" / "README.md",
        REPO / "docs" / "ARCHITECTURE.md",
        REPO / "docs" / "QUICKSTART.md",
        REPO / "docs" / "VARIANT_BROWSER_INTEGRATION.md",
        REPO / "benchmarks" / "curated_extraction_eval" / "README.md",
        REPO / "benchmarks" / "codex_paper_eval" / "README.md",
    ]
    retired = (
        "101-paper",
        "azure_first_101",
        "gvf_curated_101",
        "Current-production baselines",
        "./output/KCNH2/20260210_143022",
    )

    offenders: list[str] = []
    for document in current_docs:
        text = document.read_text(encoding="utf-8")
        for phrase in retired:
            if phrase in text:
                offenders.append(f"{document.relative_to(REPO)} -> {phrase}")
    assert offenders == []


def test_changelog_has_one_unreleased_section():
    changelog = (REPO / "CHANGELOG.md").read_text(encoding="utf-8")
    assert len(re.findall(r"^## \[Unreleased\]", changelog, flags=re.MULTILINE)) == 1
