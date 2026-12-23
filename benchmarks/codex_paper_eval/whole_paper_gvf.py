"""Run GVF on immutable full-text packets and score its usual trusted paper rows.

Run with python -m benchmarks.codex_paper_eval.whole_paper_gvf. The manifest
needs gene, pmid, source and source_sha256 for every paper. Each run gets its
own local SQLite databases and provider traces. No acquisition or linkage is
performed. --component measures only the deterministic Markdown table parser.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import tempfile
from collections import defaultdict
from contextlib import nullcontext
from pathlib import Path

from utils.local_storage import recorded_storage_path
from benchmarks.codex_paper_eval.whole_paper import REPO


def digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path: Path, value: dict) -> None:
    with tempfile.NamedTemporaryFile("w", dir=path.parent, delete=False) as handle:
        json.dump(value, handle, indent=2)
        temporary = Path(handle.name)
    temporary.replace(path)


def load_packets(path: Path) -> dict[str, list[dict]]:
    grouped: dict[str, list[dict]] = defaultdict(list)
    seen = set()
    for raw in json.loads(path.read_text())["papers"]:
        gene, pmid = raw["gene"], str(raw["pmid"])
        if not re.fullmatch(r"[A-Z][A-Z0-9-]*", gene) or not re.fullmatch(
            r"[0-9]+", pmid
        ):
            raise ValueError(f"Invalid gene or PMID: {gene!r}, {pmid!r}")
        if (gene, pmid) in seen:
            raise ValueError(f"Duplicate gene and PMID: {gene}/{pmid}")
        source = recorded_storage_path(REPO / raw["source"]).resolve(strict=True)
        if digest(source) != raw["source_sha256"]:
            raise ValueError(f"Source hash mismatch for {gene}/{pmid}")
        seen.add((gene, pmid))
        grouped[gene].append({**raw, "gene": gene, "pmid": pmid, "source": source})
    if not grouped:
        raise ValueError("Empty paper manifest")
    return grouped


def projected_table_rows(variants: list[dict], gene: str) -> list[dict]:
    from benchmarks.codex_paper_eval.db_to_predictions import (
        merge_same_variant,
        notation,
    )

    projected = []
    for v in variants:
        identity = notation(
            v.get("protein_notation"),
            v.get("cdna_notation"),
            v.get("structural_description"),
            v.get("variant_class"),
            v.get("legacy_notation"),
        ) or v.get("source_notation")
        if identity:
            counts = v.get("penetrance_data") or {}
            projected.append(
                {
                    "variant": identity,
                    "source_layer": "regex_table",
                    "carriers": counts.get("total_carriers_observed"),
                    "affected": counts.get("affected_count"),
                    "unaffected": counts.get("unaffected_count"),
                    "evidence_quote": v.get("evidence_quote"),
                    "source_location": v.get("source_location"),
                }
            )
    return merge_same_variant(projected, gene)


def trusted_rows(gene, papers, extractions, directory, vf):
    """Use the gvf-run migration, count repair, VariantFeatures and trust gates."""
    from benchmarks.codex_paper_eval.db_to_predictions import (
        merge_same_variant,
        rows_for_gene,
    )
    from cli.gvf_run import step_somatic_check, step_trust_gate, step_vf_enrich
    from pipeline.count_repair import apply_count_repair
    from pipeline.steps import migrate_to_sqlite

    by_id = {p["pmid"]: p["source"] for p in papers}
    db = directory / f"{gene}.sqlite3"
    result = migrate_to_sqlite(extractions, db)
    if (
        not result.success
        or result.stats["successful"] != len(by_id)
        or result.stats["failed"]
    ):
        raise RuntimeError(f"Extraction migration failed for {gene}")
    repairs = apply_count_repair(
        db,
        rules={"adopt_figure_counts"},
        source_for_pmid=lambda pmid: by_id[pmid].read_text(),
    )
    enriched = step_vf_enrich(gene, db, vf)
    if not enriched.get("enriched") or not enriched.get("quarantined"):
        raise RuntimeError(
            f"VariantFeatures enrichment or quarantine failed for {gene}"
        )
    somatic = step_somatic_check(db)
    trust = step_trust_gate(db)
    by_pmid, dropped = rows_for_gene(
        db,
        set(by_id),
        set(),
        trust_mode="trusted",
        identity_mode="trusted",
        provenance="paper_derived",
    )
    save(
        directory / "projection.json",
        {
            "migration": result.stats,
            "count_repair": repairs,
            "variantfeatures": enriched,
            "somatic": somatic,
            "trust": trust,
            "dropped": dict(dropped),
        },
    )
    rows = {pmid: merge_same_variant(by_pmid.get(pmid, []), gene) for pmid in by_id}
    for variants in rows.values():
        for variant in variants:
            variant["evidence_quote"] = variant.pop("evidence", "")
    return rows


def run(
    manifest: Path,
    run_dir: Path,
    workers: int,
    component: bool,
    replay_from: Path | None = None,
) -> int:
    from config.settings import get_settings
    from utils.gene_metadata import default_variantfeatures_db_path
    from utils.provenance import protocol_fingerprint
    from utils.llm_trace import (
        exported_trace_identity,
        build_trace_manifest,
        validate_trace_manifest,
    )

    if workers < 1:
        raise ValueError("Worker count must be positive")
    # These flags also reach the variant-scanner subprocess.
    os.environ["GVF_DISABLE_GOLD_DERIVED_ALIASES"] = "1"
    os.environ["GVF_DISABLE_LOCAL_DATA"] = "1"
    os.environ["SCOUT_USE_CONDENSED"] = "false"
    os.environ["GVF_LLM_TRACE_ENABLED"] = "true"
    settings = get_settings()
    if settings.scout_use_condensed:
        raise ValueError("Frozen packet evaluation requires SCOUT_USE_CONDENSED=false")
    vf = default_variantfeatures_db_path()
    if not component and vf is None:
        raise ValueError(
            "Set VARIANTFEATURES_DB to the readable warehouse for trusted identity projection"
        )
    grouped = load_packets(manifest)
    run_dir.mkdir(parents=True, exist_ok=False)
    binding = {
        "manifest_sha256": digest(manifest),
        "protocol_fingerprint": protocol_fingerprint(),
        "models": settings.get_tier3_models(),
        "adjudicators": settings.get_tier3_adjudicator_models(),
        "method": "gvf_markdown_table" if component else "gvf_trusted_paper_rows",
    }
    save(run_dir / "binding.json", binding)
    from pipeline.extraction import ExpertExtractor
    from pipeline.steps import extract_variants
    from utils.source_text import normalize_source_text

    completed, failed = [], []
    traces = run_dir / "traces"
    response_source = nullcontext()
    if replay_from:
        if component:
            raise ValueError("Table-only extraction makes no provider calls to replay")
        from benchmarks.codex_paper_eval.gvf_request_replay import replay_requests

        response_source = replay_requests(
            replay_from, grouped, run_dir / "request_reuse.jsonl"
        )
        binding["replay_from_lock_sha256"] = digest(replay_from / "lock.json")
    from benchmarks.codex_paper_eval.gvf_provider_usage import record_provider_usage

    meter = run_dir / "provider_usage.jsonl"
    with (
        exported_trace_identity(traces, run_dir.name),
        response_source,
        record_provider_usage(meter),
    ):
        for gene, papers in grouped.items():
            directory = run_dir / gene
            inputs = directory / "inputs"
            inputs.mkdir(parents=True)
            for p in papers:
                (inputs / f"{p['pmid']}_FULL_CONTEXT.md").symlink_to(p["source"])
            if component:
                extractor = ExpertExtractor(fulltext_dir=str(inputs))
                rows = {}
                for p in papers:
                    data = p["source"].read_bytes()
                    if hashlib.sha256(data).hexdigest() != p["source_sha256"]:
                        raise ValueError(f"Source changed for {gene}/{p['pmid']}")
                    variants = extractor._parse_markdown_table_variants(
                        normalize_source_text(data.decode()), gene
                    )
                    rows[p["pmid"]] = projected_table_rows(variants, gene)
            else:
                extractions = directory / "extractions"
                result = extract_variants(
                    inputs,
                    extractions,
                    gene,
                    candidate_pmids=[p["pmid"] for p in papers],
                    max_workers=workers,
                    retry_failed_extractions=True,
                )
                save(directory / "walk.json", result.stats)
                good = []
                for p in papers:
                    f = extractions / f"{gene}_PMID_{p['pmid']}.json"
                    if f.exists():
                        if (
                            json.loads(f.read_text())["extraction_metadata"].get(
                                "source_sha256"
                            )
                            != p["source_sha256"]
                        ):
                            raise ValueError(f"Source changed for {gene}/{p['pmid']}")
                        good.append(p)
                    else:
                        failed.append({"gene": gene, "pmid": p["pmid"]})
                rows = (
                    trusted_rows(gene, good, extractions, directory, vf) if good else {}
                )
            completed.extend(
                {
                    "gene": gene,
                    "pmid": p["pmid"],
                    "source_sha256": p["source_sha256"],
                    "variants": rows[p["pmid"]],
                }
                for p in papers
                if p["pmid"] in rows
            )
    if not component and traces.exists():
        records = build_trace_manifest(traces, run_id=run_dir.name)
        errors = validate_trace_manifest(traces, records)
        if errors:
            raise ValueError(f"Invalid trace manifest: {errors}")
        binding["trace_manifest_sha256"] = digest(traces / "trace_manifest.json")
    binding["provider_usage_sha256"] = digest(meter)
    predictions = run_dir / "predictions.json"
    save(predictions, {**binding, "papers": completed, "pending_or_failed": failed})
    save(run_dir / "lock.json", {**binding, "predictions_sha256": digest(predictions)})
    return 1 if failed else 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument(
        "--run-dir", type=Path, required=True, help="Fresh artifact directory"
    )
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--component", action="store_true")
    parser.add_argument(
        "--replay-from",
        type=Path,
        help="Reuse identical provider requests from this locked GVF run",
    )
    args = parser.parse_args()
    raise SystemExit(
        run(
            args.manifest,
            args.run_dir.resolve(),
            args.workers,
            args.component,
            args.replay_from,
        )
    )
