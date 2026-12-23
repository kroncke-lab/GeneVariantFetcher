"""Regression coverage for the registry-pinned production gold evaluation setup."""

from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

import pytest

from benchmarks.codex_paper_eval import setup_production_eval as setup


def test_direct_cli_entrypoint_resolves_repository_imports(tmp_path: Path):
    result = subprocess.run(
        [sys.executable, str(Path(setup.__file__).resolve()), "--help"],
        cwd=tmp_path,
        text=True,
        capture_output=True,
        check=False,
    )

    assert result.returncode == 0, result.stderr
    assert "create" in result.stdout
    assert "check" in result.stdout


def test_setup_preserves_virtual_environment_interpreter_path(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    base = tmp_path / "base-python"
    base.write_text("")
    environment_python = tmp_path / "venv" / "bin" / "python"
    environment_python.parent.mkdir(parents=True)
    environment_python.symlink_to(base)
    monkeypatch.setattr(setup.sys, "executable", str(environment_python))

    assert setup.runtime_python() == environment_python.absolute()
    assert setup.runtime_python() != environment_python.resolve()


def test_live_gold120_contract_is_the_corrected_118_attempt_cohort():
    contract = setup.cohort_contract(setup.DEFAULT_MANIFEST, setup.DEFAULT_REGISTRY)

    assert contract["id"] == "gold_120"
    assert contract["attempt_count"] == 118
    assert contract["unique_pmid_count"] == 114
    assert contract["gene_attempt_counts"] == {
        "KCNH2": 28,
        "KCNQ1": 30,
        "RYR2": 30,
        "SCN5A": 30,
    }
    assert ("KCNH2", "10086972") not in contract["rows"]
    assert ("KCNH2", "14642689") not in contract["rows"]


def test_gold120b_replication_tranche_resolves_as_its_own_scored_tier():
    """A second scored tranche must be runnable without editing the guard.

    The tier check used to hardcode ``gold_120``, so a registered and pinned
    replication tranche could never reach extraction. It is now an explicit
    ``--tier-id`` opt-in, which keeps the guard's real job: refusing a manifest
    nobody deliberately named.
    """
    manifest = setup.TIERS / "tier4_gold_120b.tsv"
    contract = setup.cohort_contract(manifest, setup.DEFAULT_REGISTRY)

    assert contract["id"] == "gold_120b"
    assert contract["selection_seed"] == 2026082501
    assert contract["attempt_count"] == 125
    assert contract["gene_attempt_counts"] == {
        "BRCA2": 5,
        "KCNH2": 30,
        "KCNQ1": 30,
        "RYR2": 30,
        "SCN5A": 30,
    }
    # The default stays gold_120, so an unflagged run cannot silently pick it up.
    assert (
        setup.parser()
        .parse_args(["create", "--run-id", "r", "--email", "e@example.com"])
        .tier_id
        == "gold_120"
    )


def test_generated_extraction_is_calibrated_blinded_and_nonpublishing(tmp_path: Path):
    script = setup.make_extraction_script(
        run_dir=tmp_path / "run",
        genes=["KCNH2", "KCNQ1", "RYR2", "SCN5A"],
        email="test@example.org",
        python=tmp_path / "python",
    )

    assert script.count("python -m cli gvf-run") == 0  # interpreter is a shell variable
    assert script.count('"$PYTHON" -m cli gvf-run') == 4
    assert script.count("--pmid-file") == 4
    assert script.count("--no-source-recovery") == 4
    assert script.count("--no-corpus-sync") == 4
    assert script.count("--no-publish-review") == 4
    assert script.count("--gold-free-run") == 4
    assert script.count(") &") == 4
    assert script.count("pids+=($!)") == 4
    assert 'for pid in "${pids[@]}"' in script
    assert "At least one gene extraction failed" in script
    assert script.count("operator_logs/") == 4
    assert "--full-coverage" not in script
    assert "--gold-root" not in script
    assert "run_eval.py score" not in script


def test_finalize_projects_and_locks_before_opening_gold(tmp_path: Path):
    script = setup.make_finalize_script(
        run_dir=tmp_path / "run", python=tmp_path / "python"
    )

    assert "benchmarks/codex_paper_eval/db_to_predictions.py" in script
    assert "runs/20260726_fixed48_production/db_to_predictions.py" not in script
    assert script.index("rebind_production_sources.py") < script.index(
        "db_to_predictions.py"
    )
    assert script.index("db_to_predictions.py") < script.index(" lock --run-dir")
    assert script.index(" lock --run-dir") < script.index(" score --run-dir")
    assert "--trust-mode trusted --identity-mode trusted" in script
    assert "--paper-primary" in script


def test_mixed_tranche_contract_pins_composite_gold_and_score_lanes():
    root = setup.TIERS / "mixed_gold"
    contract = setup.cohort_contract(root / "tranche_01.tsv", root / "registry.json")

    assert contract["id"] == "mixed_gold_01"
    assert contract["eligibility_mode"] == "variant"
    assert contract["primary_score_lane"] == "paper_derived"
    assert contract["comparison_score_lanes"] == ["linkage_assisted"]
    assert contract["attempt_count"] == 49
    assert Path(contract["resolved_gold_root"]) == (root / "answer_key").resolve()
    assert contract["gold_root_sha256"] == setup.digest_gold_root(root / "answer_key")
    assert contract["registry_sha256"] == setup.digest(root / "registry.json")

    script = setup.make_finalize_script(
        run_dir=Path("/tmp/mixed run"),
        python=Path("/tmp/venv python"),
        gold_root=Path(contract["resolved_gold_root"]),
    )
    assert f"--gold-root {setup.shell_quote(contract['resolved_gold_root'])}" in script


def test_paired_consumption_slots_require_order_and_one_score_per_arm(tmp_path: Path):
    log = tmp_path / "consumption.jsonl"
    log.write_text("")
    contract = {
        "id": "mixed_01",
        "registry": str(tmp_path / "registry.json"),
        "consumption_log": {
            "path": log.name,
            "required_arms": ["baseline", "candidate"],
        },
        "evaluation_design": {
            "comparison": "paired_frozen_baseline_and_candidate_on_same_manifest",
            "consume_order": ["mixed_01", "mixed_02"],
        },
    }

    setup.validate_comparison_slot(contract, "baseline")
    with pytest.raises(setup.SetupError, match="baseline arm before"):
        setup.validate_comparison_slot(contract, "candidate")

    log.write_text(
        json.dumps({"tier_id": "mixed_01", "comparison_arm": "baseline"}) + "\n"
    )
    setup.validate_comparison_slot(contract, "candidate")
    with pytest.raises(setup.SetupError, match="already consumed"):
        setup.validate_comparison_slot(contract, "baseline")
    with pytest.raises(setup.SetupError, match="next unconsumed tranche"):
        setup.validate_comparison_slot({**contract, "id": "mixed_02"}, "baseline")


def test_runbook_labels_trusted_projection_as_primary(tmp_path: Path):
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    contract = {
        "id": "fixture",
        "manifest": str(tmp_path / "tier.tsv"),
        "sha256": "fixture",
        "attempt_count": 1,
        "unique_pmid_count": 1,
        "gene_attempt_counts": {"KCNH2": 1},
    }

    setup.write_runbook(run_dir, contract, ["KCNH2"])

    runbook = " ".join((run_dir / "RUNBOOK.md").read_text().split())
    assert "trusted count and identity projection" in runbook
    assert "must not replace the locked primary" in runbook
    assert "raw (`--trust-mode all`) projection is the blinded primary" not in runbook


def test_check_run_detects_pmid_drift_without_reading_gold(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
):
    contract = setup.cohort_contract(setup.DEFAULT_MANIFEST, setup.DEFAULT_REGISTRY)
    run_dir = tmp_path / "run"
    pmid_dir = run_dir / "pmids"
    pmid_dir.mkdir(parents=True)
    papers = [{"gene": gene, "pmid": pmid} for gene, pmid in contract["rows"]]
    (run_dir / "selection.json").write_text(json.dumps({"papers": papers}))
    fingerprint = {"sha256": "fixture", "file_count": 1}
    (run_dir / "setup.json").write_text(
        json.dumps(
            {
                "cohort": {
                    "manifest": str(setup.DEFAULT_MANIFEST),
                    "registry": str(setup.DEFAULT_REGISTRY),
                },
                "repository": {"runtime_source": fingerprint},
            }
        )
    )
    by_gene: dict[str, list[str]] = {}
    for gene, pmid in contract["rows"]:
        by_gene.setdefault(gene, []).append(pmid)
    for gene, pmids in by_gene.items():
        (pmid_dir / f"{gene}.txt").write_text("\n".join(pmids) + "\n")
    extraction = setup.make_extraction_script(
        run_dir=run_dir,
        genes=sorted(by_gene),
        email="test@example.org",
        python=tmp_path / "python",
    )
    (run_dir / "run_extraction.sh").write_text(extraction)
    (run_dir / "lock_and_score.sh").write_text(
        setup.make_finalize_script(
            run_dir=run_dir,
            python=tmp_path / "python",
            gold_root=setup.DEFAULT_GOLD,
        )
    )
    monkeypatch.setattr(setup, "runtime_fingerprint", lambda: fingerprint)

    setup.check_run(run_dir)

    finalize_path = run_dir / "lock_and_score.sh"
    finalize = finalize_path.read_text()
    finalize_path.write_text(finalize.replace(" --paper-primary", ""))
    with pytest.raises(setup.SetupError, match="finalize script"):
        setup.check_run(run_dir)
    finalize_path.write_text(finalize)

    kcnq1 = pmid_dir / "KCNQ1.txt"
    kcnq1.write_text(kcnq1.read_text().replace("\n", "\n99999999\n", 1))
    with pytest.raises(setup.SetupError, match="KCNQ1 PMID file drifted"):
        setup.check_run(run_dir)


def test_abandoned_candidate_arm_unlocks_the_next_tranche_and_stays_closed(
    tmp_path: Path,
):
    log = tmp_path / "consumption.jsonl"
    log.write_text("")
    contract = {
        "id": "mixed_01",
        "registry": str(tmp_path / "registry.json"),
        "registry_sha256": "reg",
        "consumption_log": {
            "path": log.name,
            "required_arms": ["baseline", "candidate"],
        },
        "evaluation_design": {
            "comparison": "paired_frozen_baseline_and_candidate_on_same_manifest",
            "consume_order": ["mixed_01", "mixed_02"],
        },
    }
    reason = (
        "single live arm opened as baseline; score inspected, so the tranche is "
        "burned for confirmation and a paired arm would measure only variance"
    )
    # Nothing scored yet: the baseline is not a thing that can be abandoned,
    # and a candidate cannot be abandoned before its baseline exists.
    with pytest.raises(setup.SetupError, match="only a candidate arm"):
        setup.abandon_arm(contract, "baseline", reason, "tester")
    with pytest.raises(setup.SetupError, match="score the baseline arm"):
        setup.abandon_arm(contract, "candidate", reason, "tester")
    log.write_text(
        json.dumps(
            {
                "tier_id": "mixed_01",
                "comparison_arm": "baseline",
                "registry_sha256": "reg",
                "run_id": "run_01_baseline",
                "predictions_sha256": "pred",
            }
        )
        + "\n"
    )
    with pytest.raises(setup.SetupError, match="next unconsumed tranche"):
        setup.validate_comparison_slot({**contract, "id": "mixed_02"}, "baseline")
    with pytest.raises(setup.SetupError, match="reason a reader can act on"):
        setup.abandon_arm(contract, "candidate", "no", "tester")

    event = setup.abandon_arm(contract, "candidate", reason, "tester")
    assert event["event"] == setup.ABANDON_EVENT
    assert event["baseline_run_id"] == "run_01_baseline"
    assert event["baseline_predictions_sha256"] == "pred"
    lines = [json.loads(line) for line in log.read_text().splitlines() if line]
    assert len(lines) == 2 and lines[1]["comparison_arm"] == "candidate"

    # The tranche now counts as consumed for ordering, the abandoned arm is
    # closed for good, and nothing can be abandoned twice.
    setup.validate_comparison_slot({**contract, "id": "mixed_02"}, "baseline")
    with pytest.raises(setup.SetupError, match="was abandoned on"):
        setup.validate_comparison_slot(contract, "candidate")
    with pytest.raises(setup.SetupError, match="already consumed"):
        setup.abandon_arm(contract, "candidate", reason, "tester")
    # An event from another registry must not be honoured.
    stale = {**contract, "registry_sha256": "other"}
    with pytest.raises(setup.SetupError, match="does not bind"):
        setup.validate_comparison_slot({**stale, "id": "mixed_02"}, "baseline")


def test_workspace_benchmark_payloads_follow_output_link(tmp_path, monkeypatch):
    repo = tmp_path / "repo"
    runs = repo / "runs"
    run = runs / "example"
    run.mkdir(parents=True)
    data = tmp_path / "working-data"
    data.mkdir()
    (repo / "output").symlink_to(data, target_is_directory=True)
    monkeypatch.setattr(setup, "REPO", repo)
    monkeypatch.setattr(setup, "DEFAULT_RUNS_DIR", runs)
    source = tmp_path / "paper.txt"
    source.write_text("fixture")
    setup.prepare_run_materials(
        run, [{"gene": "TEST", "pmid": "1", "source": str(source)}]
    )
    snapshot = run / "frozen_corpus"
    assert (snapshot / "source_snapshot.json").is_file()
    assert not (snapshot / "source_snapshot.json").is_symlink()
    assert (
        (snapshot / "TEST" / "1" / "1_FULL_CONTEXT.md").resolve().is_relative_to(data)
    )
    assert (run / "production_runs").resolve().is_relative_to(data)
    (repo / "output").unlink()
    (repo / "output").symlink_to(tmp_path / "absent-volume")
    next_run = runs / "other"
    next_run.mkdir()
    with pytest.raises(FileNotFoundError):
        setup.prepare_run_materials(next_run, [])
    assert not list(next_run.iterdir())


def test_profile_requires_verified_output_and_custom_runs_stay_portable(
    tmp_path, monkeypatch
):
    repo = tmp_path / "repo"
    runs = repo / "runs"
    run = runs / "example"
    run.mkdir(parents=True)
    mount = tmp_path / "drive"
    target = mount / "working-data"
    target.mkdir(parents=True)
    (repo / ".gvf").mkdir()
    identity = "11111111-1111-4111-8111-111111111111"
    (repo / ".gvf/workstation-storage.json").write_text(
        json.dumps(
            {
                "output": str(target),
                "mount": str(mount),
                "volume_uuid": identity,
            }
        )
    )
    monkeypatch.setattr(setup, "REPO", repo)
    monkeypatch.setattr(setup, "DEFAULT_RUNS_DIR", runs)
    monkeypatch.setattr(Path, "is_mount", lambda path: path == mount)
    with pytest.raises(setup.SetupError, match="output link"):
        setup.prepare_run_materials(run, [])
    (repo / "output").symlink_to(tmp_path)
    with pytest.raises(setup.SetupError, match="output link"):
        setup.prepare_run_materials(run, [])
    (repo / "output").unlink()
    (repo / "output").symlink_to(target)
    info = {
        "MountPoint": str(mount),
        "VolumeUUID": "22222222-2222-4222-8222-222222222222",
    }
    monkeypatch.setattr(
        subprocess, "check_output", lambda *_a, **_kw: setup.plistlib.dumps(info)
    )
    with pytest.raises(setup.SetupError, match="Wrong working volume"):
        setup.prepare_run_materials(run, [])
    assert not list(run.iterdir())
    assert not list(target.iterdir())
    custom = repo / "custom" / "example"
    custom.mkdir(parents=True)
    setup.prepare_run_materials(custom, [])
    assert (custom / "production_runs").is_dir() and not (
        custom / "production_runs"
    ).is_symlink()
    info["VolumeUUID"] = identity
    assert setup.benchmark_output(run) == target


def test_failed_snapshot_can_retry_without_overwriting_existing_work(
    tmp_path, monkeypatch
):
    repo = tmp_path / "repo"
    run = repo / "runs" / "example"
    run.mkdir(parents=True)
    drive = tmp_path / "drive"
    drive.mkdir()
    (repo / "output").symlink_to(drive)
    monkeypatch.setattr(setup, "REPO", repo)
    monkeypatch.setattr(setup, "DEFAULT_RUNS_DIR", run.parent)
    paper = tmp_path / "source"
    paper.write_text("paper")
    record = {
        "gene": "TEST",
        "pmid": "1",
        "source": str(paper),
        "source_sha256": "stale",
    }
    with pytest.raises(ValueError, match="source changed"):
        setup.prepare_run_materials(run, [record])
    parent = drive / "codex_paper_eval"
    assert not list(parent.iterdir()) and not list(run.iterdir())
    record["source_sha256"] = setup.digest(paper)
    retained = run / "production_runs"
    retained.write_text("keep me")
    with pytest.raises(FileExistsError):
        setup.prepare_run_materials(run, [record])
    assert retained.read_text() == "keep me"
    assert list(run.iterdir()) == [retained] and not list(parent.iterdir())
    retained.unlink()
    setup.prepare_run_materials(run, [record])
    frozen = run / "frozen_corpus/TEST/1/1_FULL_CONTEXT.md"
    assert frozen.read_text() == "paper"
    assert frozen.resolve().is_relative_to(drive)


def test_create_retries_changed_source_with_same_run_id(tmp_path, monkeypatch):
    from benchmarks.codex_paper_eval import run_eval

    repo = tmp_path / "repo"
    repo.mkdir()
    runs = repo / "runs"
    drive = tmp_path / "drive"
    drive.mkdir()
    (repo / "output").symlink_to(drive)
    manifest = tmp_path / "manifest.tsv"
    manifest.write_text("KCNQ1\t1\n")
    gold = tmp_path / "gold"
    gold.mkdir()
    (gold / "KCNQ1_recall_input.csv").write_text("pmid\n1\n")
    registry = tmp_path / "registry.json"
    registry.write_text("{}")
    paper = tmp_path / "paper.txt"
    paper.write_text("synthetic paper")
    row = {"gene": "KCNQ1", "pmid": "1", "source": str(paper), "source_sha256": "stale"}
    contract = {
        "id": "sample",
        "rows": [("KCNQ1", "1")],
        "sha256": setup.digest(manifest),
        "registry": str(registry),
        "registry_sha256": setup.digest(registry),
        "attempt_count": 1,
        "unique_pmid_count": 1,
        "gene_attempt_counts": {"KCNQ1": 1},
        "selection_seed": 123,
    }
    monkeypatch.setattr(setup, "REPO", repo)
    monkeypatch.setattr(setup, "DEFAULT_RUNS_DIR", runs)
    monkeypatch.setattr(setup, "cohort_contract", lambda *_: contract)
    monkeypatch.setattr(setup, "git_state", lambda: {"runtime_source": "fixture"})
    monkeypatch.setattr(setup, "runtime_fingerprint", lambda: "fixture")
    monkeypatch.setattr(setup, "configured_environment_names", lambda: set())
    monkeypatch.setattr(run_eval, "gold_count_eligible_pmids", lambda *_: {"1"})
    monkeypatch.setattr(run_eval, "usable_sources", lambda *a, **kw: [row])
    args = setup.SimpleNamespace(
        paper_manifest=manifest,
        registry=registry,
        comparison_arm="single",
        gold_root=tmp_path / "gold",
        tier_id="sample",
        seed=123,
        run_id="retry",
        runs_dir=runs,
        minimum_chars=1,
        corpus_root=tmp_path,
        email="fixture@example.invalid",
    )
    with pytest.raises(ValueError, match="source changed"):
        setup.create(args)
    assert not (runs / "retry").exists()
    assert not list((drive / "codex_paper_eval").iterdir())
    row["source_sha256"] = setup.digest(paper)
    run = setup.create(args)
    assert (
        run / "frozen_corpus/KCNQ1/1/1_FULL_CONTEXT.md"
    ).read_text() == "synthetic paper"
