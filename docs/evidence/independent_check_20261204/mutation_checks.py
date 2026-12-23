"""Break one guard at a time and confirm a unit test fails.

    .venv/bin/python docs/evidence/independent_check_20261204/mutation_checks.py

Run as a script it starts pytest once per named breakage, with this file loaded
as a plugin, and writes ``mutation_checks.txt``.  ``none`` must pass; every
other name must fail at least one test.  Makes no model call.
"""

from __future__ import annotations

import os
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
NEVER = re.compile(r"(?!x)x")
ALWAYS = re.compile(r"")
MUTATIONS = (
    "none",
    "no_assay_or_count_refusal",
    "no_caption_refusal",
    "nonclinical_never",
    "review_never",
    "case_stratum_any_cell",
    "control_poly_always_defined",
    "stub_never",
    "supplement_threshold_huge",
    "supplement_threshold_zero",
    "triage_always_candidate",
    "dilqts_never",
    "single_base_indel_always",
    "delta_peptide_none",
    "hyphen_repair_off",
)
TESTS = (
    "test_clinical_row_carrier.py",
    "test_whole_paper_adapter.py",
    "test_whole_paper_adapter_phenotypes.py",
    "test_whole_paper_jobs.py",
    "test_whole_paper_person_linkage.py",
    "test_codex_paper_eval.py",
    "test_table_cohort_phenotype.py",
    "test_structural_alleles.py",
    "test_gate2_identity_matching.py",
    "test_normalization.py",
    "test_legacy_notation.py",
    "test_enrich_from_variantfeatures.py",
)


def _both(mod_a, mod_b, name, value):
    setattr(mod_a, name, value)
    if hasattr(mod_b, name):
        setattr(mod_b, name, value)


def pytest_configure(config):
    name = os.environ.get("GVF_MUTATION", "none")
    if name == "none":
        return
    import pipeline.clinical_row_carrier as crc
    import pipeline.whole_paper_adapter as wpa
    import pipeline.whole_paper_jobs as wj
    import pipeline.whole_paper_phenotypes as wpp
    import utils.variant_normalizer as vn
    from benchmarks.codex_paper_eval import run_eval as ev

    if name == "no_assay_or_count_refusal":
        crc._ASSAY_OR_STAT_HEADER_RE = NEVER
        crc._ANY_COUNT_COLUMN_HEADER_RE = NEVER
    elif name == "no_caption_refusal":
        crc._IMPLICIT_CAPTION_EXCLUDE_RE = NEVER
    elif name == "nonclinical_never":
        _both(crc, wpa, "is_nonclinical_study", lambda *a, **k: None)
    elif name == "review_never":
        _both(crc, wpa, "is_review_meta_paper", lambda *a, **k: None)
    elif name == "case_stratum_any_cell":
        crc._CASE_STRATUM_CELL_RE = re.compile(r".*")
    elif name == "control_poly_always_defined":
        crc._CONTROL_DEFINED_POLY_RE = ALWAYS
    elif name == "stub_never":
        wj._is_publisher_landing_stub = lambda prefix: False
    elif name == "supplement_threshold_huge":
        wj._SUPPLEMENT_VARIANT_TOKENS = 10**9
    elif name == "supplement_threshold_zero":
        wj._SUPPLEMENT_VARIANT_TOKENS = 0
    elif name == "triage_always_candidate":
        wj.triage_packet = lambda gene, head: ("clinical_candidate", "mutant")
    elif name == "dilqts_never":
        wpp._DRUG_INDUCED_LQTS_RE = NEVER
    elif name == "single_base_indel_always":
        ev.cdna_single_base_indel_match = lambda left, right: True
    elif name == "delta_peptide_none":
        wpa._resolve_unique_delta_peptide = lambda raw, gene: None
    elif name == "hyphen_repair_off":
        vn._repair_hyphen_range = lambda cleaned: cleaned
    else:
        raise SystemExit(f"unknown mutation {name!r}")


def main() -> int:
    tests = [str(REPO / "tests/unit" / name) for name in TESTS]
    missing = [path for path in tests if not Path(path).is_file()]
    if missing:
        raise SystemExit(f"test files not found: {missing}")
    lines, wrong = [], []
    for name in MUTATIONS:
        env = {
            **os.environ,
            "GVF_MUTATION": name,
            "PYTHONPATH": os.pathsep.join([str(HERE), str(REPO)]),
        }
        done = subprocess.run(
            [sys.executable, "-m", "pytest", "-q", "-p", "no:cacheprovider"]
            + ["-p", "mutation_checks", *tests],
            cwd=REPO,
            env=env,
            capture_output=True,
            text=True,
        )
        tail = (done.stdout.strip().splitlines() or ["no output"])[-1].strip("= ")
        failed = done.returncode != 0
        if failed != (name != "none") or "passed" not in tail:
            wrong.append(name)
        lines.append(f"{name}: {tail}")
        print(lines[-1], flush=True)
    lines.append(
        f"breakages caught: {len(MUTATIONS) - 1 - len([n for n in wrong if n != 'none'])}"
        f" of {len(MUTATIONS) - 1}; unexpected: {wrong or 'none'}"
    )
    print(lines[-1])
    (HERE / "mutation_checks.txt").write_text("\n".join(lines) + "\n")
    return int(bool(wrong))


if __name__ == "__main__":
    raise SystemExit(main())
