"""Run the locked scoring algorithm even if the shared development checkout changes."""

import argparse
from contextlib import contextmanager
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from types import ModuleType
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))
from benchmarks.codex_paper_eval import score_fulltext_panel as scorer

MATCHER = "benchmarks/codex_paper_eval/run_eval.py"
BASE_BLOB = "14ee08348eb387a7a8045b9d47a57dfcb2fbeaad"


@contextmanager
def locked_matcher():
    expected = json.loads((HERE / "cohort_lock.json").read_text())[MATCHER]
    live = ROOT / MATCHER
    if sha256(live.read_bytes()).hexdigest() == expected:
        yield scorer
        return
    with TemporaryDirectory() as temporary:
        frozen = Path(temporary) / "run_eval.py"
        frozen.write_bytes(
            subprocess.check_output(["git", "cat-file", "blob", BASE_BLOB], cwd=ROOT)
        )
        subprocess.run(
            ["patch", "-s", str(frozen)],
            input=(HERE / "frozen_matcher.patch").read_bytes(),
            cwd=temporary,
            check=True,
        )
        raw = frozen.read_bytes()
        if sha256(raw).hexdigest() != expected:
            raise ValueError("Frozen matcher differs from preregistered SHA-256")
        module = ModuleType("benchmarks.codex_paper_eval.frozen_run_eval")
        # Initialize its data paths against the checkout, then bind its digest to the frozen file.
        module.__file__ = str(live)
        exec(compile(raw, str(frozen), "exec"), module.__dict__)
        module.__file__ = str(frozen)
        with patch.object(scorer, "ev", module):
            yield scorer


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--allow-partial", action="store_true")
    args = parser.parse_args()
    with locked_matcher() as s:
        s.score_panel(
            HERE / "manifest.json",
            [args.input],
            args.output,
            HERE / "count_evaluable.tsv",
            args.allow_partial,
        )
