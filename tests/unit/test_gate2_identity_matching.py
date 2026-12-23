"""The Gate 2 identity comparison does not depend on row order."""

import pytest

import scripts.evaluate_whole_paper_gate2 as gate2
from benchmarks.codex_paper_eval import run_eval as ev

ROWS = [{"variant": "p.A1V"}, {"variant": "p.G2S"}, {"variant": "p.L3P"}]
GOLD = [{"variant": "first"}, {"variant": "second"}, {"variant": "third"}]
# p.A1V fits the first two reference rows, p.G2S only the first, p.L3P only the
# second.  Two rows can each have their own reference row; never three.
FITS = {
    ("p.A1V", "first"),
    ("p.A1V", "second"),
    ("p.G2S", "first"),
    ("p.L3P", "second"),
}


@pytest.fixture(autouse=True)
def toy_matcher(monkeypatch):
    monkeypatch.setattr(ev, "matches", lambda a, b, gene: (a, b) in FITS)
    monkeypatch.setattr(ev, "twin_identical", lambda a, b, gene: a == b)


@pytest.mark.parametrize("order", [(0, 1, 2), (1, 0, 2), (2, 1, 0), (0, 2, 1)])
def test_every_row_order_gives_the_same_count(order):
    rows = [ROWS[i] for i in order]
    assert gate2._max_matched(rows, GOLD, "KCNQ1") == 2


def test_first_fit_pairing_loses_a_match_the_maximum_keeps():
    # p.A1V takes "first"; p.G2S then has nowhere to go.
    first_fit = ev.score_one("KCNQ1", "1", {"variants": ROWS[:2]}, GOLD[:2])
    assert first_fit["tp"] == 1
    assert gate2._max_matched(ROWS[:2], GOLD[:2], "KCNQ1") == 2


def test_no_rows_or_no_reference_match_nothing():
    assert gate2._max_matched([], GOLD, "KCNQ1") == 0
    assert gate2._max_matched(ROWS, [], "KCNQ1") == 0
