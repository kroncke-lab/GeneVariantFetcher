"""The two experimental arms differ only by a field evidence check."""

from pathlib import Path

import pytest

from benchmarks.codex_paper_eval import (
    structured_azure,
    whole_paper as wp,
    whole_paper_azure as azure,
)


@pytest.mark.parametrize("typed", [True, False])
def test_matched_instructions(typed):
    def render(version):
        return azure.render_reader_prompt(
            "KCNH2",
            "1234",
            Path("1234_FULL_CONTEXT.md"),
            b"Unmodified packet",
            prompt_version=version,
            structured_output=typed,
            contract="test",
        )

    control = render("v2_scoped")
    check = render("v2_evidence")
    assert check.count(wp._EVIDENCE_CHECK) == 1
    assert check.replace(wp._EVIDENCE_CHECK, "") == control
    assert control.count("Unmodified packet") == 1
    assert "Do not subtract" in control
    assert "Case-control and healthy-control arms:" not in control
    assert "Patient variant named without a count:" in control
    assert "Case-control and healthy-control arms:" in render("v2_clinical_patient")
    assert (
        structured_azure.FORMATS["v2_scoped"] is structured_azure.FORMATS["v2_evidence"]
    )


def test_no_silent_disease_scope():
    with pytest.raises(ValueError, match="Unsupported gene"):
        wp.render_prompt(
            "TEST", "1234", Path("paper.md"), b"article", prompt_version="v2_scoped"
        )
