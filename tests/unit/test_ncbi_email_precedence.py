"""NCBI_EMAIL wins over its ENTREZ_EMAIL alias wherever recovery reads it.

gvf-run sets NCBI_EMAIL from --email; a leftover ENTREZ_EMAIL in a shell or
.env must not replace that address inside the paywall-recovery subprocess.
"""

from __future__ import annotations

import pytest

from harvesting import paywall_session
from scripts import fetch_paywalled


@pytest.mark.parametrize(
    "reader", [paywall_session._ncbi_email, fetch_paywalled._ncbi_email]
)
def test_ncbi_email_takes_precedence_over_entrez_alias(monkeypatch, reader):
    monkeypatch.setenv("NCBI_EMAIL", "run@lab.example")
    monkeypatch.setenv("ENTREZ_EMAIL", "stale@old.example")
    assert reader() == "run@lab.example"


@pytest.mark.parametrize(
    "reader", [paywall_session._ncbi_email, fetch_paywalled._ncbi_email]
)
def test_entrez_alias_is_used_when_ncbi_email_is_unset(monkeypatch, reader):
    monkeypatch.delenv("NCBI_EMAIL", raising=False)
    monkeypatch.setenv("ENTREZ_EMAIL", "alias@lab.example")
    assert reader() == "alias@lab.example"
