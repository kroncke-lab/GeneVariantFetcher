"""A standalone corpus build honours the corpus settings in the repo ``.env``.

The external-storage refusal tells a fresh clone to set
``GVF_ALLOW_LOCAL_CORPUS=1`` in ``.env`` or to set ``GVF_CORPUS_DIR``; both
must work for ``scripts/build_source_corpus.py`` run on its own, not only as
gvf-run's corpus sync, which hands down an environment that already holds
``.env``.
"""

from __future__ import annotations

import pytest

import scripts.build_source_corpus as build_source_corpus
import utils.local_storage as local_storage
from utils import bootstrap

CORPUS_ENV = ("GVF_ALLOW_LOCAL_CORPUS", "GVF_CORPUS_DIR")


@pytest.fixture
def project_env(monkeypatch, tmp_path):
    """A fresh clone at ``tmp_path`` whose ``.env`` the next bootstrap loads."""
    monkeypatch.setattr(local_storage, "_ANCHORS", (tmp_path,))
    monkeypatch.setattr(build_source_corpus, "REPO", tmp_path)
    env_file = tmp_path / ".env"
    monkeypatch.setattr(bootstrap, "PROJECT_ENV_FILE", env_file)
    monkeypatch.setattr(bootstrap, "_BOOTSTRAPPED", False)
    for name in CORPUS_ENV:
        # Set, then delete: monkeypatch then removes what the bootstrap loads.
        monkeypatch.setenv(name, "")
        monkeypatch.delenv(name)
    return env_file


def _verify(monkeypatch, *args: str) -> int:
    monkeypatch.setattr("sys.argv", ["build_source_corpus.py", "--verify", *args])
    return build_source_corpus.main()


def test_the_local_corpus_opt_in_in_dot_env_reaches_the_guard(
    project_env, monkeypatch, tmp_path, capsys
):
    out = tmp_path / "corpus"
    assert _verify(monkeypatch, "--out", str(out)) == 2  # refused: no opt-in
    assert "GVF_ALLOW_LOCAL_CORPUS=1" in capsys.readouterr().err

    project_env.write_text("GVF_ALLOW_LOCAL_CORPUS=1\n", encoding="utf-8")
    monkeypatch.setattr(bootstrap, "_BOOTSTRAPPED", False)

    # Past the guard, --verify reports the missing manifest (exit 1).
    assert _verify(monkeypatch, "--out", str(out)) == 1
    assert "no MANIFEST.sha256" in capsys.readouterr().out
    assert not out.exists()


def test_gvf_corpus_dir_in_dot_env_is_the_default_output(
    project_env, monkeypatch, tmp_path, capsys
):
    elsewhere = tmp_path / "storage" / "corpus"
    elsewhere.mkdir(parents=True)
    (elsewhere / "MANIFEST.sha256").write_text(
        "# total_files 0\n# total_bytes 0\n", encoding="utf-8"
    )
    project_env.write_text(f"GVF_CORPUS_DIR={elsewhere}\n", encoding="utf-8")

    assert _verify(monkeypatch) == 0
    assert "VERIFY OK" in capsys.readouterr().out
