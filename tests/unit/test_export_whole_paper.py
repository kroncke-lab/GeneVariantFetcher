import json

import pytest

from benchmarks.codex_paper_eval import export_whole_paper as export
from benchmarks.codex_paper_eval.whole_paper_azure import (
    render_reader_prompt,
    save,
    sha,
)


@pytest.mark.parametrize("disease", ["Long QT syndrome", None])
def test_replay_verifies_minimal_manifest_against_original_request(
    tmp_path, monkeypatch, disease
):
    source = tmp_path / "paper.md"
    source.write_text("This paper has no variant observations.")
    packet = source.read_bytes()
    gene, pmid = "KCNQ1", "123"
    paper = {
        "gene": gene,
        "pmid": pmid,
        "source": str(source),
        "source_sha256": sha(packet),
    }
    prompt = render_reader_prompt(
        gene, pmid, source, packet, prompt_version="v3", target_disease=disease
    )
    binding = {
        "source_sha256": sha(packet),
        "prompt_sha256": sha(prompt.encode()),
        "prompt_version": "v3",
        "requested_model": "test-model",
        "reasoning_effort": "max",
    }
    if disease:
        binding["target_disease"] = disease
    payload = {
        "gene": gene,
        "pmid": pmid,
        "variants": [],
        "study_design": "case_series",
        "ascertainment": "proband_referral",
    }
    result = {
        **payload,
        "model": "test-model",
        "provider": "azure_openai_responses",
        "request_binding": binding,
        "response_id": "test-response",
        "usage": {},
    }
    save(tmp_path / "123.json", result)
    attempt = tmp_path / "receipts" / pmid / "attempt-1"
    attempt.mkdir(parents=True)
    save(attempt / "request.json", binding)
    save(
        attempt / "response.json",
        {
            "id": "test-response",
            "status": "completed",
            "model": "test-model",
            "reasoning": {"effort": "max"},
            "usage": {},
            "output": [
                {
                    "type": "message",
                    "content": [{"type": "output_text", "text": json.dumps(payload)}],
                }
            ],
        },
    )
    vf = tmp_path / "vf.db"
    vf.touch()
    work = tmp_path / "export"
    visited = []

    def gate(gene, docs, fresh, *, vf_db):
        assert vf_db == vf and gene == "KCNQ1"
        assert docs[0].phenotype_evidence_sha256
        assert fresh.is_dir() and fresh.parent == work and fresh not in visited
        visited.append(fresh)
        return {
            "idempotency": {"idempotent": True},
            "trust_audit": {"all_masked_have_rules": True},
        }

    monkeypatch.setattr(export, "load_and_gate_gene", gate)
    for _ in range(2):
        saved, _, _ = export.replay_trusted_paper(paper, tmp_path, work, vf_db=vf)
        assert saved["request_binding"].get("target_disease") == disease
    with pytest.raises(ValueError, match="does not match"):
        export.replay_trusted_paper(
            {**paper, "prompt_sha256": "wrong"}, tmp_path, work, vf_db=vf
        )
    save(tmp_path / "123.json", {**result, "study_design": "other"})
    with pytest.raises(ValueError, match="differs from its completed response"):
        export.replay_trusted_paper(paper, tmp_path, work, vf_db=vf)
    assert len(visited) == 2
