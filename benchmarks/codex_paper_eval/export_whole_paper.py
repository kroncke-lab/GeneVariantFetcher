"""Verify one saved V3 Azure reader response and export every trusted variant offline."""

import argparse
import json
import os
import re
import tempfile
from pathlib import Path

# The adapter imports LiteLLM indirectly. Even its price catalog is local in this replay.
os.environ.setdefault("LITELLM_LOCAL_MODEL_COST_MAP", "True")

from pipeline.whole_paper_adapter import adapt_whole_paper_result, load_and_gate_gene
from utils.gene_metadata import default_variantfeatures_db_path
from utils.local_storage import recorded_storage_path

from .structured_azure import FORMAT_V3
from .whole_paper import REPO, requested_disease
from .whole_paper_azure import checked_resume, render_reader_prompt, save, sha


def replay_trusted_paper(
    paper: dict, reader_run: Path, work_dir: Path, *, vf_db: Path | None = None
) -> tuple[dict, dict, dict]:
    """Return the receipt-verified reader result, adapter audit and fresh gated DB projection."""
    gene, pmid = paper["gene"], str(paper["pmid"])
    if not re.fullmatch(r"[A-Z0-9][A-Z0-9.-]*", gene) or not re.fullmatch(
        r"[0-9]+", pmid
    ):
        raise ValueError("Expected a gene symbol and numeric PMID")
    source = recorded_storage_path(REPO / paper["source"])
    packet = source.read_bytes()
    source_hash = sha(packet)
    if source_hash != paper["source_sha256"]:
        raise ValueError(f"{pmid}: packet differs from the manifest")
    saved = reader_run / f"{pmid}.json"
    result = json.loads(saved.read_bytes())
    binding = result["request_binding"]
    disease = requested_disease(paper, "v3", binding.get("target_disease"))
    typed = "wire_schema_sha256" in binding
    if typed and binding["wire_schema_sha256"] != sha(
        json.dumps(FORMAT_V3, sort_keys=True).encode()
    ):
        raise ValueError(f"{pmid}: structured schema differs from the request")
    prompt = render_reader_prompt(
        gene,
        pmid,
        source,
        packet,
        prompt_version="v3",
        target_disease=disease,
        structured_output=typed,
    )
    if (
        result.get("provider") != "azure_openai_responses"
        or not result.get("response_id")
        or binding.get("source_sha256") != source_hash
        or binding.get("prompt_version") != "v3"
        or binding.get("target_disease") != disease
        or binding.get("prompt_sha256") != sha(prompt.encode())
        or (
            "prompt_sha256" in paper
            and binding["prompt_sha256"] != paper["prompt_sha256"]
        )
    ):
        raise ValueError(
            f"{pmid}: result does not match this V3 request, source and target disease"
        )
    checked_resume(
        saved,
        reader_run / "receipts" / pmid,
        binding,
        gene,
        pmid,
        prompt_version="v3",
        saved=result,
    )
    vf = vf_db if vf_db is not None else default_variantfeatures_db_path()
    if vf is None or not vf.is_file():
        raise ValueError(
            "A local VariantFeatures database is required for trusted export"
        )
    doc, audit = adapt_whole_paper_result(
        result, source_path=source, source_bytes=packet, disease=disease
    )
    work_dir.mkdir(parents=True, exist_ok=True)
    fresh = Path(tempfile.mkdtemp(prefix=f"{gene}-{pmid}-", dir=work_dir))
    # The adapter's in-memory evidence attestation authorizes phenotype persistence.
    gated = load_and_gate_gene(gene, [doc], fresh, vf_db=vf)
    if (
        not gated["idempotency"]["idempotent"]
        or not gated["trust_audit"]["all_masked_have_rules"]
    ):
        raise ValueError(f"{pmid}: failed gate integrity checks in {fresh}")
    return result, audit, gated


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("reader_run", type=Path)
    parser.add_argument("export_dir", type=Path)
    parser.add_argument("--pmid", help="Select the paper in a multi-paper manifest")
    parser.add_argument(
        "--vf-db", type=Path, help="Override the configured VariantFeatures database"
    )
    args = parser.parse_args()
    papers = json.loads(args.manifest.read_bytes())["papers"]
    selected = [p for p in papers if args.pmid is None or str(p["pmid"]) == args.pmid]
    if len(selected) != 1:
        parser.error(
            "select exactly one manifest paper; pass --pmid for a multi-paper manifest"
        )
    result, audit, gated = replay_trusted_paper(
        selected[0], args.reader_run, args.export_dir, vf_db=args.vf_db
    )
    pmid = result["pmid"]
    dest = gated["db_path"].parent / "trusted.json"
    save(
        dest,
        {
            "gene": result["gene"],
            "pmid": pmid,
            "model": result["model"],
            "response_id": result["response_id"],
            "request_binding": result["request_binding"],
            "variants": gated["post_trust_rows"][pmid],
            "adapter_audit": audit,
            "trust_audit": gated["trust_audit"],
        },
    )
    print(dest)


if __name__ == "__main__":
    main()
