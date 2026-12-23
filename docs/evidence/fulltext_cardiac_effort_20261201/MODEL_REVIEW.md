# Independent model consultations

All three reviewers used a local CLI in the repository with a read-only brief. The brief named the source readers, table router, extraction contract and the preceding aggregate results. Their role was to propose changes and assess the design. Their answers did not supply gold labels or serve as extraction results. [Review instructions](review_brief.md) · [CLI usage and response hashes](review_receipts.json).

| Reviewer | Highest accepted setting | Advice carried into the experiment |
|---|---|---|
| Claude Fable 5.2 | Claude CLI, `claude-fable-5-2`, max | Show prices for all attempts and on equal cache assumptions, since retries and cache writes materially affect the prior totals. Compare the cheap repo on the new 50 and inspect whether a single compendium drives the aggregate. |
| Grok 4.7 | Grok CLI, `grok-4.7`, xhigh. The receipt labels usage `grok-4.7-build`. | Test the punctuation-free gene captions and include a wrong-gene negative control. Keep a schema failure or an oversized packet visible in the original paper denominator. |
| Gemini Neon | Antigravity CLI, `gemini-4-neon`, xhigh. The CLI reported that xhigh was its maximum. | Audit serialized supplement content and image files before sending a paper. Use the same prompt bytes on historical and new panels, and limit conclusions about gene scope to the four tested cardiac genes. |

Claude and Gemini also proposed a repo-first pipeline with selective Astra escalation. Grok proposed qualifying the cheapest standalone effort against the observed max on each panel. Those are separate deployment choices. The present comparison measures standalone models, a prospectively repaired repo run and a secondary, source-only selection rule. A combined repo-to-Astra fallthrough with a common trust gate needs its own measured run. The standalone Azure output has undergone schema and source-binding checks. The repo result also passes the repo’s trust and identity processing.

The 100 earlier max results passed the source/prompt binding checks. The third panel has zero overlap with those 100, but 24 of its PMIDs also appeared in an older, separately opened development registry. The analogous counts on the first and second panels were 27 and 21. The analysis includes the remaining 26 third-panel papers separately. [Historical registry membership](registry_overlap.tsv).

## Review of section trimming

Claude and Grok independently supported removing structurally recognized reference entries, isolated publisher navigation, repeated supplemental payloads and exterior table-cell padding. Both emphasized preserving caption, header, unit and footnote context. Claude pointed out that a large headline token saving may belong to one unusual packet, and that a single generation per arm confounds prompt changes with ordinary model variability. Grok emphasized reading through the next section boundary so a bibliography above a supplemental table cannot hide the table. We checked all previously registered witness lines after applying the source-only transformation. The experiment measures both that particular paired generation and the input-token reduction. Only the latter is deterministic. [Trimming brief](trim_review_brief.md) · [Frozen trimming rules](TRIM_PROTOCOL.md)

## Review of image requests

| Reviewer | Recommendation |
|---|---|
| Claude Fable 5.2 max | Give every captioned item an explicit request or skip decision. Keep image inventory and clinical-evidence verification separate. A pedigree needs a person roster, a target-gene genotype legend and an independently defined phenotype. |
| Grok 4.7 xhigh | Ask for a specific field or unresolved identity, match it to an exact local asset and frame the question before opening it. Functional graphics and frequency plots alone cannot establish numbers of tested people. |
| Gemini Neon xhigh | Combine model requests with deterministic pedigree/graphical-table triggers. Audit skipped originals, including panels with generic captions. Transcribe graphical tables into the table parser and keep patient-level roster reconciliation for pedigrees. |

Grok favored a stronger deterministic veto on plot and ECG types. A mixed figure can contain an informative pedigree and an ECG; our proposed routing makes that decision at panel level. The pilot measured the selector, deterministic override and the image itself separately. Its source-linked pedigree discrepancy is a concrete case for retaining both readings during adjudication. The benchmark has clinical gold for a prespecified variant in each paper. It does not have independent human necessity labels for every image request. [Figure brief](figure_review_brief.md) · [Pilot results and design](FIGURES.md)
