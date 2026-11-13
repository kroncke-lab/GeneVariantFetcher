# Reference-matched figure consultations — September 26, 2026

The user explicitly requested Claude, Grok and Gemini help with the supplied
workflow image. All three returned design advice. No papers, patient data or
benchmark outcomes were sent; this was an artwork consultation.

| Reviewer | Confirmed input and result |
| --- | --- |
| [Claude](claude_critique.md) | Claude Opus 5 (`claude-opus-5`) received the actual reference PNG and the diagram brief. Successful critique; tools and web disabled. |
| [Grok](grok_critique.md) | `grok-4.7-build-fast` received a faithful description and compact diagram brief. Successful critique; tools and web disabled. |
| [Gemini](gemini_critique.md) | Gemini via Agy, backend-confirmed Gemini 3.1 Pro (High), received the reference description and diagram brief. Successful critique and SVG generation using existing authentication. |

Applied the shared recommendations: retain the six-card layout and wider Extract
panel; keep the orange source-recovery loop; explicitly identify extraction
targets and unknown-versus-zero semantics; make models replaceable; use the footer
for the prompt recipe, performance and human review. Proposed validation remains
labeled as a plan.

We did not adopt unsupported advice to turn all adjudications into training
examples, require every recovered source to receive human review, call every
database output trusted, or use the same visual marking for conditional and
unvalidated routes. Count coverage remains alongside count error.

Gemini generated [a complete SVG](gemini_original.svg) from the approved generic
reference description; it did not invoke a native raster image generator.
The [reviewed alternative](../extraction_protocol_gemini.svg) preserves that
composition with local corrections: the Sol vision pill no longer overlaps the
table section; model labels and roles match the resolved route; table handling
does not imply a mandatory parser-then-Kimi sequence; output is described as
variant evidence; human review is optional; and future validation is labeled as
a plan. Its [PNG](../extraction_protocol_gemini.png) was rendered locally and
visually checked. The unmodified Gemini SVG is retained for provenance.

The [effective-model snapshot](effective_models.json) contains only allowlisted
model/feature settings. The full local CLI receipts remain under
`tmp/extraction_protocol_reference_20260926/`; the original image and native SVG
are unchanged.
