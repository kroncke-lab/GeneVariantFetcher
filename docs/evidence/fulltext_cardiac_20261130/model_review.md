# Model reviews and follow-through

All three reviewers received the experimental design. The extraction agents received source-only paper packets. The scorer uses the lab's prior annotations.

| Reviewer | Effort requested and used | Findings that changed the work |
| --- | --- | --- |
| Claude Fable 5.2, Claude Code | `max`, confirmed model usage `claude-fable-5-2` | Count abstentions require both coverage and matched-count MAE. Cohort reuse limits conclusions about generalization. Image routing needs the running text and BRCA2 needs disease-appropriate instructions. |
| Grok 4.7 CLI | `max` rejected. Used `xhigh`, the highest option in the CLI. Usage reported `grok-4.7-build`. | Verify unique PMIDs, source identity, and source bytes actually passed to the reader. A model name alone does not establish reasoning effort. |
| Gemini 4 Neon, Antigravity CLI | `max` rejected. Selected `gemini-4-neon` at `xhigh`, its highest listed effort. | Test loss of tables in JATS floats and validate the response from each provider. Track count coverage, source changes and cases lacking reference adjudication. |

The team checked the JATS finding on the public XML for PMID 26746457. The previous converter lost all 40 physical table rows under the article's floats group and three table footnotes. The repaired converter recovered those rows and footnotes. The Word fallback also preserves clinical table cells between their surrounding paragraphs. A separate source-recovery experiment uses the recovered 13-table Word supplement for the same paper. These are two distinct input changes.

Both whole-paper clients now share the prompt renderer and response parser. The Azure client records the source and prompt hashes, requested effort, actual model, raw response, usage and completion status. The routed benchmark sends running text with figure inputs. Its affected-count prompt now uses the paper's target disease across genes.

Reviewers also suggested repeated model runs and stratified adjudication of unmatched predictions. The results in this series describe prior-project regression papers and reference agreement. A source-located positive-only endpoint measures recovery of its predefined targets. Estimating absolute clinical precision for every other output requires further human adjudication.

Claude's follow-up inspection of the scorer and Azure client identified three reproducibility issues. The release requires a complete roster for each reported arm and preserves the reference rows and target counts missing from an explicitly partial run. The count results distinguish missing identities, blank counts and contradictory values. Paired comparisons use the same supplied cells. The source and prompt audit checks the served model, effort, source bytes, output cap and attempts per PMID, including incomplete provider responses.
