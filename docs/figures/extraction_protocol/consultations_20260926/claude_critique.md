**Highest-value changes**

1. **Card 04 lacks extraction targets.** Add one line under the heading naming the fields: variant (HGVS/protein), phenotype, counts, provenance quote + locator. Currently "Read variants + counts" understates scope.
2. **Mark model names as replaceable.** Add a small "v-pinned defaults — swappable per stage" tag near the model route column, and set labels in italic/mono so they read as config, not architecture.
3. **Unknown counts.** In card 05 change "quarantine suspect counts" to "unknown ≠ zero — counts stay null." This is a correctness rule, not a caveat.
4. **Distinguish proposed from live.** Give any unvalidated route a dashed outline matching the orange loop, so the legend's "only when needed" also reads "not yet validated."
5. **Retire the third footer column** ("Not in effective GVF-run") — it documents absence and dates quickly.

**Footer replacement**

*Prompt contract:* Fixed JSON schema per stage; one variant per row; every field carries a source quote + page/table locator; missing = null, never inferred.

*Evaluation:* Scored against a held-out hand-curated set — precision, recall, and quote-fidelity per field. Route changes require a rerun.

*Human review:* Low-confidence rows, count conflicts, and all recovered sources go to adjudication; decisions write back as labeled training cases.
