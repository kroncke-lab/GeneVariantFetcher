1. Keep six cards, the blue Extract card, and the table-to-text fallback. Add only this line under Extract: **Gene + source + rules → structured JSON.**

2. On Trust, add one line: **Counts need evidence; unknown ≠ 0.** Leave the orange loop as **Missing source: recover + re-extract.** Do not add a second loop.

3. Mark validation as proposed. Do not imply a finished human study or a second text model.

4. Shortest prompt/eval copy: **Gene + source + rules → JSON. Evidence or unknown; unknown ≠ 0. Proposed: ID P/R, count error/coverage, time/cost → curator adjudication → freeze source, prompts, models → unseen-paper test.**

5. Footer, three columns:

**Legend:** Solid arrows = handoff. Orange dash = recover. Small dashes = optional QA.

**Route (start; replaceable):** Luna 5.6 triage · Kimi K2.6 tables · Grok 4.3 text (no second model) · Sol 5.6 vision/claims.

**Eval (proposed):** ID P/R · count error/coverage · time/cost. Curator adjudicates, then freeze and test on unseen papers.
