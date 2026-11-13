Here is practical design advice based entirely on your general visual reference and text brief.

### 1. Three Highest-Impact Changes for a Reference-Matched Figure
*   **Establish the Visual Anchor:** Force the **EXTRACT** card to be at least 1.5x wider and slightly taller than the others. This provides the necessary negative space for its nested routing blocks and dashed pills, preventing it from looking like a cluttered outlier among the simpler steps.
*   **Contrast the Feedback Loop:** Render the primary forward flow in cohesive navy/blue tones, but make the **TRUST → ACQUIRE** recovery loop a bold, dashed orange line. This stark contrast instantly communicates the system's self-correcting architecture without requiring extra text.
*   **Isolate Cross-Cutting Concerns:** Anchor the bottom of the canvas with a single, slim, rounded horizontal footer spanning the full width. This cleanly separates overarching architectural principles (prompts, model roster, evaluation) from the linear pipeline steps.

### 2. Exact Card & Footer Copy (113 words)

**DISCOVER**
Target gene & disease
Find literature

**TRIAGE**
Screen relevance *(GPT-5.6 Luna)*

**ACQUIRE**
Fetch full text, tables, figures, supplements

**EXTRACT**
**Route tables:** Parser & Kimi K2.6
**Extract text & counts:** Grok 4.3 → JSON
**Vision & Risk QA:** GPT-5.6 Sol
**Rules:** Null if unknown; require source for zero

**TRUST**
Validate identities, count units & provenance
Execute bounded retry/repair

**DELIVER**
Trusted variant database

*(Orange Dashed Loop: TRUST → ACQUIRE)*
Recover source + re-extract

**FOOTER**
**Prompts:** Shared system rules + paper-specific evidence
**Models:** Replaceable task-specific roster
**Evaluation:** Identity P/R, Count accuracy, Time/Cost
**Review:** Independent human adjudication on frozen set

### 3. One Easy Visual Mistake to Avoid
**Uniform Typography Sizing:** Do not make the model names (e.g., Grok 4.3) the same size, weight, or color as their functional roles (e.g., *Extract text & counts*). Because the models are a replaceable roster, they must be visually subordinate (e.g., smaller, italicized, or lighter gray) so the pipeline's logic remains the focal point if the models change.

***

*Tool Status Note:* My current session explicitly exposes an image-generation tool (`generate_image`). However, following your strict instructions, I am providing text-only advice and have not called any tools to produce an image.
