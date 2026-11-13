# Zero-cost measurements for the recall/precision plan (2026-10-17)

Dated evidence. No LLM calls, no new extraction, no lock opened, no gold
changed. Every number below is a replay over already-opened locks or their
traces. The plan these measurements serve is the corrected draft of the GCF
brief (`tmp/gvf_recall_plan_draft_20261016.md`, not yet in `TASKS.md`); the
brief's seven "lessons" were treated as hypotheses and tested here.

Locks read (all opened before this date): `20260824_aha_table_sourcebound_gold118`,
`20260902_false_zero_recovery_gold118` (same cohort, two locks),
`20260903_protocol_cont120_01_baseline`, `20260905_protocol_cont120_02_baseline`,
`20260905_protocol_cont120_03_baseline`, `20260907_protocol_cont120_04_baseline`,
`20260908_protocol_cont120_05_baseline`. Continuation tranches 06–11 and
`gold_120b` were not touched.

## 1. Where false negatives are lost (first missing stage)

`scripts/recall_audit/fn_root_cause.py --run-dir <lock>` on the five
continuation baselines; gold-118 from the 2026-09-04 diagnostic. Leaf = first
pipeline stage at which the gold row's notation disappears.

| Lock | FN | acquisition | unknown notation | condensing | model missed | parser / postprocess / projection | matcher | linkage |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| gold-118 (09-04) | 89 | 39 | 27 | 2 | 7 | 5 / 0 / 4 | 1 | 0 |
| cont120 01 | 121 | 71 | 40 | 0 | 8 | 0 / 0 / 1 | 0 | 1 |
| cont120 02 | 130 | 75 | 33 | 2 | 13 | 1 / 1 / 2 | 3 | 0 |
| cont120 03 | 186 | 46 | 45 | 70 | 21 | 1 / 0 / 0 | 3 | 0 |
| cont120 04 | 231 | 167 | 27 | 34 | 2 | 1 / 0 / 0 | 0 | 0 |
| cont120 05 | 158 | 84 | 57 | 0 | 15 | 2 / 0 / 0 | 0 | 0 |

Per-row TSVs: `tmp/plan_exec_20261017/fn_root_cause/<lock>/fn_root_cause.tsv`
(scratch; regenerate with the command above).

**The "condensing" rows are not the Tier 3 window.** "Condensing" means the
notation is in the staged run text but in no LLM request. Joining those 108
rows to the traces and extraction metadata:

| Where the condensing rows sit | Rows |
| --- | ---: |
| Papers that made at least one Tier 3 call (text outside the 60,000-char window) | **0** |
| Papers the deterministic table parser short-circuited (`model_used = deterministic-*`, no Tier 3 call) | 101 |
| Papers rejected whole by the nonhuman-ortholog scope gate | 5 |
| gold-118's two condensing rows: both on scope-excluded RYR2 30835254 | (2 of the 5) |

Corpus scale for the window question: 3,042 of 16,879 usable sources (18.0%)
exceed 60,000 bytes (`corpus/INDEX.json`, 2026-10-16), yet none of the
window-eligible gold rows on these locks fell outside what Tier 3 received.
Hypothesis 2 of the brief ("input caps silently cap recall") is **not
supported** on opened locks.

**The 101 short-circuit rows, decomposed (replay 2026-10-17).** Each row was
checked against the lock's own predictions, the current deterministic parser
(`scripts/replay_structured_tables.py` on the frozen source) and the regex
pre-scan (`utils/variant_scanner.scan_document_for_variants`), all with the
benchmark matcher. Scratch: `tmp/plan_exec_20261017/shortcircuit/summary.json`.

| Paper (lock) | Rows | What they are | Recoverable by any extraction change |
| --- | ---: | --- | --- |
| SCN5A 20129283 (cont120 03) | 63 | Per-testing-centre duplicate rows in the frozen answer key: all 41 distinct variants are already in the lock's predictions, the current parser emits them, the pre-scan finds them. The scorer's one-to-one pairing counts the extra gold copies as misses. Live gold consolidated exactly these rows on 2026-09-08; the frozen cont120 key did not. | **0** |
| RYR2 28404607 (cont120 04) | 30 | 26 gold rows whose variant is the literal string `IVS` (no identity to match), 3 cDNA deletions written as `2858_2860DEL` etc. (neither parser nor pre-scan produces that spelling), and G3946S, which the pre-scan finds but the fixed-width parser did not emit. | 1 (G3946S), 3 if the deletion spelling is bridged |
| RYR2 28237968 (cont120 03) | 5 | E1083K, E3716Q, G2866del, M3972I, T4630C: all five found by the pre-scan; the layout parser emitted 23 rows and skipped Tier 3. | 5 |
| KCNH2 19157587 (cont120 03) | 1 | Q738X: the lock made two Tier 3 attempts and accepted neither; no extraction file exists. Pre-scan finds it. | 1 |
| KCNQ1 19841300 (cont120 03) | 1 | `392INSW`, an insertion spelling outside the matcher and pre-scan. | 0 |
| RYR2 29925740 (cont120 04) | 1 | `EXON 3 DELETION`, structural; not string-searchable. | 0 |

So 89 of the 101 are gold conventions in the frozen key (duplicates and
`IVS` rows), 5 are notations the matcher cannot pair, and **7 rows on three
papers** are the real cost of skipping Tier 3 after a deterministic parse
(≤ 0.5% of the two locks' 1,612 gold rows). The earlier framing of 101 rows as
a short-circuit loss was wrong; this table replaces it.

**Tier 3 probe (paid, ≈ $0.9 by the locks' per-call proxies; 2026-10-17).**
The production `ExpertExtractor` was run once per staged frozen source
(`tmp/plan_exec_20261017/tier3_probe*/`, traces under `llm_traces/`; gold read
only after extraction, for the comparison). On the two RYR2 papers the
extractor short-circuited again exactly as the lock did, so a second run
forced the short-circuit to refuse (research-only monkeypatch) and sent them
through the router/Tier 3 path:

| Paper | Tier 3 result | Missed rows recovered | Note |
| --- | --- | ---: | --- |
| KCNH2 19157587 (full text, 7,505 chars) | 1 variant: Q738X / p.Q738* | 1 of 1 | the lock skipped it at the 500-char floor because the condensed text was 350 chars; 2 calls, 8.1k prompt tokens |
| RYR2 28237968 (forced; 137k chars) | 27 variants (lock 23); one new identity, G1886S | 0 of 5 | Tier 3 returned exactly 15,000 completion tokens: the Grok 4.3 output cap cut the answer. The five missed rows are in the pre-scan. |
| RYR2 28404607 (forced; 62k chars) | 264 variants, identical to the lock | 0 of 4 | the router/table path reproduced the same 264 rows; Tier 3 added nothing |

Forced-run usage: Tier 3 2 calls (45k prompt / 16k completion tokens), claim
verification 40 calls (105k / 26k). Answer to the question that motivated the
probe: running Tier 3 after the deterministic short-circuit recovers none of
the short-circuit rows; the one recovered row is the 500-char-floor case. The
cheap wins are to fall back to `FULL_CONTEXT` when the condensed text is under
the floor, and to carry unmatched pre-scan identities forward as
identity-only rows when the parser short-circuits; and 28237968 is a live
instance of the brief's output-cap lesson on a 137k-char paper.

A side finding from the same replay: on KCNQ1 19841300 the current
(uncommitted 2026-09-27) parser emits 51 identities such as `c.101355G>A`
and `c.161861G>A` because a header-less table's "nucleotide change" column
holds gene-relative genomic positions (`101352 G>A`) and the new paired-HGVS
logic labels them cDNA. The locked run (older parser) emitted protein
notation only. KCNQ1's coding sequence is ~2 kb, so every one of those cDNA
strings is wrong. This is a precision defect in the uncommitted table changes
and should be fixed before they are committed.

### Whole-paper scope gate, replayed with current code

Three papers lost all their gold rows to `nonhuman_target_gene_ortholog` (5
rows over the six locks). `pipeline/filters.names_nonhuman_ortholog` as of
today (after the 2026-09-24 syntax fixes):

| Paper | Gold rows | Gate today | What fires |
| --- | ---: | --- | --- |
| SCN5A 26187182 (cont120 04) | 2 | **passes** | nothing; the 09-24 fix already reinstates it |
| RYR2 30835254 (cont120 04, gold-118) | 1 | still rejects on body | "mouse Ryr2 cDNA" in a paper titled "…in mice induced by a mutation in ryanodine receptor 2" that also reports human P1124L carriers |
| KCNQ1 18464931 (cont120 02) | 1 | still rejects | "human genes KCNQ1 … in the rabbit heart" (transgenic rabbit) |

Mixed human/animal papers remain the documented open case; the cost is small.

## 2. The always-on phenotype guard: what each rule destroys versus kills

`scripts/phenotype_value_precision.py --run-dir <lock> --compare` now prints,
per rule, whether each cleared value equalled gold on a matched row (**exact
destroyed**), was a scored count error (**wrong killed**), or sat on an
unmatched prediction. The guard never touches identity; identity scores are
unchanged on every lock. JSON per lock in `guard_kills/`.

Affected field, before → after the guard:

| Lock | exact/supplied before | after | wrong before → after | exact destroyed | wrong killed |
| --- | ---: | ---: | ---: | ---: | ---: |
| gold-118 aha | 47/56 | 38/45 | 9 → 7 | 9 | 2 |
| gold-118 false-zero | 98/120 | 76/92 | 22 → 16 | 22 | 6 |
| cont120 01 | 64/88 | 51/60 | 24 → 9 | 13 | 15 |
| cont120 02 | 84/107 | 63/82 | 23 → 19 | 21 | 4 |
| cont120 03 | 107/134 | 79/95 | 27 → 16 | 28 | 11 |
| cont120 04 | 53/72 | 44/57 | 19 → 13 | 9 | 6 |
| cont120 05 | 50/62 | 44/53 | 12 → 9 | 6 | 3 |
| **sum (gold-118 counted twice)** | | | | **108** | **47** |

Unaffected field: 23 exact destroyed, 1 wrong killed over the same locks.

Per rule, summed over the seven locks (exact destroyed / wrong killed / on an
unmatched row):

| Rule | destroyed | killed | unmatched |
| --- | ---: | ---: | ---: |
| `affected:copied_carriers_onto_affected` | 65 | 20 | 6 |
| `affected:figure_copied_phenotype` | 37 | 15 | 4 |
| `unaffected:figure_copied_phenotype` | 14 | 0 | 4 |
| `affected:partition_does_not_close` | 2 | 10 | 0 |
| `affected:figure_incomplete_phenotype` | 0 | 2 | 0 |
| `affected:unsourced_zero_affected` | 4 | 0 | 2 |
| `unaffected:implied_unaffected_zero` | 7 | 1 | 0 |
| `unaffected:unsourced_zero_without_closed_cohort` | 2 | 0 | 0 |

Reading: `partition_does_not_close` and `figure_incomplete_phenotype` pay
for themselves. The two copy rules clear about three correct values for every
wrong one on every lock. "Exact" here means the cleared integer equalled the
gold integer on a matched row; it does not say the model had a source for it,
which is the contract's reason for the rule (`docs/EXTRACTION_CONTRACT.md`,
"Do not copy `carriers` onto `affected`"). The decision the brief asks for,
demote a rule whose cost exceeds its gain, is therefore a contract decision
for Brett, not a code fix; the gold-free alternative already on the table is the
2026-09-08 table-cohort projection, which re-supplies sourced values after the
guard clears copied ones. `docs/AFFECTED_UNAFFECTED_PRECISION.md` quoted the
field-scoped rules as destroying 0 exact rows on the gold-120 lock; on these
seven locks `unsourced_zero_affected` destroyed 4 and killed 0.

## 3. Output caps and transport (brief hypotheses 3 and 4)

`scripts/recall_audit/trace_output_caps.py` over every per-call trace
(`output_caps.md`, `output_caps.csv`).

| Stage (model, requested cap) | Calls per lock | Cap cut-offs per lock | Notes |
| --- | --- | --- | --- |
| Tier 3 extraction (grok-4.3, 15,000) | 113–140 | 1, 1, 2, 2, 0, 1, 1 | continuation call covers the rest; no paper lost |
| Table routing (Kimi-K2.6, 8,192) | 12–29 | 2, 4, 1, 3, 2, 0, 1 | every cut-off is an empty output (reasoning ate the cap); router falls back |
| Figure vision (gpt-5.6-sol, 4,096) | 130–209 | 1, 2, 2, 0, 3, 1, 1 | |
| Claim verification (gpt-5.6-sol, 2,500) | 76–234 | 1, 0, 0, 0, 0, 0, 0 | |

Transport: Tier 3 recorded 7, 0, 3, 12, 0, 11, 19 failed calls per lock, all
`litellm.RateLimitError` (Azure 429 on the Grok deployment). Every one was
retried successfully; no paper on any lock ended without a successful Tier 3
call. So the brief's transport lesson costs retries and wall-clock here, not
recall, and the fix is per-deployment pacing (the limiter is keyed by RPM
value, not deployment). No 11-minute drop and no byte-based guard exist in
these traces.

## 4. Figure vision: redundancy and value on the same calls

`scripts/recall_audit/trace_vision_redundancy.py --gold-root <answer key>`
(`vision_redundancy.json`, per-call CSVs). "Novel" = an identity no Tier 3
response for the same paper returned, judged with the benchmark matcher.

| Lock | Vision calls | Added no identity | Novel calls | Novel ids | Novel ids matching gold (papers) | Byte-identical re-reads | Input tokens (on no-identity calls) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| cont120 05 | 199 | 153 (77%) | 42 | 93 | 25 (7) | 6 | 199,006 (159,824) |
| cont120 03 | 192 | 157 (82%) | 31 | 59 | 23 (5) | 3 | 177,298 (145,870) |
| gold-118 false-zero | 206 | 173 (84%) | 28 | 80 | 49 (9) | 8 | 197,479 (172,445) |

The 2026-08-22 consult's 94% redundancy is 77–84% on these locks, and the
remaining calls recover 23–49 gold-matching identities per lock on 5–9
papers. A blanket text-yield gate would lose those; the duplicate-image skip
saves 1–7% of the vision input tokens now (the 19% re-read rate of August is
gone). Neither is a recall lever; the vision lane is a cost lever only through
a caption/pedigree-triaged gate, which still needs its own measurement.

## 5. Discovery coverage of the gold inventory

`scripts/recall_audit/discovery_gold_coverage.py` (120 E-utilities calls, no
LLM; `--offline` regenerates from the cached result sets) replays the
production query set for the 1,534 gold attempts in
`benchmarks/evaluation_tiers/mixed_gold/inventory.tsv`. Full table and methods:
`discovery_gold_coverage.md` / `.json`.

What production actually does (`gene_literature/discovery.py:174`,
`gene_literature/pubmed_client.py:71-77`): each query is sent with
`retmax=1500` and **no `sort`**, so E-utilities returns the 1,500 most recent
PMIDs per query; the union is then sorted as strings and cut at 1,500 again
(`discovery.py:188`, `:203`). The draft plan called this "relevance-ordered";
it is recency-ordered.

| Gene | Gold | Union of all queries | Found by union | Lexical 1,500 cut | Relevance 1,500 cut | Production path as wired |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| SCN5A | 757 | 2,409 | 82.0% | 81.0% | 65.8% | 79.0% |
| KCNQ1 | 305 | 2,418 | 93.8% | 73.4% | 86.2% | 82.3% |
| KCNH2 | 262 | 1,068 | 67.6% | 67.6% | 67.6% | 69.5% |
| RYR2 | 178 | 2,686 | 84.3% | 60.1% | 82.6% | 86.0% |
| BRCA1 | 10 | 18,921 | 100% | 40.0% | 30.0% | 50.0% |
| BRCA2 | 8 | 13,123 | 100% | 25.0% | 25.0% | 75.0% |
| MYBPC3 | 8 | 981 | 75.0% | 75.0% | 75.0% | 100% |
| APOE | 6 | 19,856 | 66.7% | 16.7% | 16.7% | 100% |
| **All** | 1,534 | | **82.3%** | 73.9% | 71.5% | **78.8%** |

Europe PMC as wired (bare gene query, ≤1,000 results) adds 1 gold PMID;
PubMind adds 38 (2.5%).

Reading:
- The ceiling is the query set, not the cut: 272 gold PMIDs (17.7%) are
  returned by no query at all. KCNH2's union is under the cap and still finds
  only 67.6%, which points at HERG / LQT2 papers that never say "KCNH2" in the
  title or abstract. **Caveat:** this replay passed no synonyms; `gvf-run`
  does (`pipeline/steps.py:623` feeds `synonym_finder` output into discovery),
  so the production ceiling is higher than 82.3% by an amount not yet
  measured. Rerun with the synonyms `automatic_synonym_selection` resolves
  before acting on the 272.
- Within the ceiling, the 1,500 cut costs 128 gold papers (8.4 points),
  concentrated in KCNQ1 (62) and RYR2 (43). A relevance-ordered cut is not the
  fix: it is worse than the lexical cut on SCN5A because string order happens
  to front-load the 1999–2009 PMIDs where SCN5A gold lives. The fix is to page
  through every hit (the four cardiac unions are 1,000–2,700 PMIDs) and apply
  Tier 1/2 to all of them, which is a $0 discovery arm.

## 6. Routing prerequisite landed

`utils/llm_utils.py` now routes `grok-4.7` (32,000-token output policy,
accepts `minimal`) and `gpt-6.1-sol` (64,000; `none`/`minimal` map to `low`)
with explicit token-limit rows and reasoning-effort allow-list entries;
before this, `grok-4.7` fell to the generic 15,000 Grok cap and `gpt-6.1-sol`
to the 4,000-token unknown-model default. Tests:
`tests/unit/test_llm_token_limits.py`. Neither model has a scored GVF arm.

## What this changes in the plan's order

1. Acquisition stays first (46–167 of the FN rows on every lock).
2. The deterministic short-circuit costs 7 gold rows on three papers across
   two locks, not 101 (see the decomposition above). Feeding unmatched
   pre-scan hits through Tier 3 on short-circuited papers is a small, cheap
   win, not a lever; the frozen cont120 answer key's per-centre duplicates
   and `IVS` rows are a gold-convention ceiling that no extraction change can
   move. Fix the 19841300 genomic-as-cDNA defect before committing the
   2026-09-27 parser changes.
3. The guard's two copy rules are a contract decision for Brett: on opened
   locks they destroy ~3 correct values per wrong one; the contract keeps them
   for source-grounding reasons.
4. Output caps, transport and the Tier 3 window are not recall levers here.
5. Vision is a cost lever only with a triaged gate; gold-matching novel ids
   are too many for a blanket skip.
6. Discovery: remove the 1,500-per-source cut (page through all hits) and
   measure the synonym ceiling before any new source is added; Europe PMC as
   wired is worthless and a relevance sort would make things worse.
