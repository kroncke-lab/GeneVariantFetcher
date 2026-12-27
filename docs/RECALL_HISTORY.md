# GVF Recall History

**Append-only.** This file is the durable, chronological record of recall
benchmarks and the changes that moved them. Add new dated entries at the **top of
the Timeline**; never delete or rewrite past entries (correct a past number only
by adding a new entry that supersedes it, with a note). Live/working status lives
in [`RECALL_STATUS.md`](RECALL_STATUS.md) (the single source of truth for the
*current* numbers) and the re-run procedure in
[`RECALL_REFRESH_RUNBOOK.md`](RECALL_REFRESH_RUNBOOK.md); this file is the *history*.

Grant target: **90% unique-variant recall**, submission **October 2026**.
Validation surface: four cardiac genes **KCNH2 / KCNQ1 / SCN5A / RYR2**
(gold standards in `gene_variant_fetcher_gold_standard/normalized/`). All
recall numbers below are **figures-skipped, DB-observed** scoring via
`scripts/run_recall_suite.py` unless noted, and depend on the Vanderbilt
Elsevier insttoken.

## 2026-12-27 — Cardiac holdout frozen

The [fixed partition](../benchmarks/carrier_holdout/README.md) reserves 993 of
18,552 paper–variant carrier observations across 286 articles. All had prior
reader exposure. Future development scores exclude this set. Historical full-panel
scores are unchanged. No held-out performance was measured at assignment.

## 2026-12-20 — Dated reader projection analysis

The [reader case-table study](evidence/reader_table_cohort_projection_20261220/README.md)
and [protocol ledger](PROTOCOL_CHANGELOG.md) document the earlier replay.
Keep its results with its own cohort and scorer.

## 2026-12-15 — Offline four-gene reader replay

The saved December v1 answers cover 100 jobs. Four short or access-page jobs
and the retracted KCNQ1 paper (PMID 30758498) are outside the 95-job comparison.
With today's exporter and matcher applied to the earlier database, the December
15 repair database and a fresh offline import, reference identities matched
1,765, 1,791 and 1,791 times out of 2,293. Both outcome counts agreed with the
provisional reference on 8 of 1,904 eligible rows in each version. The prior
headline used a different matcher. This comparison holds it fixed and cannot
attribute changes to a new reader. The 92 publications form an enriched sample.

Local evidence lives in `results/gvf_execution_readiness_20261215/endpoint/`.
The canonical recall suite and historical figure strata are unchanged.

## 2026-09-27 — BRCA2 shared source-table repairs (no new gold score)

Replayed cached source after repairing spreadsheet headers, structured overflow,
transcript/paired identities and supplementary captions. Dorling S7 yields 12
BRCA2 identities with 43 cases and 4 controls; S16 yields 1,222 identities with
training/final views kept separate and missing final counts preserved. GEMO
carrier-only rows and GCK/LDLR assay negative controls are separately audited.
Source adjudication and design-aware association tools produce new artifacts;
historical databases, gold, figures and gnomAD handling remain unchanged. These
are source-recovery measurements, not recall or precision scores. See the
[repair evidence](evidence/brca2_repairs_20260927/README.md).

## 2026-09-08 — SCN5A gold adjudications applied (20129283 per-centre rows, 30059973 phenotype)

With Brett's approval, 301 SCN5A gold rows received `gold_v2_*` adjudications:
Kapplinger 20129283's one-row-per-centre split collapsed to the printed Table 4
count (47 consolidated, 69 excluded duplicates), and Baruteau 30059973's
ascertainment-copied affected values replaced by the paper's Table 14 split for
12 variants and explicit nulls for 173. Duplicate gold rows had capped identity
recall at 98.1%; the ceiling is now 99.1%. Re-scoring the opened cont120_02/03
locks against the adjudicated gold: cardiac identity FN 289 -> 220, carrier
wrongs 89 -> 48, the projection's new affected values 458 exact / 0 wrong,
positive-gold affected exact recovery 661 / 1,049 (63.0%). Locked tranche
scores are unchanged (frozen answer key).
[Record](evidence/phenotype_supply_20260908/item1_gold_adjudication/ADJUDICATIONS_20260908.md).

## 2026-09-08 — title-ascertainment tier, gold adjudication tables, manual acquisition worklist

A paper title that binds a people noun to a disease now certifies count tables
whose caption names no other cohort and one-mutation-per-proband catalogues
with no clinical columns; continuation headings resolve to the first printed
caption and the fixed-width clinical mutation parser labels implicit
one-proband rows as such. Zero-LLM replay on the opened cont120_02/03 locks:
cardiac positive-gold affected exact recovery 567 → 615 of 1,118 (50.7% →
55.0%), +48 exact / 0 wrong, all SCN5A 28341781; nothing else moves. The
sentence-level paper tier stays off after a cardiac archive smoke showed it
firing on a footnote and on a drug-challenge cohort with a real split. Curator
tables for the SCN5A 20129283 per-centre rows and the 30059973 ECG-negative
carriers were drafted, not applied. A ranked 250-paper manual-acquisition
worklist covers 91% of the gold rows behind the acquisition ceiling. Tranche
05 opened and scored as one live arm of current main ($7.07): identity
297 / 145 / 158 (recall 65.3%, precision 67.2%), cardiac four 270 / 141 / 157;
the projection lane classified no table because the tranche holds no
deterministic count table, so the within-arm ablation is identical off and on,
the second null with a reason in a row. Tranche 04's never-run candidate slot
was closed by an append-only ledger event so 05 could open in order.
[Evidence](evidence/phenotype_supply_20260908/README.md).

## 2026-09-07 — adversarial phenotype safety and fast-path coverage

Selected-count-header exclusions, table-local disease context for patient/proband
columns, source-unique captions and cached lookup prevent unsupported cohort
projection. Deterministic/router outputs now expose diagnostic-only field
coverage. The 30059973 path has 185 carrier-bearing variant rows, not an
identity-only result; its other tables have incompatible phenotype endpoints.
Free replay preserves the prior 567/1,118 versus 203/1,118 exact positive affected
values on the opened cardiac calibration rows, with 364 newly exact and 46
newly wrong values. New-value precision 88.78% does not pass 90%; no new headline
or holdout was opened. A broad archive sweep prevents projection of 263 variant
rows from the 40875405 literature review. [Evidence and reviewer dispositions](evidence/fastpath_20260907/README.md).

## 2026-09-07 — table-cohort projection and pre-push verification

The deterministic table-cohort lane projects a per-variant people count onto
the phenotype class named by its table, with code-owned provenance. On opened
continuation candidates 02 and 03, a zero-LLM replay raises cardiac-four
positive-gold affected exact recovery from 203 to 567 of 1,118 rows; identity,
carrier and unaffected scores remain unchanged. The 46 additional supplied
affected disagreements all occur on SCN5A 20129283; reference granularity and
individual count discrepancies remain curator work. The separately opened
tranche-04 baseline arm classifies no eligible table and supplies no confirmation
of this lane's benefit. These are dated diagnostics, not a replacement headline.

Pre-push verification reproduces both replay results, checks the 15 pinned
tranche-04 input/status/trace-manifest hashes, and corrects control-table
exclusion bypasses and bare-label inline-caption resolution. Replay now restores
audited prior counts and uses the scorer's actual reference assignment for its
row audit. The original historical row-audit totals are superseded by the
[review addendum](evidence/table_cohort_phenotype_20260907/README.md#9-pre-push-verification-and-corrections).
No new extraction calls, reference edits or tranche consumption accompany review.
Existing [canonical figure](figures/evaluated_phenotype_counts/phenotype_count_recovery_stratified.png)
and [membership](figures/evaluated_phenotype_counts/phenotype_count_recovery_stratified.json)
remain prior evaluated-arm evidence; tranche 04 has its own
[companion](../benchmarks/codex_paper_eval/runs/20260907_protocol_cont120_04_baseline/figures/gold_difference.png).

## 2026-09-06 — Astra routine-inclusion decision

An additional opened eight-paper component panel compares independent Grok 4.6
first/repeat calls with Astra low under the same 180-second strict-schema
package. All 24 outputs lock before inspection: Astra returns 7/8, Grok 2/8 and
3/8. Nine apparent Astra-only numeric answers arise on timed-out Grok papers.
A retained Grok 4.3 baseline audit finds six already present, including one
interpretive affected value, and three answers to a different cohort/endpoint.
The only literal-validator accepted Astra value also already exists.

A separately frozen post-hoc cheaper-reader package covers all eight papers,
with inline schema, JSON-object output, 8,192 cap and 1,200-second timeout.
All eight responses lock before inspection and match 24 numeric plus 19 null
references. The 42-query sensitivity excluding the interpretive abstract field
passes numeric and mechanical provenance checks throughout. Grok recovers all
nine prior Astra-only numbers; an Astra overlay adds no raw or accepted count.
The same seven completed/known-use papers cost $0.088746 Grok versus $0.480560
Astra (5.42×), with package latency medians 324 versus 13 seconds. These are
selected component results, not a causal model comparison, new headline, or
human ceiling. Keep routine defaults unchanged; the next gate remains a
validated derived-count evidence contract.

New 32-call returned proxy $0.627676; input premiums and unknown reservations
make new accounting $1.634202 and combined original-envelope accounting
$149.4599652/150. No Anthropic extraction API or unopened tranche is used.
Correct a stale Sol “strongest available” settings description and the current
SCN5A 25163546 supplement wording (variant-table PDF, not a patient roster).
Full offline suite 2,969 passed; wheel source bytes and CLI startup verified.
[Report and adversarial CLI reviews](evidence/astra_value_20260906/README.md).

## 2026-09-06 — Grok retry and expanded bounded roster diagnostic

Grok 4.6 returns again; the live production SDK path passes after adopting the
documented reasoning-inclusive cap. Modern/legacy/modern direct controls all
succeed later, so cap spelling does not explain the earlier intermittent
availability failures. Twenty-four primary requests cover eight packets from
seven opened papers with Astra low/medium and Grok low. Four patient-bearing
papers contain 93 distinct people; a repeated 48-person DOC creates 141 row
appearances per arm. All arms derive 168/168 source-exact C/endpoint-positive/
endpoint-negative fields after excluding that repeated representation. These
are packet-specific source values, not whole-paper gold or population recall.

Strict source gates expose citation/metadata issues; two additional post-hoc
strict-schema probes repair the tested Astra and Grok citation cases. Gold
overlap offers 45 additional exact A/U candidates plus six carrier disagreements
requiring family/cohort reconciliation. No production count merge, default
promotion or unopened-tranche consumption occurs. Astra medium adds 20% proxy
cost without count improvement on these packets. No human-performance ceiling
or overall uplift percentage is established. New API proxy $1.14701 and
conservative accounting $2.78825 keep the original envelope at $147.82576/150.
The old ledger remains immutable. Full unit suite 2,951 passed; wheel source
bytes and installed runtime verified. [Report and CLI reviews](evidence/model_followup_20260906/README.md).

## 2026-09-06 — new-model routing calibration; no promotion

A frozen, opened 12-paper panel compares the fresh Grok 4.3 control with Astra
medium and an independent Astra clinical overlay. Primary TP/FP/FN is
699/36/89 → 608/21/180; recall declines 88.71% → 77.16%. Astra raises exact
supplied affected values 22 → 37 but raises carrier error 337 → 512 and combined
A/U error 1,132 → 1,200. Output-budget failures dominate identity losses.
The accepted overlay adds one correct carrier count and no A/U fields. Its
unvalidated raw lane adds 44 reference-exact A/U values and three disagreements;
this motivates testing a derived-count evidence contract, not bypassing the
literal validator. A separate compact-roster source audit reads 48 people
correctly, with explicit endpoint/blank-cell qualifications.

Two deterministic papers dominate the identity denominator; preflagged source/
reference exclusions change the A/U error direction. Corrected Grok 4.6 failed
bounded Azure health probes; pilots with dropped effort parameters remain
unscored. No population forecast, human ceiling, headline, default promotion or
unopened tranche change follows. All final arms locked before scoring. Exact
runtime reconstruction isolates pre-score accounting amendments, with unchanged
scientific predictions and non-usage aggregate scores. API proxy $38.57768 plus
unknown reserves $81.45984 and margin $25 gives a $145.03751 accounted envelope;
CLI costs excluded, invoice unreconciled. Full offline suite 2,942 passed,
with focused accounting and figure checks. [Report and CLI review receipts](evidence/model_routing_20260906/README.md).

## 2026-09-06 — stale build-cache follow-up; no new score

Artifact inspection found a deleted module retained in ignored wheel staging.
The clean rebuild has 159 source/data files matching the checkout and 150
importable modules, with the retired module absent. CI now checks wheel bytes
against current source. This changes packaging verification, not extraction
scores or historical locks. [Staging audit](evidence/maintenance_20260906/wheel_staging_audit.json).

## 2026-09-06 — runtime and documentation maintenance; no new score

Extraction summaries now count actual rows rather than trusting model totals.
The archived BRCA1 operational failure replays successfully on temporary copies
with network/model calls blocked, preserving all 32 original hashes. The CLI
uses the exact allocated/resumed run directory and records extraction failures;
lower-level commands also propagate returned failures. Calibration checks now
use pinned usage-only receipts so fresh CI does not require ignored traces.
Packaging/entry-point and current-doc checks accompany the changes, with bounded
Grok, Claude and Agy adversarial reviews. [Maintenance evidence](evidence/maintenance_20260906/README.md).

No extraction accuracy rerun, source acquisition, score change, or headline
promotion accompanies this maintenance. Earlier measurements retain their own
runtime fingerprints. Existing [canonical figure](figures/evaluated_phenotype_counts/phenotype_count_recovery_stratified.png)
and [run membership](figures/evaluated_phenotype_counts/phenotype_count_recovery_stratified.json)
remain unchanged.

## 2026-09-06 — two additional paired tranches and a recovered supplement

The unchanged d299 candidate runtime (251 files, e9fef8e…) completed continuation
02 and 03 against the same historical nine-file baseline and fixed source
availability. Each tranche has 120 attempts / 110 PMIDs. Both identity and
carrier secondary gates fail. 02 is 441/182/130 → 445/180/126 TP/FP/FN,
recall +0.70 pp; 03 is 773/133/186 → 767/135/192, recall −0.63 pp. Pooled
240-attempt recall is 79.35% → 79.22%, with FP unchanged at 315. The 196-attempt
previously-unscored subset has +0.30 pp recall, with uncertainty crossing zero.

A/U absolute error falls 3,412 → 2,901 (14.98%), but SCN5A 20129283 H558R's
408 unaffected count explains 79.8% of the reduction. The source cell exists;
its person/allele unit and prior-control-cohort attribution need adjudication.
Excluding its count fields post hoc leaves 3.43% pooled A/U improvement, without
changing official results. Tranche 03 count supply/exactness declines, although
pooled supply rises. Initial source snapshots match everywhere; one primary
text differs because of historical content validation, with unchanged scores.
A preserved baseline BRCA1 operational failure received one unchanged-runtime
retry before gold access; the empty-failure sensitivity is numerically identical.

Separately, the real publisher Supplementary Data archive for SCN5A 25163546
was recovered and validated. A fresh locked source-only check yields 20/0/0,
all counts NULL, superseding the 2026-09-05 body-only 0/0/20 source status.
The external corpus now retains the actual archive and table/method members;
normal reuse preserves the 20 SCN5A cDNA strings and folds components once.
No production runtime changes were inserted between paired arms.

Grok and Agy reviews informed a narrower forecast: the original hard cohort's
selected two-paper substitution is 76.04% recall and 12.15% lower A/U error,
not a fresh 120-paper result. Approximate 74–78% recall / 10–17% lower A/U
error are planning scenarios only. The broad reader has no confirmed recall
transfer. New API proxy $40.04289, current campaign $44.73454 used / $55.26546
remaining; all new extractions Azure, no Anthropic in these tests/reviews.
No headline, default-off-stage or confirmation promotion. Evidence, full
results, sensitivities, forecast and recommendations:
[`tranche_validation_20260905`](evidence/tranche_validation_20260905/README.md).

## 2026-09-05 — targeted repository and insertion validation on fresh sources

Fifteen fresh attempts over nine opened papers cost $4.69165 by the dated test
proxy. The ten-attempt prototype locked at 348/41/12 TP/FP/FN. Its four-attempt
subset was 55/11/6; the final source-matched ablation is 55/6/6. Removing three
speculative parser rules trades one RYR2 TP for an insertion TP while removing
five gold extras. Count changes outside the insertion mechanism also vary
between fresh model runs and are not attributed to code.

Recovered SCN5A 20031634 improves from old paper-derived 0/0/13 to 11/2/2.
Eight matched variants supply exact A/U pairs. A shared validator preserves
`p.1570-Phe1571insIle` without inventing the missing left residue; an identical
response replay isolates that row's previous loss. Carrier +1 disagreements
preserve the source's unknown-phenotype people rather than forcing gold's
partition. Two notation ambiguities and three matched rows' A/U omissions remain.
The other recovered body, 25163546, stays 0/0/20; its missing variant roster is
not repaired by downloading the main article.

The final implementation also preserves browser-first completion and caption
metadata in repository fallback, freezes selected source assets for gold-free
reading experiments, corrects narrative-as-extraction FN diagnosis, and renders
all-miss count figures with undefined agreement. All prior 34 audit hashes are
unchanged. No accepted headline or registered acceptance decision changes.
Final offline suite: **2,890 passed**. Claude, Grok and Agy CLI reviews and their
dispositions, cost ledger, locks and
figures: `docs/evidence/recall_campaign_20260905/README.md`.

## 2026-09-05 — automatic repository fallback, validated on 16 papers (unscored)

The manual HAL/UCL recovery is now a general source fallback shared by normal
harvesting and the paywall helper. It runs after publisher failure regardless
of PubMed's free flag, tries all indexed copies and repository landing links,
binds exact DOI metadata to the attached article's title, and retains PDF/page
provenance and body-only supplement status. It also repairs the old Unpaywall
flow that discarded converted text and sent the PDF URL through HTML scraping.
The misleading "No DOI" error after failed DOI resolution is corrected.

Both 20031634 and 25163546 succeed through the real normal downloader. The
fixed network panel downloads 3/16 bodies, including 1/14 additional gold
papers (29650123); all 13 failures remain recorded. The existing 29650123
corpus body was retained and its missing roster is still unresolved. Standard
corpus sync upgraded only 25163546's body after dry run. All 34 prior audit
lock/report/gold/selection hashes remain unchanged. Full offline suite:
2,865 passed. No extraction score or accepted recall/MAE change is claimed.
Evidence: `docs/evidence/repository_fallback_20260905/README.md`.

## 2026-09-05 — 22-paper A/U audit and two recovered source bodies (unscored)

Ranked 336 completed attempts across four opened locks and selected 22 unique
papers / 30 attempts: 14 papers with some affected/unaffected capture (including
two exact controls) and eight with none. The diagnostic separates identity
extras/misses, omitted counts, wrong supplied values and source/gold endpoint
conflicts; legacy linkage and paper-derived lanes remain separate. Grok and Agy
CLI reviews challenged the findings, and unsupported initial diagnoses were
corrected against source and trace evidence.

The largest all-NA case, 30059973, already has clinical supplemental tables
inside its manuscript PDF, but fixed-width identity extraction returns before
phenotype reading. Other cases need actual table bodies, explicit patient-ID
joins, consistent ascertainment, or preservation of uncertain phenotype.
Author repositories supplied previously missing full bodies for SCN5A 20031634
and 25163546; both were synced through the corpus builder after dry run, with
body-only/retry status retained. PMID 20031634 Table 1 was visually checked and
transcribed into 13 family rows: 115 carriers = 54 ECG-positive + 55 not
ECG-positive + six undetermined. This disagrees with the locked gold partition
and is source evidence for adjudication, not a claimed metric improvement.

No production extraction or trust rule changed, no database counts were written,
and no benchmark lock, gold or accepted metric changed. The diagnostic utility
and existing difference-figure suite passed 12 tests. Reproducible panel, source
hashes, count rows, stage probes and reviewer dispositions:
`docs/evidence/phenotype_failure_panel_20260905/README.md`.

## 2026-09-04 — deterministic table evidence outranks outlier triage

Trust-gate generation `tg6` makes the within-paper median rule a fallback rather
than a veto over stronger source structure. An explicitly labelled
`per_variant_carrier` cell from the code-owned deterministic table parser, bound
to the exact fact and a table locator, is retained; prose-derived,
model-authored, and unlabelled outliers remain quarantined. Migration now
persists canonical table, row, and column locators into `fact_provenance`.
Zero-extraction replays on copies of both locked mixed-gold tranche-02 arms
restored SCN5A E1784K (PMID 30059973) at 69 carriers to the trusted projection.
The counterexample in the locked gold-118 database, prose-derived KCNH2 K897T
at 56 carriers, remained `paper_outlier`. This was a deterministic re-tiering
diagnostic, not a new scored extraction: original locks, recall/precision/MAE,
and the accepted headline are unchanged.

## 2026-09-03 — continuation tranche 01 (120 attempts): v2 flat at Gate-2 scale; campaign closes

After the lead asked for Gate-2-sized cohorts, the 49-attempt tranches 03–29
were abandoned and `mixed_gold_continuation_120/` (11 tranches of 120–121)
took over. Its first tranche (384 gold rows, hard ceiling 87) scored the
frozen `506a949c` baseline at **263 / 138 / 121** (recall 68.49%, precision
65.59%, carriers 123/384, conditional MAE 0.236) and the v2 candidate at
**261 / 141 / 123** (recall −0.52 pp, LB −1.40; precision −0.66 pp, LB −2.60;
carriers 130/384; end-to-end carrier MAE 1.393 → 1.359, UB +0.083).
`reject_or_revise_candidate` under the primary rule with the precision guard
failing at the bound; the secondary count rule met only its coverage
criterion. Three papers show the intended v2 effects (KCNH2 16155735 +1 TP
from a shell-plus-supplement source; SCN5A 22677073 carriers 5 → 11 supplied,
10 exact; APOE 23990795 two extras gone); the remainder is model run-to-run
variance, plus one pre-existing VariantFeatures false-positive quarantine that
removes KCNQ1 G45S only when the model emits its cDNA. Campaign cost $39.516
over six arms; ledger $84.035 used / $15.965 remaining. No headline change;
the accepted gold-118 lock is untouched. Summary and next levers:
`docs/evidence/mixed_gold_campaign_summary_20260903.md`.

## 2026-09-03 — mixed-gold tranche 02: v2 candidate flat; arm differences are model variance

Tranche 02 (49 attempts, 303 gold rows) baseline on the frozen `506a949c`
protocol: **268 / 54 / 35**, recall 88.45%, precision 83.23%, carriers
supplied 232/303 (conditional MAE 0.026); one manuscript-PDF paper (SCN5A
30059973, 185 gold rows in a dot-less fixed-width table) is handled by the
existing fixed-width parser at 182/185. Candidate v2 (`32ec857c`: the
tranche 01 fixes plus six hardenings and a scorer guard against same-codon
bridges between conflicting cDNA alleles): **267 / 55 / 36**, recall −0.33 pp,
precision −0.31 pp; `reject_or_revise_candidate` under the primary rule and
not passed under the secondary count rule (identity guard). Every arm
difference was traced to model run-to-run variance at temperature 0 — a
protein notation or a carrier value present in one arm's extraction row and
absent in the other's — not to v2 code, which the gold-blind pre-check had
predicted inert on this tranche. The reachable identity pool on both opened
tranches (5 and ≤5 rows) is smaller than that variance, so identity recall on
these tranches is acquisition-capped for any reading change. A secondary
count endpoint (end-to-end carrier MAE with miss/abstention as full error,
coverage-on-matched non-decreasing, identity non-inferiority as a hard guard)
was preregistered before the tranche 02 candidate lock; as a locked
diagnostic only, tranche 01 would have passed it (2.68 → 1.95 carriers per
gold row; coverage 31% → 80%). The lead then asked for Gate-2-sized cohorts;
unopened 49-attempt tranches were abandoned and the campaign continues on
`mixed_gold_continuation_120/`. No headline change. Details:
`docs/evidence/mixed_gold_tranche02_20260903.md`,
`docs/evidence/mixed_gold_count_endpoint_preregistration_20260903.md`.

## 2026-09-03 — mixed-gold tranche 01: first paired measurement; acquisition ceiling measured

The mixed-gold suite's first paired arms ran on tranche 01 (49 gene-paper
attempts, 242 gold rows, paper-derived lane primary). Baseline (frozen
`506a949c`): **155 / 61 / 87**, recall 64.05%, precision 71.76%; carriers
supplied 48/242 (conditional MAE 0.812). Candidate `b56f469f` (six
gene-agnostic fixes traced from the baseline's misses with the new
`scripts/recall_audit/fn_root_cause.py`): **157 / 54 / 85**, recall 64.88%
(+0.83 pp; one-sided 95% PMID-cluster lower bound 0.00), precision 74.41%
(+2.65 pp), counted-extra precision 82.0% → 91.3%, carriers supplied 125/242
with conditional MAE 0.104 and RMSE 3.96 → 0.48, affected supplied 101 → 81.
`run_eval.py compare --phase discovery` returned `reject_or_revise_candidate`:
precision non-inferiority passed, the +1.0 pp recall bar did not. The recall
ceiling on this tranche was the reason: the new source-presence sweep
(`docs/evidence/gold_source_presence_sweep_20260903.md`) shows 75 of its 242
gold rows (31%) behind the hard acquisition ceiling and the root-cause tool
found only 5 of 87 misses reachable by any reading change; suite-wide the hard
ceiling is 15.8% of runnable gold rows (28.7% wide). Two regressions were
traced for v2: the always-on phenotype guard cleared affected values that the
new case-series carrier rule made equal to the carrier total (19 MYBPC3 rows),
and the scorer paired a nonsense prediction at codon 1136 with the gold
in-frame deletion of the same codon. Full detail:
`docs/evidence/mixed_gold_tranche01_20260903.md`. No headline change; the
accepted gold-118 lock is untouched.

## 2026-09-02 — audited patient-row phenotype derivation; candidate not promoted

Grok 4.6 `xhigh` reviewed a minimal exception to the no-inference count
contract: a complete, single-variant carrier table may be partitioned only by a
declared row predicate, with every row retained in affected, unaffected, or
uncertain and an independently stated total closing the audit. PMID 25814417
now yields 185 carriers / 97 affected / 62 unaffected / 26 uncertain: the 179
living-carrier rows partition 91/62/26, and six separately genotyped fatal SCD
cases add to affected. Missing phenotype cells remain uncertain.

The full frozen `20260902_patient_row_phenotype_gold118_rerun` evaluated the
same 118 attempts as the accepted lock. It finished at **555 / 278 / 77**
(P 66.63%, R 87.82%, F1 75.77%). Affected count supply improved **56→77 / 632**
(8.86%→12.18%; non-zero 49→69 / 406), but unaffected barely moved
**28→29 / 631** and carriers regressed **207→182 / 632**. Conditional MAE was
0.214 carriers, 0.597 affected, and 1.690 unaffected. PMID 25814417 alone is
24/44 away from the current gold 73/106 because the gold partition uses a
different, undocumented phenotype rule. The change is scientifically auditable
but the mixed full-run result does not satisfy promotion discipline; the
2026-08-24 source-bound lock remains the accepted headline.

The first paid attempt is preserved as an invalid run because its protocol
fingerprint changed during execution. The clean rerun held a stable fingerprint,
locked predictions before scoring, and automatically generated the standalone
phenotype-count agreement SVG/PDF/PNG plus inspectable CSV/JSON. Full offline
unit suite: **2,638 passed**.

## 2026-08-25 — generality audit of the promoted lock; no headline change

Two independent maximum-effort reviews (Grok 4.6 `xhigh`, GPT-5.6 Sol `max`
with read-only repo access) audited
`20260824_aha_table_sourcebound_gold118`. **The headline is unchanged at
554 / 283 / 78.** What changed is how it must be reported and what may be
inferred from it. Full writeup:
[`evidence/generalization_consult_20260825.md`](evidence/generalization_consult_20260825.md).

- **Provenance lanes.** The locked projection mixes paper readings with
  ClinVar/PubTator linkage. Locked-DB replay: paper-derived only is
  **512 / 125 / 120** (P 80.38%, R 81.01%, F1 80.69%) against the
  linkage-assisted 554 / 283 / 78 (P 66.189%, R 87.658%). Linkage FPs are
  KCNQ1 79, SCN5A 72, KCNH2 7, **RYR2 0** — the actual reason RYR2's per-gene
  row looks clean. 95 of the 162 extras on the five largest FP papers are
  linkage rows, including all 63 on KCNQ1 19632626, so "those papers are just
  gold-incomplete" is only part of the story.
- **Metric naming.** Counted-extra 97.880% is `554/(554+12)` — matched rows in
  the numerator, count-bearing extras in the denominator. Conventional
  count-bearing precision is `210/(210+12)` = **94.595%**. End-to-end count
  error, already implemented at `cli/compare_variants.py:2828`: carriers
  **1.541**, affected **1.528**, unaffected **0.512**, against conditional
  0.193 / 0.321 / 0.321.
- **Coverage.** The real non-zero carrier coverage gap is **268 rows**, not the
  425 implied by pooled coverage: SCN5A 32533946 contributes 83 gold carrier
  assertions that are all explicit zeros (the gold-zero/NULL convention gap).
  Carrier MAE 0.193 rests on 23 errors across 207 rows and is near its floor.
- **Scope errors inside the FN list.** SCN5A 15898185 (10 FN) and 22966897 are
  editorials citing prior studies; RYR2 K4481R is reported by its own source as
  an unconfirmable FFPE artifact; KCNQ1 A340E is the mouse ortholog. SCN5A
  `p.F1617del` is a genuine recoverable miss.
- **Contamination.** `gvf_data/kcnh2_variant_aliases.json` declares
  `"source": "Gold standard Excel + generated forms"` and is read at runtime for
  every gene. Re-matching all 554 locked pairs with the lookup stubbed gives
  **554/554**, so no score-time result depends on it; extraction-time influence
  cannot be recovered from normalized predictions.
- **Falsified on measurement** (do not re-propose): "no quote captured" means
  fabricated (no-quote rows are 72% of carrier rows but 43.5% of errors —
  ~3x *less* error-prone); `carriers=1` is a fabricated default (128/218 rows,
  6 errors); a blanket "+1 for the proband"; merging adjacent-codon twins
  (`p.Ile1660Val c.4978A>G` ~ `p.Ile1659Val c.4975A>G`); and
  `*Figure: Table` placeholders explaining the count gap (31 rows / 2 papers).
- **Shipped.** Hyphen indel range separator treated as presentation
  (`c.2550-2551insTG` == `c.2550_2551insTG`, adjacent coordinates only, fails
  closed on intronic offsets). $0 diagnostic on the lock: 554/554 pairs still
  match, 0 gold rows lost, 0 FN/FP pairs newly matched, one twin merges →
  **554 / 282 / 78**, raw P 66.189% → 66.268%. Not a new lock.

Both reviewers declined to authorize another paid gold-118 extraction, and both
concluded gold-118 should now be treated as a **calibration set** rather than an
unbiased estimate.

## 2026-08-24 — AHA source-bound gold-118 promoted

`benchmarks/codex_paper_eval/runs/20260824_aha_table_sourcebound_gold118` is a
fresh gold-free production extraction from the repaired, SHA-bound AHA source.
All 118 paper predictions were exported and locked before the scorer opened the
632-row human cardiac gold. The run records 554 TP / 283 FP / 78 FN: 87.658%
recall, 66.189% raw precision, 75.425% F1, 97.880% counted-extra precision, and
94.595% count-bearing-only precision.

Every preregistered promotion gate improves over the postfix lock: +8 TP, -1
FP, -8 FN; carrier coverage 206→207 with MAE 0.330→0.193; affected coverage
49→56 with MAE 0.551→0.321; unaffected coverage 18→28 with MAE 0.500→0.321.
The target AHA paper, RYR2 PMID 15466642, contributes 8 TP / 0 FP / 0 FN. This
is therefore a promotion, not selection of favorable metrics from different
stochastic runs.

The four gene jobs completed concurrently, with the slowest at 43.4 minutes.
Trace manifests bind 579 calls (569 successful) and 2,730,460 tokens. The
public-list proxy is $11.24050705; including the prior locks, exploration
reserve, and production micro replay, attributable spend is $44.51906260 of the
$100 envelope, leaving $55.48093740. Full hashes, per-model cost, gates, and
review evidence are in
`docs/evidence/gold118_aha_table_lock_20260824.md`.

Exact-150 BRCA1/BRCA2/BMPR2 metrics remain undefined pending the preregistered
human calibration and holdout answer keys.

---

## 2026-08-24 — source-backed candidate received two blind locks; promotion blocked

A subsequent source audit found a concrete new candidate without changing either
lock: AHA's full-text DOM for RYR2 PMID 15466642 contains a collapsed patient
table that the caption-only figure renderer discarded. A scoped parser repair
recovered exactly the paper's eight frozen gold identities and no off-gene
rows in a normal production micro replay. The held-fixed diagnostic would be
554/284/78 (87.658% recall, 66.110% raw precision), with count coverage and MAE
unchanged because the no-family-inference contract leaves its counts null. The
diagnostic cost $0.20972125; attributable spend is now $33.27855555. This is
candidate evidence only; a final sealed gold-118 validation is authorized and
must be recorded separately before any headline changes.

The grouped/structural implementation was first evaluated in immutable lock
`20260824_grouped_structural_gold118`: 542 TP / 278 FP / 90 FN, 85.759%
recall, 66.098% raw precision, 98.188% counted-extra precision, 95.413%
count-bearing-only precision, and carrier MAE 0.222 over 207 supplied rows. It
improved precision and all count-error measures but lost four TP, so it failed
identity/recall non-regression.

General source-backed omission fixes then received a second clean lock at
`20260824_source_recovery_gold118`: 546 / 285 / 86, 86.392% recall, 65.704%
raw precision, 97.500% counted-extra precision, 93.396% count-bearing-only
precision, and carrier MAE 0.198 over 197 rows. It restored accepted recall and
improved every conditional MAE, but failed the accepted count-bearing precision
(93.694%) and carrier coverage (206) floors. Neither run was promoted; the
postfix lock below stays authoritative to avoid best-replicate selection.

Publisher inspection established that KCNH2 PMID 29650123's only supplement
contains cohort/drug tables and outcome figures but no mutation roster. Its 20
missing identities are a source/provenance blocker and account for 20/86 of the
remaining FNs; they were not inferred from the gold key.

The exact 50-paper BRCA1, BRCA2, and BMPR2 rosters were separately
preregistered as 30 calibration + 20 separately sequestered holdout papers per gene. Because
only 3/150 papers overlap approved human gold and BMPR2 has zero, their P/R/MAE
remain undefined pending exhaustive human curation. The scorer now retains
explicit NONE papers in paper-exhaustive precision and excludes family counts
from person-level MAE.

Attributable spend is $33.06883430 of the $100 envelope, leaving $66.93116570.
Full metrics, per-gene results, source evidence, model split, and review
disposition are in
`docs/evidence/gold118_source_recovery_lock_20260824.md`.

---

## 2026-08-24 — post-fix blind gold-118 (locked)

`benchmarks/codex_paper_eval/runs/20260824_postfix_gold118`. Gold-blind
extraction on a clean tree at `e4910d9`, predictions hash-locked before any
gold value was read, scored on the trusted count/identity projection. 118
attempts / 114 unique PMIDs; four genes concurrent; 42 min wall. Compared
like-for-like against the 2026-08-21 candidate-local lock, whose source-file
mix is effectively identical (CLEANED 76/77, FULL_CONTEXT 33/31, JSON 10/10),
so the deltas below are attributable to code rather than to inputs.

| Metric | 2026-08-21 | 2026-08-24 |
| --- | ---: | ---: |
| TP / FP / FN | 546 / 290 / 87 | 546 / 284 / 86 |
| Variant recall | 86.26% | **86.39%** |
| Raw precision | 65.31% | **65.78%** |
| Counted-extra precision | 98.03% | 97.50% |
| Count-bearing-only precision | 94.44% | 93.69% |
| Count-bearing matched rows | 187 | **208** |
| carriers predicted / MAE | 184 / 0.255 | **206** / 0.330 |
| affected predicted / MAE | 41 / 0.244 | **49** / 0.551 |
| Cost proxy (same method) | $11.489 | $11.320 |

**Identity is flat.** The TP count is identical and FP/FN each fall by a
handful; this run neither gained nor lost recall. Counted-extra precision
remains far above the 77.3% rollout floor.

**Count coverage rose and matched-row MAE rose with it**, which is the
tradeoff `RECALL_STATUS` warns must never be reported one-sided. The
aggregate is misleading here: the entire +17 units of affected error come
from five papers, and 14 of those units are **two single values, each off by
7** (KCNH2 22338672 and 16029385). The two papers that gained the most
values — RYR2 30403697 (+5) and KCNQ1 26496715 (+5) — added **zero** error,
i.e. every newly emitted affected count on them is exact. Those are the
per-row roster and borderless-table classes. Carrier additions are
off-by-about-one on average (+22 values, +21 units of error).

**Cost is flat at list price, and the vision lane behaved as designed:**
243 → 197 calls and $3.408 → $2.651 (−22%) from SHA dedup plus caption
triage. Claim verification rose 188 → 232 calls (+$0.604) because more rows
now carry counts to verify, absorbing almost exactly the vision saving. The
verifier's verdict mix is unchanged (directly_supported 46.8% → 45.4%,
unsupported 34.4% → 36.4%), so the extra counts originate in extraction, not
in a laxer verifier. Prompt-cache discounts cannot appear in a list-price
proxy — cached tokens are still reported as input tokens — so this run says
nothing either way about the caching work.

Open from this run: adjudicate the two off-by-7 affected values, and decide
whether the coverage/accuracy tradeoff is accepted as shipped.

---

## Headline benchmark trajectory (four-gene aggregate)

| Date | Milestone | Unique-variant recall | Variant-row recall | carriers MAE |
|---|---|---:|---:|---:|
| 2025-11-18 | Project start (initial commit) | — | — | — |
| 2026-05-25 | First multi-gene scored artifact | ~1859/3013 (61.7%) | — | — |
| 2026-05-26 | Pre-SUA-sweep active DBs | 1884/3010 (62.6%) | 3714/6833 (54.4%) | — |
| 2026-05-26 | Post-SUA source-replay sweep | 2206/3010 (73.3%) | 4173/6833 (61.1%) | — |
| 2026-05-26 | Post-rollback + ClinVar/PubTator recovery | 2450/3010 (81.4%) | 5065/6833 (74.1%) | 1.055 |
| 2026-05-29 | cDNA↔protein matcher bridge + count-outlier guard | 2473/3010 (82.2%) | 5160/6833 (75.4%) | ~0.90 |
| **2026-06-05** | **Elsevier mmc supplement acquisition (landed)** | **2523/3010 (83.8%)** | **5350/6833 (78.3%)** | **0.882** |
| 2026-06-06 | refresh_recall re-extract (recall up, MAE regressed) | 2572/3010 (85.4%) | 5423/6833 (79.4%) | 1.274 |
| **2026-06-06** | **Duplicate-penetrance idempotency fix** | **2572/3010 (85.4%)** | **5423/6833 (79.4%)** | **0.614** |
| **2026-06-12** | **PDF-linearized table reconstruction + iter-2 quality gate + targeted KCNQ1 land** | **2590/3010 (86.0%)** | **5514/6833 (80.7%)** | **0.634** |
| **2026-06-12** | **+ targeted lands KCNH2/SCN5A/RYR2 (all four genes)** | **2591/3010 (86.1%)** | **5518/6833 (80.8%)** | **0.615** |
| **2026-07-12** | **Four-gene supplement reconciliation + gated SCN5A land** | **2596/3010 (86.2%)** | **5546/6833 (81.2%)** | **0.614** |
| 2026-07-20 | Trust/provenance/gold-integrity arc (#161–#165) — *no recall change by design* | 2596/3010 (86.2%) | 5546/6833 (81.2%) | 0.614 |
| — | **Target** | **2709/3010 (90.0%)** | — | → 0 |

Gap to the 90% unique-variant target: **113** variants (was 1126 at the 62.6%
starting point; ~89% of the original gap has been closed).

Per-gene unique-variant recall, latest canonical (2026-07-12):
KCNH2 **83.2%**, KCNQ1 **90.5%** (crossed the 90% target), SCN5A **86.8%**,
RYR2 **83.7%**.

---

## Timeline (newest first)

### 2026-12-15 — Receipt-based reconciliation and import-order check

The evening audit verified matching Sol v1 responses for 227 of 249 jobs
previously labeled prior reads. Together with the operational, earlier pilot
and recovery groups this yielded 430 jobs. A pooled KCNQ1 database added
an observation on reload when a sparse cDNA name met two protein spellings.
The reported replay separates databases by gene and cohort. An isolated
conflict check passed nine order tests. The production importer is unchanged.
See `results/gvf_release_audit_20261215/validation/proposed/`.

### 2026-12-15 — Balanced operational pilot and matched source experiments

The 25-per-gene Sol max v1 pilot passed its technical gate. A separate
within-paper replay on three recovered articles and one supplement moved
trusted provisional variant matches from 4 to 117 of 120 and exact positive
carrier totals from 4 to 86. Neither input version matched both outcomes on
any of these rows. Prompt studies exposed disagreements over the meaning
of a disease-negative carrier and the effect of control-table rules. No
reader was promoted. The measurements, paired comparisons and saved-answer
replay are in `results/gvf_paired_experiment_20261215/`.

### 2026-12-01 — Whole-paper Sol max on 150 cardiac papers; readiness for a corpus run

On three disjoint 50-paper panels chosen for a complete local article and a
located count, one Azure GPT-6.2 Sol max request per packet matched 1,182 of
1,269 historical identities (93.1%) with 85.6% reference precision and 132 of
139 exact hand-verified carrier counts, for $29.66 at list rates. Astra max
matched 1,180 at $182.88. The post hoc repaired trusted reader matched 583 of
654 on the third panel against Sol's 602.
[Evaluation](evidence/fulltext_cardiac_effort_20261201/README.md)

Rechecked the same day without model calls: the score reproduces from raw
responses; 1,385 of 1,387 identity quotes are verbatim in the packet; against
every reference row Sol supplied carriers on 906 of 1,269 and unaffected on 40
of the 117 rows that record one; the prepared 3,605-job queue reaches 70.5% of
the 6,971 four-gene reference rows, and 89.4% if every index-ok packet is
sent. No corpus run was started.
[Readiness checks](evidence/fulltext_cardiac_effort_20261201/SCALE_READINESS.md)

### 2026-11-30 — Full-text cardiac regression and recovered SCN5A supplement

The matched table change recovered the same 261 of 295 historical
variant–paper rows, removed 37 unmatched emissions and withheld one carrier
count. Exploratory follow-ups recovered the explicit carrier numerator,
verified one more historical variant on this panel and removed another 18
unmatched catalog entries. The final trusted reader recovered 262 of 295
historical identities, with 93 unmatched predictions, and all 50 individually
verified variants. In a separate source intervention, adding the missing SCN5A
Word supplement let each full-paper strategy recover all 32 prior annotations
for PMID 26746457. All reported arms were regraded after fixing a matcher
collision between distinct parenthesized HGVS consequences.
[Results and source manifests](evidence/fulltext_cardiac_20261130/README.md)

### 2026-08-21 — Exact BRCA1/BRCA2/BMPR2 50-paper candidates completed under a blind source gate

Claude's completed staging was preserved rather than repeated. The exact pinned
manifests, 50 staged payloads, and 50 final SQLite papers agree for BRCA1,
BRCA2, and BMPR2; canine BRCA2 PMID 19944633 is absent from all three. Mandatory
VariantFeatures enrichment and quarantine leave 3,582, 722, and 260 live
variants respectively. A new independent replay gate accepts only unique,
source-compatible identities and restores the backup for missing, ambiguous, or
conflicting untyped evidence. Family observations stay typed raw evidence and
do not become individual-carrier totals.

The supporting clean gold-free cardiac lock is
`20260821_candidate_local_gold119`: 546/633 variant recall (86.26%), 98.03%
counted-extra precision, 94.44% count-bearing-only precision, and 0.255 carrier
MAE. That validates the generalized code path, not the empirical precision of
the three new gene datasets. They remain local candidates pending a
source-adjudicated sample and disjoint validation; public annotations were not
changed. Full evidence is in
`docs/evidence/brca_bmpr2_full150_audit_20260821.md`.

### 2026-08-21 — Current-code gold-119 lock exposed and constrained an SCN5A isoform mismatch

The clean `--gold-free-run` replacement completed all 119 attempts and locked
the trusted count/identity projection at 489 TP / 438 FP / 144 FN (77.25%
recall), 97.80% counted-extra precision, and 0.247 carrier MAE. The unexpectedly
large trusted-only recall loss localized to VariantFeatures identity projection:
the local SCN5A reference is the 2,015-aa Q1077del isoform while clinical papers
commonly number the 2,016-aa Q1077 isoform.

The post-lock correction preserves paper identity and uses a rigorously proven
SCN5A `N-1` coordinate only as a VariantFeatures lookup key for simple
missense/stop calls. It also fixes bare uppercase proline parsing. On the same
locked predictions the trusted diagnostic is 546 TP / 452 FP / 87 FN (86.26%
recall); raw is 551 / 578 / 82 (87.05%). This is in-sample calibration, not a
new lock: the mixed delta is +57 TP / +14 FP (80.3% extra-match precision), and
the original lock remains unchanged. Grok 4.6 xhigh returned GO for trusted
staging and HOLD for public publication. See
`docs/evidence/scn5a_q1077_identity_diagnostic_20260821.md`.

The BRCA1 50 / BRCA2 45 / BMPR2 50 exact manifests were imported privately via
the trusted projection. A Variant Browser fail-open gold bug found during the
BRCA2 replay was fixed: vanished reviewed subjects now make their current gold
revision disputed/non-current. Live BRCA2 has zero canine evidence, zero current
canine gold, and zero current gold for all 111 detached/re-review subjects.
Public annotations were not changed.

### 2026-08-20 — No-publish BRCA1/BRCA2/BMPR2 refresh completed; BRCA2 failed structural scope

After the gold-119 acceptance lock, the fixed collaborator manifests ran with
publication disabled and mandatory VariantFeatures enrichment plus quarantine.
BRCA1 completed 50/50 papers with 50 full texts, BRCA2 46/46 with 45 full texts,
and BMPR2 50/50 with 45 full texts. All three exited 0 with no stage failures or
warnings and write-time-verified traces (582, 374, and 192 LLM calls).

| Gene | Final variants | Nameless | Penetrance percentages | VF quarantined | Structural gate |
| --- | ---: | ---: | ---: | ---: | --- |
| BRCA1 | 5,348 | 0 | 0 | 324 | PASS |
| BRCA2 | 1,947 | 0 | 0 | 156 | **FAIL** |
| BMPR2 | 554 | 0 | 0 | 32 | PASS |

BRCA2 failed because the primary extractor correctly abstained on an explicitly
canine BRCA2 paper (PMID 19944633), but downstream PubTator recovery attached
four cDNA links. VariantFeatures did not quarantine them because in-range canine
coordinates can look valid against the human gene. The reusable readiness audit
now detects the strong species-scoped title pattern and fails the run, with a
tested fallback to staged abstract metadata when the database title is blank.
This establishes the need for paper/link-level relevance quarantine rather than
variant-global residue quarantine alone.

The two lead-approved BRCA2 papers retained 7/7 approved identities; carrier
coverage remains 3/7 with MAE 1.333. That seven-record positive subset is not
exhaustive paper-level gold, so unmatched predictions cannot be labeled false
positives. No new precision claim is made for any of the three genes. Evidence:
`docs/evidence/collaborator_readiness_20260820.md` and
`benchmarks/codex_paper_eval/runs/20260820_brca2_gold2_noinference/`.

### 2026-08-20 — No-inference gold-119 acceptance lock passed

The live 119-attempt / 115-unique cardiac manifest was re-extracted after the
penetrance and phenotype-partition no-inference changes. Production sources and
all four write-time-verified trace manifests were rebound and SHA-256 locked
before the scorer read gold. The primary projection contains 1,216 predicted
variants over 119 papers; four papers are explicit empty predictions. KCNH2
10086972 remains excluded from the live manifest.

| Metric | 2026-08-13 accepted lock | 2026-08-20 no-inference lock |
| --- | ---: | ---: |
| Variant recall | 534/635 (84.09%) | **548/633 (86.57%)** |
| Raw variant precision | 534/1438 (37.13%) | **548/1216 (45.07%)** |
| Counted-extra precision | 534/(534+24) (95.70%) | **548/(548+14) (97.51%)** |
| Count-bearing-only precision | 148/(148+24) (86.05%) | **195/(195+14) (93.30%)** |
| Carrier supplied / MAE | 146/635 / **0.308** | **193/633** / 0.425 |
| Affected supplied | 70/635 (11.02%) | 48/633 (7.58%) |
| Unaffected supplied | 53/634 (8.36%) | 32/632 (5.06%) |

The 97.51% counted-extra result passes the 77.3% rollout floor and variant
recall improves. Carrier conditional MAE regresses, so this is not a universal
metric win. Affected/unaffected supply falls because diagnosis, enrollment, and
arithmetic completion no longer manufacture phenotype partitions; that is a
deliberate abstention policy and must not be reported as a new penetrance
baseline. Exact artifacts:
`benchmarks/codex_paper_eval/runs/20260820_gold119_noinference/`.

### 2026-08-13 — Fixed experimental queues refreshed in collaborator staging

After the accepted gold-120 gate and paper/source QC, the current-system
BMPR2 50, BRCA1 50, and BRCA2 46 outputs were imported into the existing
Variant Browser review snapshots under dataset label
`collaborator_reextract_current_system_20260813`. Every live PMID and review
position exactly matches its pinned manifest; no paper was added or removed.
Trusted live evidence changed from 528 to 482 for BMPR2, 6,299 to 7,260 for
BRCA1, and 2,735 to 2,346 for BRCA2. The refresh exposes 470, 3,663, and 591
individual records plus 3,871, 27,172, and 4,920 exact provenance facts.

BRCA2's 111 prior adjudications and 111 gold-record keys were preserved exactly
against before/after audit exports. Every adjudication is detached from the new
evidence and marked `needs_re_review`: 98 subjects have a changed evidence
fingerprint and 13 no longer have a current evidence subject. The 98 matching
gold records are disputed/non-current; the 13 vanished-subject revisions remain
historical but detached. Default export returns zero BRCA2 adjudications and
zero gold records until collaborators review the new extraction. One reviewed
frameshift identity was retained while five empty legacy aliases were moved to
a reversible archive namespace before import. A source-grounded recovery dry-
run on PMIDs 12942367 and 22382806 used two GPT-5.6 Sol `high` calls, found 26
count gaps, grounded none, and wrote nothing. No public annotations were
published. Full hashes and reconciliation details are in
`runs/20260813_experimental_146/VARIANT_BROWSER_PUBLICATION.md`.

### 2026-08-13 — Fixed BMPR2/BRCA1/BRCA2 experimental run completed

The approved no-publish experiment stayed fixed at BMPR2 50, BRCA1 50, and
BRCA2 46. All 146 attempts completed with write-time-verified trace manifests:
972 calls (970 successful), 4,261,341 tokens, 3.712 summed provider-hours, and a
$23.664 public-list-price proxy. The three jobs ran concurrently and finished
in 70.7--97.8 minutes. Source integrity passed at 45/50, 50/50, and 45/46 full
text. Trust gate tg5 retained 231/252, 2062/2527, and 416/479 count rows;
family-count carrier fields remain raw-but-masked instead of being imported as
patient counts.

Only the two BRCA2 papers with collaborator-reviewed, lead-approved gold were
scored. All 7/7 curated variant identities were recovered; carrier counts were
supplied for 3/7 assertions with MAE 1.333. The seven selected records are not
an exhaustive inventory of the papers, so the raw extra-variant denominator is
not presented as true paper-level precision. Report-only somatic/germline QC
found 12.94% somatic+ambiguous BRCA1 records and 18.31% ambiguous BRCA2 records;
the initial run completed with publication disabled pending paper-level review.
The subsequent collaborator-staging refresh is recorded above; public
annotations remain unchanged. Detailed extraction evidence is in
`runs/20260813_experimental_146/EXPERIMENTAL_COST_AND_QC.md`.

### 2026-08-15 — Diagnostic gold-120 rescore (locked predictions, live gold)

Free re-score of `runs/20260813_gold120_verticalfix` predictions against the
live gold snapshot and current matcher. No new extraction. Locked parent
reports were not rewritten; artifacts are in
`diagnostics/current_gold_matcher_20260815/`.

| Metric | Locked 2026-08-13 | Diagnostic 2026-08-15 |
| --- | ---: | ---: |
| Variant recall | 534/635 (84.09%) | **545/633 (86.10%)** |
| Raw precision | 534/1438 (37.13%) | 545/1335 (40.82%) |
| Counted-extra precision | 534/(534+24) (95.70%) | 545/(545+10) (98.20%) |
| Carrier supplied | 146/635 (22.99%) | 160/633 (25.28%) |
| Carrier MAE | 0.308 | 0.2875 |

KCNH2 10086972 is empty on the live key, so the 120-paper and live 119-paper
totals match. This is not a new Gate 2 lock and does not change the four-gene
headline. Remaining 88 FNs are classified in that diagnostic `NOTES.md`.

### 2026-08-13 — Patched gold-120 revalidation accepted; experimental launch opened

The fresh current-system run in `runs/20260813_gold120_verticalfix` locked 120
attempts, exact run-local source digests, and four write-time-verified production
trace manifests before scoring. It reproduced 534/635 variant recall (84.09%)
with 1,438 predicted rows. The vertical-table fix reduced count-bearing extras
to 24 raw / 23 trusted, yielding **95.70% / 95.87%** counted-extra precision;
the separate count-bearing-only diagnostic is **86.05% / 85.80%**.

Carrier MAE is 0.308 raw / 0.299 trusted. That remains roughly half the 0.614
canonical all-paper baseline but is worse than the immediately preceding
stochastic sample's 0.266 / 0.243, so this is recorded as a precision gain with
a small conditional-MAE regression, not a universal quality improvement. Raw
carrier absolute error is 45 across 146 supplied matched counts (prior: 41/154).
The accepted lock opened the fixed BMPR2 50 / BRCA1 50 / BRCA2 46 experimental
launch with publication disabled pending QC.

### 2026-08-13 — Gate 2 precision-definition correction: passed

The initial Gate 2 decision below compared 158 count-bearing matches / 216
count-bearing predictions (73.15%) against the canonical 77.3%
`precision_vs_counted_gold_pmids` floor. That comparison was invalid: the floor's
numerator is **all matched gold rows**, while only its extra-row denominator is
restricted to rows carrying a patient count. On the correct like-for-like
definition, gold-120 is **534 / (534 + 58) = 90.20% raw** and
**534 / (534 + 54) = 90.82% trusted**, so Gate 2 passed. The scorer now emits
both metrics with explicit numerators to prevent recurrence.

The audit also found a gold-independent deterministic defect: a vertical-table
parser assigned one carrier to each row of a laboratory classification table.
The patched parser retains all 42 variant identities but emits no patient count
unless the table proves patient/subject row semantics. On the locked predictions
the exact counterfactual reaches **95.36% raw / 96.04% trusted** counted-extra
precision; raw/trusted carrier MAE are 0.278/0.254. A fresh patched-system
gold-120 run is the final revalidation before the approved BMPR2 50, BRCA1 50,
and BRCA2 46 launch.

### 2026-08-13 — Gate 2 gold-120 initial decision (superseded above)

The current full `gvf-run` route processed the fixed, gold-value-blinded
`tier2_gold_120.tsv`: 30 count-eligible manual-gold papers per cardiac gene,
120 gene-paper attempts / 116 unique PMIDs. Predictions plus the four exact
production LLM trace manifests were locked before the scorer read gold. The
run-local source snapshot was bound before scoring without changing cohort
membership or reading gold values.

| Metric | Raw primary | Trusted count projection |
| --- | ---: | ---: |
| Variant precision | 534/1440 (37.08%) | unchanged |
| Variant recall | 534/635 (84.09%) | unchanged |
| Count-bearing-only precision | 158/216 (**73.15%**) | 144/198 (**72.73%**) |
| Carrier assertion coverage | 154/635 (24.25%) | 140/635 (22.05%) |
| Carrier MAE | 0.266 | **0.243** |

This initial interpretation is retained for audit but is **not current**. It
mistook the count-bearing-only diagnostic for the repository's differently
denominated counted-extra precision metric. The correction above supersedes its
gate decision. Exact score, telemetry, and gate record:
`benchmarks/codex_paper_eval/runs/20260813_gold120_current/`.

### 2026-08-13 — First paired rescore of the phenotype-null arc (not a headline)

The re-extraction that `RECALL_STATUS.md` and `TASKS.md` have been demanding
since the 2026-08-12 phenotype-null commit finally ran, together with five
defect fixes in that same arc (see `PROTOCOL_CHANGELOG.md` for the defects).

**Instrument.** The 73-paper cardiac arm of `benchmarks/curated_extraction_eval`
through full default `gvf-run` (79 min), scored against the frozen gold subset.
Both sides scored by the **current** scorer: the committed
`expected_baseline.json` was written by the *old* scorer, so comparing to it
would have conflated the scorer rewrite with the extraction rewrite. The "before"
column is the four canonical baseline DBs re-scored on the same fixture today.

| Metric | Before | After |
| --- | ---: | ---: |
| Unique variants | 1584/1721 (92.0%) | 1559/1721 (**90.6%**) |
| Variant rows | 2435/2714 (89.7%) | 2391/2714 (**88.1%**) |
| Affected | 5233/5615 (93.2%) | 5181/5615 (**92.3%**) |
| Matched-row MAE — carriers | 0.393 | **0.168** |
| Matched-row MAE — affected | 0.322 | **0.270** |
| Matched-row MAE — unaffected | 0.377 | **0.201** |
| End-to-end error — carriers | 1.289 | **1.654** |
| End-to-end error — affected | 1.196 | **1.749** |
| End-to-end error — unaffected | 0.285 | **0.137** |
| Counted extras on gold PMIDs | 850 | **552** |
| Counted precision | 74.1% | **81.2%** |

**The two error families move in opposite directions, and that is the finding.**
Matched-row MAE falls by 16–57% while end-to-end carrier/affected error *rises*.
The pipeline stopped guessing: when it asserts a count it is far more often
right, and it fabricates a third fewer counted rows, but it declines to answer
more often, so total error against gold rows grows. Reporting only matched-row
MAE would have shown a clean win that is not the whole truth. Whether
null-instead-of-a-guess is worth that coverage cost is a deliberate policy
choice; it currently exists as a side effect rather than a decision.

**The recall delta is mostly acquisition, not parsing.** Of 96 lost rows, 57 come
from three papers with recorded source failures — RYR2 33606749
(`source_missing_or_stub`, zero bytes on disk), SCN5A 26746457 and 19251209
(`source_missing_table_bodies`) — and only 2 rows classify as `count_semantics`.
Real gains landed too: RYR2 19398665 went 2→26 matched rows as the figure path
began contributing.

**Why this is not a headline and not a gate pass.** The KCNQ1 arm was degraded
(`fetch_paywalled.py` exited 1), and the before side is an older DB rather than a
re-extraction with the old code, so the recall delta is not a controlled A/B.
`expected_baseline.json` was deliberately not rewritten and the four-gene
canonical headline in `RECALL_STATUS.md` is unchanged. Gate 1 (`gold_50`) in
`TASKS.md` remains the next step.

### 2026-08-13 — Gate 1 approved; 120-paper gold comparison retained

The lead approved advancing the current extraction system after reviewing the
paired-rescore MAE and counted-precision evidence. The requested 100--150-paper
scale refers to comparison with the already manually curated cardiac gold. The
prior `cardiac_120` manifest was a reviewer queue and only 52/120 attempts had
manual-gold rows, so it was replaced before measurement by `gold_120`: a fixed,
gold-value-blinded sample of 30 source-available, count-eligible papers per
cardiac gene (120 attempts / 116 unique PMIDs; seed 2026081301). The experimental
BMPR2, BRCA1, and BRCA2 queues remain 50, 50, and 46 papers, including all six
BRCA2 provenance exclusions. A mistakenly widened BMPR2 100-paper run and an
initial two-paper probe of the old cardiac reviewer manifest were stopped during
extraction as soon as their scope mismatches were identified; neither was scored
or published. Their partial artifacts remain under
`results/bmpr2_brca_300_20260813/` and `results/cardiac_120_20260813/` as aborted
historical runs. No headline metric changed.

### 2026-08-12 — Phenotype-null and figure-link hardening (rescore required)

Deterministic table paths now preserve NULL for affected/unaffected partitions
the source did not assert, while explicit source zero remains an observation.
The scorer carries assertion presence through aggregation and adjudication so
zero and missing are no longer conflated. Figure observations now enrich a
compatible existing variant-paper link, fail closed on ambiguous multi-cohort
parents, and retain role/locator provenance pending trust review. No live
extraction or headline rescore was performed. The 2026-07-12 headline therefore
remains the pre-correction baseline; acceptance requires a paired live cardiac
re-extraction and rescore with assertion coverage, matched-row error, and
end-to-end error reported together.

### 2026-08-11 — Full reviewer tier expanded to BMPR2, LMNA, and TTN

The full private-review tier now includes every populated reviewer workspace:
BMPR2 retains its existing 50-paper cohort, while LMNA and TTN are narrowed
from their 99-paper temporal snapshots to 50 each by descending count-bearing
evidence, descending total variant evidence, then PMID. Neither narrowed
workspace had reviewer adjudications or current gold records. The full tier is
now 546 gene–paper attempts / 507 unique PMIDs across 11 gene–disease pairs.
The live queues match the committed manifests, every paper has stable review
order and a non-empty paper-specific reviewer summary, and the LMNA/TTN source
runs pin the selection policy and manifest checksums.
This supersedes the earlier 396-attempt cohort definition without changing the
50-paper scored gate, the 120-attempt cardiac gate, or any recall metric.

### 2026-08-11 — Evaluation rollout consolidated into three canonical tiers

The active cohort surface was consolidated without changing predictions,
answer keys, or headline metrics: 50 gold-scored gene–paper attempts, then 120
cardiac reviewer attempts (98 unique PMIDs), then 396 attempts in the eight
established private-review workspaces (357 unique PMIDs). The remembered
“about 340 papers” referred to unique articles; repeated papers under different
gene–disease pairs remain distinct extraction/review attempts. BMPR2 and the
99-paper LMNA/TTN temporal runs remain historical experiments rather than
silently widening the production cohort. Exact manifests and derivation tests
live in `benchmarks/evaluation_tiers/`. No model calls or rescoring occurred.

### 2026-08-11 — Active cohort narrowed to the two collaborator-reviewed BRCA2 papers

A provenance audit found that only BRCA2 PMIDs 26833046 and 26848529 in the
eight-paper override were traceable to lead-approved Variant Browser
adjudications by Nate. PMIDs 10398279, 15365993, 18489799, 21356067, 22655046,
and 25802882 originated in an internal candidate re-derivation/review pass.
Those six were excluded from active Variant Browser review publishing and new
strategy-comparison membership. Four were present and removed from the live
BRCA2 snapshot; two were already absent. Nate's two papers and all 87 associated
current gold records were retained. The dated 56-paper locked predictions and
machine-readable metrics remain unchanged for reproducibility.

The replacement active manifest is the cardiac 48 plus the two approved BRCA2
papers (50 total). A PMID-filtered projection of the same locked predictions
gives carrier MAE 0.9058→0.0608 (298→20 absolute error over 329 supplied
counts), with count recall 32.64%→32.67%. Strata are essential: cardiac is
0.0491 (16/326), whereas BRCA2 collaborator-2 is 1.3333 (4/3). No model calls
were made for this scope correction. Full methods and arithmetic:
`benchmarks/count_semantics_eval/METHODS_20260811_COLLABORATOR_GOLD.md` and
`runs/20260811_collaborator_gold_50/metrics.json`.

### 2026-08-10 — Count-scope adjudication repaired the historical 56-paper error estimate; extraction predictions unchanged

This was a prospective-policy, locked-prediction error analysis, not a fresh
extraction experiment. The fixed cohort was the 48 cardiac papers in the
standard paper-eval set plus 8 BRCA2 curated-benchmark papers. Cardiac rows used
manual gold; BRCA2 used a mixed-provenance internal answer key. The 2026-08-11
audit subsequently removed six BRCA2 papers from active membership.
Prediction files were SHA-256 locked before adjudication, and all 378 supplied
carrier predictions remained byte-identical.

The intervention had six parts: define the count scope prospectively; rank
count-bearing multi-cohort/large-count claims; build compact source cards;
review the largest conflicts with GPT-5.6 Luna at xhigh; centralize the
fail-closed `gold_v2` loader used by both scorers; and audit 15 randomized,
prediction-blind source cards independently with Grok 4.5 High, Gemini 3.1 Pro
High, and Claude Fable 5 Max. The three reviewers agreed on all five headline
carrier totals and six corrected controls. Two additional controls deliberately
retained gold=3 against prediction=2, and one corrected affected count worsened
affected error by one, guarding against prediction-following adjudication.

Measured carrier MAE on the same 378 supplied counts changed from **0.8148 to
0.0794** (absolute error **308 to 30**, −90.3%). Count recall was essentially
flat (**34.02% to 34.05%**) because predictions were not added; the small change
comes from excluding one duplicate gold row. Affected MAE changed
**0.7869 to 0.7902** and unaffected MAE **0.1802 to 0.1307**. The selected
cardiac-48 slice ended at 0.0491 carrier MAE (16/326); BRCA2 ended at 0.2692
(14/52) and remains provisional.

What worked: compact ambiguity cards, explicit current-cohort rules, exact
closed-vocabulary v2 status handling, notation-aware evidence routing, and
blind negative controls. What did not work: broad missing-count recovery
grounded **0/162** completed gap checks while consuming 153,010 tokens, and two
blind cards lacked decisive source excerpts. Seven compact Luna calls consumed
27,682 tokens and 80.9 seconds, but the workloads are not an apples-to-apples
efficiency comparison.

The scorer/claim-verification changes are in `4a23b42` and are contained by
`origin/main`. The Luna route itself remains shadow-only, and compact
verification still runs before downstream figure/recovery layers; therefore
this result does not replace the canonical four-gene production headline.
Design, equations, locks, decisions, negative results, and reproducibility
pointers are consolidated in
`benchmarks/count_semantics_eval/METHODS_20260810.md`.

### 2026-08-10 — Strategy-comparison standard extended to 56 papers (+BRCA2 arm); first BRCA2 production baseline
Benchmark-surface change; the four-gene canonical headline is untouched. The
blinded paper-eval standard (`benchmarks/codex_paper_eval/`) grew from the
fixed cardiac 48 to a **56-paper manifest**
(`highcarrier48_plus_brca2_20260810.tsv`): the frozen 48 plus the 8 BRCA2 gold
papers from the curated extraction benchmark. The harness gained per-gene gold
resolution — cardiac genes score against the manual gold standard, BRCA2 falls
back to the curator-adjudicated `gold_overrides` answer key, and the resolved
path is recorded per gene in `selection.json`/`report.json` (`gold_sources`) so
the provenance difference is never silent. Seeded random sampling stays
cardiac-only. Schema-1 (production-import) predictions now lock without
per-paper token telemetry, which gvf-run structurally does not aggregate;
schema-2 harness-native runs still require it.

First BRCA2 production baseline (`runs/20260810_brca2_8_production`, same
calibrated replay as the cardiac `20260726_fixed48_production`): **variant
recall 80.9%** (89/110; cardiac production is 78.8%), paper-only view 73.6%.
Precision 18.2% is dominated by the two known subset-gold papers (26833046,
26848529 — 198 of 400 FPs; curator follow-ups open), so treat BRCA2
precision/count-MAE as provisional. Counts: carriers 41% supplied / MAE 0.31,
affected 34% / 1.38, unaffected 34% / 0.32 — same commit-rarely-but-accurately
shape as cardiac. Detail: `runs/20260810_brca2_8_production/COMPARISON.md`.

### 2026-07-20 — Trust, provenance, and gold-integrity hardening (#161–#165); recall headline unchanged
A run of protocol changes that harden **trustworthiness and BRCA-readiness**
rather than four-gene recall. All were designed gold-free / additive /
scorer-invariant, so the canonical four-gene headline is **unchanged**
(86.2% unique-variant, 81.2% variant-row, 0.614 carriers MAE — see the trajectory
table). The point of this arc is *honesty and generalization*, not a recall
number: it makes the pipeline safe to trust on non-cardiac genes (BRCA1/BRCA2)
where the old cardiac-tuned heuristics silently fabricated penetrance.

- **#161 — Live gold sync from Variant_Browser.** GVF now pulls the human-
  adjudicated approved gold from the Azure-backed review machine API into a
  versioned SQLite cache (immutable snapshots, per-sync change log,
  reviewer/approver identity, reversible exclusions; native JSON fields
  normalized on ingest). Raw/disputed/withheld/stale/checksum-invalid inputs
  fail closed.
- **#162 — Generalized table-role validation.** The table router now rejects
  row-ID, population-frequency, cohort-denominator, and clinical-measure columns
  by class (not per-gene) and records the selected column + count type — directly
  attacks "table numbers pulled from the wrong column."
- **#163 — Versioned Azure gold snapshots + scoring tiers.** Cardiac / all /
  noncardiac scoring tiers; required-sync scoring reads the selected tier for
  recall/precision/MAE/RMSE; hardened tier filtering + bulk exclusions.
- **#164 — Source-grounded per-paper final checks.** The default-on Step 3.8
  final check must quote the source; returned quotes are programmatically verified
  against the paper (same-table validation for header/row fragments) before a
  finding can affect trust. Step 3.9 deterministically composes only source-
  verified objective count/phenotype contradictions; weak "unsupported count"
  findings stay advisory and never mutate raw counts.
- **#165 — Study-design-aware counts + provenance honesty** (the coworker BRCA
  critique). `trust_gate` **tg3**: `negative_count`, full-partition arithmetic
  (a fully-specified affected+unaffected+uncertain that ≠ total is quarantined),
  and `implied_unaffected_zero` — a *derived* 100%-penetrance claim
  (unaffected=0 with affected=total, unsourced) in an affirmatively
  cohort/biobank/case-control/cascade study is soft-quarantined on the
  **unaffected field only** (dormant on proband/unknown-design papers, so 0 new
  cardiac quarantine, verified on KCNH2). Plus `variant_papers.source_notation`
  (verbatim as-reported variant string beside the normalized IDs); a prompt that
  decouples count from phenotype (label AFFECTED only when disease is stated;
  never assume an unaffected count); a penetrance/segregation/cascade discovery
  lane + priority signal; and the vertical supplement-catalogue parser no longer
  asserting "pathogenic" per row. Full offline suite 1214 passed; CI green.

Deferred to a **measured** pass (flip source-free `unaffected=0`→null and
evidence-gate `affected=patient_count` in the deterministic parsers; flip the
count-classifier/guard defaults off→flag) — believed gold-neutral but they touch
always-on, *scored* count defaults, so they need a live cardiac re-extraction +
rescore first. Tracked in `docs/AUTONOMY_ROADMAP.md`.

### 2026-07-12 — Four-gene idempotent supplement reconciliation and SCN5A gain
Closed the local supplement-fold gap across KCNH2/KCNQ1/RYR2/SCN5A from 289
papers to **0** (1,577/1,577 papers with convertible supplements folded).
Elsevier acquisition now reconciles individual `mmc` files rather than treating
"any supplement exists" as paper completion, reuses matching supplements across
sibling gene corpora, folds changed sources immediately, and keeps supplement
recovery separate from article-body recovery. The live pass recovered 64 missing
files across 49 papers and updated 427 contexts without re-downloading bodies.

Acceptance-gated re-extraction promoted only SCN5A (PMIDs 12193783, 20541041,
23973953, 29017927): SCN5A unique variants **1020→1027**, rows **2432→2461**,
and PMID coverage **619→622**, with carriers/affected MAE slightly improving and
unaffected MAE holding. KCNH2, KCNQ1, and RYR2 candidates regressed recall or
count coverage and were not promoted. Fresh aggregate: unique variants
**2596/3010 (86.2%)**, rows **5546/6833 (81.2%)**, carriers MAE **0.614**.
Grok and Claude CLI reviews informed the per-file completion model and the
supplement-only acquisition route.

### 2026-06-22 — Annotation-table guard: blank-cell wrong-gene + gnomAD-count-as-carrier (PMID 33013630)

**Garbage-source warning.** PMID **33013630** ("Are Variants Causing Cardiac
Arrhythmia Risk Factors in SUDEP?") is a **hypothesis/review**. Its Table 1 has
columns `Gene | Variant | gnomAD allele count | SIFT | PolyPhen-2 | References`
and **zero patient/carrier data** — it is variant *annotation*, never primary
carrier evidence (extraction rule 4). Treat any carrier counts sourced from this
PMID as invalid.

Two deterministic `pipeline/table_router.py` bugs were turning this annotation
table into carrier evidence (both hit *every* gene, including no-gold targets):
1. **Blank Gene cells (markdown rowspan) were not inherited.** Gene-grouped
   tables name the gene once and leave continuation rows blank; those rows were
   stamped with the *target* gene instead of the real one. So HCN4 `Val759Ile`,
   HCN2 `Pro802Ser`, SCN5A `Ala572Asp`, AKAP9 `Arg2607Gly` … all leaked into
   KCNH2. The flagged symptom was **KCNH2 `Val759Ile` = 870 affected / 0 / 870**
   — the 870 is HCN4's *gnomAD allele count*.
2. **`_looks_like_row_level_clinical_list` fired on the caption's clinical cue
   alone**, minting 1 inferred carrier per annotated row even with no subject
   column.

**Fix (landed in code, gold-free, generalized to the whole class):**
forward-fill blank Gene cells before the gene-filter; and an **annotation
table** — one whose only quantitative columns are variant annotation
(population-frequency allele counts like gnomAD/ExAC/TOPMed **or** in-silico
predictors like SIFT/PolyPhen/CADD/REVEL) with **no subject column** — no longer
infers a carrier per row, regardless of a clinical caption or "score" cue. The
current extractor returns **0** variants from this table (and from a
prediction-score-only table such as `REVEL score | CADD score`). 4 regressions
added in `tests/unit/test_table_router.py` (incl. a guard rail that a genuine
proband list with no annotation columns still infers); full offline suite green
(958 passed / 53 skipped). The literal 870 was already nulled in canonical
`02_strict` by the earlier count-outlier guard; the code fix stops the whole
class at the root.

**Did a good source do a good job? Yes — dropping 33013630 loses zero signal.**
The only genuine KCNH2 variants this review name-drops (`Arg744*`, `Gly924Ala`,
"identified in a SUDEP patient") are redundantly and far better captured by real
primary sources GVF already extracts well, e.g.:
`Arg176Trp` 25+ papers (incl. 19160088=128, 16754261=32/60, 21244686=88),
`Arg744*` (11802537=7, 22338672=1/3), `Gly924Ala` (**38370760**=65),
`Gly749Ala` (38370760=41), `Arg1047Leu` (38370760=67, +10 more). PMID
**38370760** is a standout high-quality cohort table GVF extracted cleanly with
affected/unaffected splits.

**Residual (not yet cleaned — see `TASKS.md`):** the May-29 canonical KCNH2
(21 vars from this PMID: 9 sole-source FP incl. `Val759Ile`, 12 with bogus
counts) and KCNQ1 (14 vars) DBs still carry this contamination; SCN5A/RYR2 are
clean. The live `Val759Ile=870/0/870` row also persists in the stale
`validation_runs/20260518` copies. Un-ingesting PMID 33013630 (the fixed
extractor yields 0 for it) is a precision/FP cleanup deferred to the next refresh.

### 2026-06-22 — Docs source-of-truth cleanup
Consolidated the recall docs so there is no competing "next-run plan" surface:
`TASKS.md` now owns the active Exact-Match Recovery Plan, `RECALL_STATUS.md` is a
short current metrics/failure-split snapshot, and this file owns the dated recall
trajectory. The embedded `RECALL_STATUS.md` session log and stale 2026-05-29
plan were removed from the live status file; their substantive benchmark history
is represented by the timeline entries below.

### 2026-06-12 — Targeted lands extended to the remaining three genes
After the KCNQ1 headline land, `scripts/targeted_land.py` was run on the other
three canonical genes. SCN5A PMID 19716085 promoted a cleaner re-extraction
(+1 unique variant, +4 variant rows; SCN5A **86.3%→86.4%**, and its carriers MAE
improved **0.489→0.454** as over-counted rows were replaced). KCNH2 PMID 32681117
and RYR2 PMID 24136861 each found a candidate whose re-extraction *held* recall —
promoted as cleaner, non-regressive (gold-gated, no recall/row/MAE regression).
Four-gene aggregate **86.0%→86.1%** unique (2591/3010), rows **80.7%→80.8%**
(5518/6833), carriers MAE **0.634→0.615**. Each gene backed up as
`<GENE>.db.before_targeted_land.db` before promotion.

### 2026-06-12 — PDF-linearized table reconstruction → iter-2 quality gate/selector → fast targeted land
PDF supplement tables that fold in linearized (one cell per line) are now
reconstructed into delimited rows before extraction (`ExpertExtractor.
_augment_pdf_linearized_tables`), with a post-extraction cDNA↔protein backfill.
The replay gate/selector were generalized to be **no-gold-safe**: the gene-scoped
deterministic table parse is the structural baseline — a fewer-row re-extraction
is accepted only if it does not lose paired variants and covers ≥85% of the
deterministic parse's positions (over-extracted prior → drop the excess; lossy
under-extraction → reject). Root insight: the blocker was never that extraction
dropped protein — the `refresh_run_db` count gate preferred a stale over-counted
cDNA-only extraction (KCNQ1 30758498: 182 rows, recovers 34/183 gold) over a
clean paired one (100 rows, recovers 85/183). Validated cross-gene (fires on
KCNQ1 + an untuned RYR2 paper; declines SCN5A 0/120). `scripts/targeted_land.py`
lands a single paper's win in **minutes not ~1h** (scan → bridge only candidates
→ re-extract+gate → surgical layer-preserving inject → gold-gated promote).
Landed KCNQ1 PMID 30758498 → **KCNQ1 87.9%→90.5% unique** (crosses target),
aggregate **85.5%→86.0% / rows 79.9%→80.7%**, gated (recall+row-recall+MAE),
backup `KCNQ1.db.before_targeted_land.db`. 787 unit tests incl. a non-cardiac
generalization test. Codex (gpt-5.5, read-only) reviewed the gate/selector design.

### 2026-06-12 — Source-layer backfill + cheap notation junk gate
Added a shared source-layer classifier, explicit `variant_papers.source_layer`
backfill for the four canonical DBs, and a scorer/migration reject for obvious
figure/regex-table junk: gene-symbol-as-variant, <=2-character protein strings,
and residue prose. Backups were written as
`.before_source_layer_20260612_093534` before any DB mutation. Re-scoring the
canonical DBs and the backups (fallback inference, no `source_layer` column)
produced identical aggregate recall/MAE/precision blocks, confirming the scorer
prefers the explicit column without changing semantics.

Recall and MAE were unchanged: uniqV **2572/3010 (85.4%)**, rows
**5423/6833 (79.4%)**, carriers MAE **0.614**, affected MAE **0.523**,
unaffected MAE **1.219**. The junk gate dropped 64 raw rows before scoring
(41 extra-on-gold-PMID rows, 8 counted extras). Headline counted precision is now
`5423/(5423+1660)` = **76.6%**; the loose raw gold-PMID upper bound is
`5423/(5423+13642)` = **28.4%**. The old `manual_or_legacy` bucket is now
`llm_text`.

### 2026-06-11 — Canonical rescore + precision decomposition
Fresh `scripts/run_recall_suite.py` run against the four canonical DBs confirmed
the current aggregate: uniqV **2572/3010 (85.4%)**, rows **5423/6833 (79.4%)**,
PMIDs **1274/1502 (84.8%)**, carriers MAE **0.614**, affected MAE **0.523**,
unaffected MAE **1.219**. Precision-vs-gold-PMIDs remains a false-positive
upper bound at **28.4%**, but decomposition shows only **1668/13683** extra
rows on gold PMIDs carry counts, giving `precision_vs_counted_gold_pmids`
**76.5%**. Added `variant_papers.source_layer` plus per-layer precision output
so ClinVar/PubTator/figure/linker rows are auditable without a manual sample.
Confirmed the MAE non-regression land gate already existed; fixed the stale
history note that claimed it was still missing.

### 2026-06-06 — Duplicate-penetrance idempotency fix (carriers MAE 1.274→0.614, recall preserved)
The 2026-06-05 `refresh_recall` re-extraction lifted recall (uniqV 83.8→85.4%,
rows 78.3→79.4%, patients 80.6→82.1%) but **spiked aggregate carriers MAE
0.882→1.274** — 94% of it KCNQ1, ~98% of that a single paper (PMID 32893267, the
Lahrouchi 2020 LQTS exome cohort). Root cause was **not** junk variants from
no-patient-data papers: the migration wrote one `penetrance_data` row per
supplement-table appearance of a variant (that paper lists each variant across
Table S4 + Table S14 × two ACMG schemes), and the scorer **sums** the rows linked
to each (pmid, variant) — so V254M scored 4× gold (100 vs 25). The count-outlier
guard can't catch it (uniform inflation lifts the per-paper median too, so nothing
trips the >10× rule) and the land gate checks only unique-variant recall, never
MAE, so it promoted silently.
- Fix is idempotency at the write path: exact-duplicate insert guards in
  `migrate_to_sqlite.insert_variant_data` for penetrance/individual/functional/
  phenotypes/variant_metadata, so re-migration or a variant repeated across table
  cells never writes a second identical row. Back-fill for DBs built before the
  guards: `dedup_existing_rows` (`scripts/dedup_db.py`).
- Canonical DBs deduped (backups `<GENE>.db.before_dedup.db`): aggregate carriers
  MAE **1.274→0.614** (below the 0.882 baseline), recall unchanged. Per-gene
  carriers MAE: KCNH2 0.860, SCN5A 0.489, KCNQ1 3.61→**0.897**, RYR2 0.323.
  Removed exact dups: penetrance 6883, phenotypes 7431 across the four DBs.
- Tests: `tests/unit/test_migrate_idempotent.py` (4) + the migration/scoring suite
  (125) green.
- Follow-up landed 2026-06-06: `refresh_recall` now has an MAE non-regression
  land gate (`_promotion_decision`) requiring recall hold plus no carriers,
  affected, or unaffected MAE regression before promotion.

### 2026-06-05 — Supplement acquisition: the real recall lever (+1.6pp uniqV)
Recon (`docs/SUPPLEMENT_ACQUISITION_PLAN.md`) re-framed the problem: the
Cloudflare-blocked publishers (Karger 0.3% / Sage 0.0% of the gap) are
near-irrelevant; the leak was that the **Elsevier full-text API fetches body
only**, dropping the `mmc` supplement mutation tables (~31% of the gap), and the
re-fold layer that makes on-disk supplements visible to Tier-3 was never wired
into the refresh path.
- Wired the supplement re-fold into `refresh_run_db` (Phase 0, no-network) + a
  nested-zip fix + a fold-gap QC counter.
- Added `ElsevierAPIClient.download_supplements` (mmc refs from the authenticated
  XML → open `ars.els-cdn.com` CDN) + `scripts/fetch_elsevier_supplements.py`.
- **Solved the #1 single blocker, SCN5A 29325976** — flagged 2026-06-01 as 87
  missing variants behind a "Cloudflare-blocked `mmc1.docx`". The supplement was
  in fact openly served on the ScienceDirect CDN; fetching + folding +
  re-extracting recovered **64 of 87** variants.
- Batch over the addressable Elsevier papers: 16 gained supplements; re-extract
  recovered 103/126 of their missing variants (per-paper proxy: +175 total).
- **Landed in the canonical DBs** via surgical injection (preserving
  clinvar/pubtator/figure layer rows): aggregate uniqV **82.2%→83.8%** (+50),
  rows **75.5%→78.3%** (+190), patients 77.8%→80.6%, carriers MAE 0.910→0.882.
  Nothing regressed. Backups: `{gene}.db.before_supplements_20260605.db`.
- Figures (the prior day's experiment) gave **0 recall lift** — the gaps are
  splice/intronic variants in supplement tables, not figures. Honest negative.
- T6 (Wiley/Springer supplements) investigated → access-blocked: Springer API key
  is off in `.env`; addressable Wiley DOIs return TDM 403. Reactivates when keys/
  access are restored.

### 2026-06-04 — Corpus consolidation, dashboard, figure fetch (0 recall)
- Consolidated all fetched source into `corpus/<GENE>/<PMID>/` + INDEX
  (6,382 papers), idempotent never-downgrade builder, corpus-as-cache for
  `gvf-run`.
- Static provenance/coverage/adjudication dashboard (`gvf dashboard`).
- Caption-triage à-la-carte figure fetch: 313 OA figures fetched; **0 gold
  recall lift** — confirmed the recall gap is supplements, not figures.

### 2026-06-01 — Acquisition replay & no-gold source QC (per-gene diagnostics)
Per-gene acquisition experiments on separate run dirs measured KCNH2 ~84.15% and
SCN5A ~84.19% uniqV (figures-skipped) after fetched-source replay + ClinVar/
PubTator. Diagnosis flagged **SCN5A 29325976** as the single largest gap (87
variants in a blocked supplement) — solved 2026-06-05. These were diagnostic runs
on `01_off`/turnkey dirs, not all consolidated into the canonical DBs.

### 2026-05-29 — Matcher bridge + count-outlier guard (+0.8pp uniqV, MAE 1.055→~0.90)
- `cli/compare_variants.py`: cDNA↔protein substitution bridge (matches `Y51X`
  gold to `c.153C>A` extracted by implied codon).
- `pipeline/extraction.py`: scope gene-column-less tables by caption (stops
  multi-gene leakage; PMID 26669661 161→24 SCN5A).
- Count-outlier guard cleared study-wide-N values (96 across 28 PMIDs): MAE win,
  no recall change. KCNQ1 was the dominant offender (carriers MAE 2.916).

### 2026-05-26 — SUA source-replay sweep + rollback + recovery (62.6%→81.4% uniqV)
The single biggest jump. Acceptance-gated source replay over the
`source_unbound_available` pool (147 PMIDs), then per-PMID rollback (restore the
higher-variant extraction), DB rebuild, and DB-observed ClinVar/PubTator
recovery. KCNQ1 moved 43.1%→84.2% (LQT supplement parser + native table shapes);
KCNH2 68.3%→82.6%.

### 2026-05-21 — Elsevier insttoken unblock (foundational acquisition win)
Vanderbilt institutional `X-ELS-Insttoken` installed; 242 of 246 previously-
paywalled Elsevier articles across the cardiac genes returned full text. This is
the credential the current cardiac-gene baselines depend on.

### 2025-11-18 → 2026-05 — Pipeline build-out (pre-systematic-benchmark)
Discovery → harvest → Tier1/2 filter → Tier3 extraction → migrate → recall
scoring pipeline; publisher routes (PMC, Elsevier/Wiley/Springer APIs, browser
recovery); gold-standard builders; the recall suite + MAE foundation. Systematic
four-gene recall benchmarking began ~2026-05-25.
