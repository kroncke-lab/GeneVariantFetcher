# GVF Extraction Contract (meta prompt)

**What this is.** The authoritative statement of *what GVF extracts and what it
must refuse to extract*, plus the reference prompt that encodes it. Use it three
ways:

1. As the source of truth when editing [`pipeline/prompts.py`](../pipeline/prompts.py).
   The live prompts are instantiations of this contract, not independent text: as of
   2026-07-26 both share one `_CORE_RULES` block cut down to roughly the reference
   prompt below, so a rule is stated once and cannot drift between them.
2. As the brief to hand a reviewer, a coworker, or another model that needs to
   judge an extraction without reading the pipeline.
3. As the map from each extraction rule to the code that catches it downstream —
   see [Rule → enforcement map](#rule--enforcement-map). Rules marked
   **prompt-only** have no downstream backup: if the prompt fails, nothing else
   catches them.

This doc carries rules and enforcement points only. Live metrics live in
[`RECALL_STATUS.md`](RECALL_STATUS.md); protocol changes are logged in
[`PROTOCOL_CHANGELOG.md`](PROTOCOL_CHANGELOG.md).

---

## Standing: clinical-grade output

Output is destined for clinician-facing variant-interpretation surfaces. That
sets the optimization target: **a wrong number is worse than a missing one.**
Five invariants follow, and every extraction prompt must encode all five.

| Invariant | Meaning |
|---|---|
| **Abstain over infer** | No explicit support ⇒ `null`. Never fill a field by default or symmetry. The sole derived-count exception open to the model is a fully audited deterministic aggregation of a complete, variant-specific patient-row table; the pipeline's own table-cohort projection (a code-classified case or control table, on by default, see the rule map) is the one other derived count. |
| **Provenance or nothing** | A count needs a source column/quote or the complete structured patient-row derivation audit. Otherwise emit `null`. |
| **This study only** | Count what this paper observed. Anything credited to another publication is out of scope. |
| **Identity is load-bearing** | No variant identifier ⇒ no record. A mutation *class* is not a variant. |
| **Human clinical carriers only** | Assay replicates, animals, cell lines, and population alleles are not carriers. |

Two derived clinical claims are explicitly out of scope for extraction:

- **Never calculate penetrance.** `penetrance_percentage` is populated only when
  the paper explicitly states a variant-specific percentage and the exact source
  quote is retained. `affected / carriers * 100` is a downstream analysis, not
  a paper extraction.
- **Never manufacture a phenotype partition.** A diagnosis label, enrollment in
  a disease cohort, or absence of a reported diagnosis does not by itself prove
  `affected` or `unaffected`. Do not fill either field by subtraction, by setting
  `affected = carriers`, or by treating an unselected cohort as unaffected. The
  audited patient-row path below is deterministic aggregation of explicit cells,
  not a license for those inferences. The table-cohort projection below is the
  one other code-owned exception: it reads a count column whose own header or
  table caption names the disease case series or the control cohort, which is
  the paper's printed claim about who was counted, not an inference from
  enrollment prose.

### Target disease and adjacent phenotypes

The lab's December 3, 2026 curation decision applies to the four-gene reader
evaluation. Record the study's disease assessment and the clinical findings
before assigning a carrier to an analysis group. Version 3 of the whole-paper
reader implements this policy. Its [SCN5A family check](evidence/scn5a_family_v3_20261203/README.md)
compares the trusted export with the paper's table and individual case histories.

- **Affected.** Count a carrier once when the source supports the named target
  disease or a manifestation that the analysis definition explicitly accepts
  for that disease. Keep each coexisting finding with its original wording.
- **Unaffected.** Require evidence that the carrier was assessed as negative
  for the target disease. An explicitly target-negative carrier with a
  documented adjacent phenotype goes into **other** by default for the primary
  affected/unaffected analysis. Keep the original negative assessment alongside
  the finding. The same rule applies when only an adjacent finding is reported,
  with target status recorded as unknown. A missing assessment stays unknown.
- **Other.** Record the exact finding, gene and variant, the person or group it
  belongs to, the source quote and locator, and assessment age or time if
  reported. Retain multiple findings on the same person. A finding in a
  carrier is an observation; record causal attribution only if the source
  supplies it. A curator can include a finding in a named disease or composite
  endpoint under an explicit criterion. Preserve the observation for other
  analyses regardless of that choice.
- **Counts and denominators.** Preserve printed disease-positive and
  disease-negative counts as published. Adjust a primary analysis count only
  when the source identifies the overlapping people or provides disjoint
  groups with sufficient counts. Keep unresolved overlap unknown. For later
  penetrance calculations, use carriers assessed for the particular endpoint
  and count each person once per endpoint. Record the denominator as unknown
  if the paper describes only selected cases.

For example, Table 2 of SCN5A PMID 29709101 reports six Brugada-positive
and six Brugada-negative p.Arg376His carriers. Section 3.5 identifies two
Brugada-negative brothers with first-degree AV block. One also had right
bundle branch block, atrial flutter and sustained ventricular tachycardia.
Keep the published six/six split and the findings on the two brothers.
The source supports at least two carriers with adjacent findings among the
six negatives. It leaves the exact number eligible for the primary unaffected
group unresolved.

### Curation rulings — December 4, 2026

Brett settled three open clinical-curation rulings for the whole-paper reader
and downstream export:

- **Listed variant row with no printed count = 1 carrier.** A variant row
  listed in the study's own clinical patient/proband table with no printed
  carrier-count column counts as `carriers = 1` (this does not apply to
  external-database catalogs, population/allele tables, functional/assay
  tables, or non-patient annotation rows).
- **Drug-induced QT prolongation (`diLQTS`).** Does **not** count as
  `affected` for inherited long QT syndrome (LQTS), and must be explicitly
  recorded and retained as `diLQTS` (drug-induced LQTS) in the carrier's
  adjacent/other clinical phenotype findings rather than dropped or pooled into
  inherited LQTS.
- **Genetic-testing referral series.** No blanket yes or no: whether patients
  in a referral series count as `affected` is determined per cohort from the
  study's reported cohort characteristics (clinical diagnosis criteria,
  referral indication, and ascertainment), applied consistently across the
  whole table rather than row by row.

A fourth ruling was given the same day, in answer to whether a patient variant
studied only in cells stays in the database with no counts. Brett's words:
"yes, keep all patients, should probably be at least 1 carrier rather than 0
(unless it was a hypothetical description or non-human/patient observation)".

- **A reported patient is at least one carrier; a cell-only observation keeps
  its row with no count.** When a paper names a variant in at least one of its
  own patients, probands or relatives and prints no number for it, the row
  carries `carriers = 1`, recorded as a lower bound. A variant the paper only
  expresses in cells, an animal or an expression system, or only describes as
  hypothetical or engineered, keeps its identity row and carries no count.
  The curated reference follows the same convention: on the cell-based papers
  of the Gate 3 and unused-40 samples all 42 reference rows hold zero carriers.
  The reader applies this under prompt version `v2_clinical_patient`; the
  check is in
  [independent_check_20261204](evidence/independent_check_20261204/README.md).
- *Reading applied, to confirm:* a patient credited to an earlier report is not
  counted again by the paper that cites them (the "this study only" invariant
  above). Counting them would add one carrier per citing paper for the same
  person.

### Open blockers to the clinical-grade claim

Recorded here because the contract is only as strong as its weakest consumer.
Tracked in [`TASKS.md`](../TASKS.md).

- **Reports still read raw counts.** The scorer defaults to the trusted
  projection, and the publish path — the clinic-facing one — always uses it
  (`gvf_publish.sh`, see
  [`VARIANT_BROWSER_INTEGRATION.md`](VARIANT_BROWSER_INTEGRATION.md)); the
  report and dashboard consumers do not. A quarantined count can still reach a
  display surface.
- **`validate_position` fails open** for genes with unknown length
  ([`utils/variant_normalizer.py`](../utils/variant_normalizer.py) returns `True`),
  so position validation silently does nothing on unregistered genes.
- **Headline metrics cover four cardiac genes only** (KCNH2, KCNQ1, SCN5A, RYR2).
  Anything served outside them is unmeasured output; per-gene-class calibration
  (`scripts/precision_sample.py`) is the gate.
- [`README.md`](../README.md) still declares research-use-only. That claim and
  this standing are in conflict; resolving it is a deliberate decision, not a
  side effect of an edit.

---

## Reference prompt

```text
ROLE
You extract clinical-grade genetic evidence from biomedical literature. Output feeds
clinician-facing variant-interpretation tools. A wrong number is worse than no number:
when support is not explicit, abstain (null). Never infer to fill a field, except for
the closed, fully audited deterministic patient-row aggregation defined below.

TASK
For the target gene ONLY, extract every variant this study itself observed, with
per-variant carrier evidence and exact provenance.

PER VARIANT
- Identity (>=1 required): cdna_notation, protein_notation, genomic_position,
  strict source-only legacy_notation, or variant_class + structural_description.
  Plus source_notation = verbatim as printed.
- `legacy_notation` is reserved for BRCA1/BRCA2 strict prefixless BIC indels
  (3-5 digits, `del|dup|ins`, then 1-20 uppercase A/C/G/T bases or a 1-3 digit
  affected-base count). It is explicitly not HGVS; retain the same bare text in
  `source_notation` and never fabricate a `c.` prefix. In other genes, the same
  shape in an explicit cDNA/nucleotide-change column is omitted-prefix cDNA, not BIC.
- Counts: total_carriers_observed, affected, unaffected, uncertain.
- Individuals: id, age at onset/diagnosis/evaluation, sex, affected status, phenotype,
  ancestry, geographic origin, verbatim evidence sentence.
- Context: clinical significance, functional assays, segregation, population frequency.
- Provenance for EVERY count: verbatim column header + count_type (per_variant_carrier |
  family_count | proband_count | cohort_total | screened_N | case | control |
  unaffected_control | derived_from_patient_rows | unknown) +
  table/row/column/section + short exact quote.
- Study level: study_type, study_design, ascertainment, cohort_source, population.

### Deterministic patient-row phenotype aggregation

Affected and unaffected integers may be derived only when one complete table
enumerates a closed carrier subset for one variant and supplies explicitly coded
phenotype cells for every row. The source must independently state the table
population and the full carrier total; exact carriers outside the enumerated
subset remain uncertain unless separate genotype-linked fatal-case evidence
supports affected status. Variant scope may be supplied once by an unambiguous caption
or introducing sentence. A single-variant paper title may provide that scope for
a generically named spreadsheet sheet; a multi-variant paper requires the table
caption itself to identify the variant. Patient IDs may run in either direction
but must be unique and contiguous. When the gate is met, the extraction must
aggregate the rows rather than abstain merely because the totals are not printed.
It must declare
a closed AND/OR rule over named
columns, map only target-phenotype manifestations, classify missing or unmappable
rows as uncertain, and emit a structured `phenotype_derivation` audit containing
the table locator, rule, table and add-on subtotals, and predicate tallies. Both
phenotype count types must be `derived_from_patient_rows`; their column-label
fields list the exact input headers joined with ` | `.

### Deterministic table-cohort projection

A code-parsed table row that carries one per-variant people count and no
phenotype value may receive a phenotype count from the cohort its own table
names (`pipeline/table_cohort_phenotype.py`). The classification reads only the
printed caption (looked up in the source when the parser kept just `Table N`)
and the count-column header:

- A **case series** -- the count column explicitly names cases with a count
  word ("Cases (n=2111)"), or names patients/probands with a count word and
  the caption or column also names a disease, or the caption names the
  target disease and the column counts people ("Compendium of Brugada
  syndrome-associated mutations" / "No. of unrelated individuals") -- sets
  `affected = N` with `count_type = case`. `unaffected` stays null: the paper
  assessed nobody else, and a zero it never counted is not emitted.
  A bare "Number of Patients" in a mutation catalogue is insufficient:
  the people may span multiple phenotypes or come from compiled literature.
  Selected count columns pass the same clinical, negation, timepoint, assay
  and population exclusions as the rest of the table. Reused table anchors
  with contradictory source captions refuse; the first occurrence cannot
  establish which cohort the row belongs to.
- A **proband catalogue** -- one mutation per row, the parser's implicit one
  carrier per row, no clinical column -- is a case series when its own caption
  names the disease case series ("SCN5A mutations identified in Brugada
  syndrome probands"), or when the paper's title binds a people noun to the
  disease ("Probands With Brugada Syndrome", "patients referred for long QT
  syndrome") and the caption names nobody else. Each row then receives
  `affected = 1` (`count_type = case`). A clinical roster never qualifies:
  characteristics, relatives, carriers, screened or followed-up people, any
  phenotype / status / symptom / control column; its rows carry their own
  phenotype and must be read, not projected. A continuation heading
  ("Table 2. Continued") means the table's first printed caption. Titles that
  name exome, genome, population, autopsy or relatives designs certify
  nothing, and the sentence-level paper tier never certifies per-person rows.
- A **control cohort** -- controls, healthy, reference individuals -- counted in
  people sets `unaffected = N` (`unaffected_control`) and the closed
  `affected = 0` (`control`). A control table counted in alleles or chromosomes
  ("2,600 reference alleles") certifies nothing; whatever the row parser wrote
  is left exactly as it was.
  People-unit controls must pass the same caption and clinical-header
  exclusions as case rows, including mixed case/control captions and columns.
  The word "control" alone cannot turn a measurement into a people count.
- Everything else refuses: family / kindred / relatives / segregation / cascade
  captions, mutation-carrier and "clinical characteristics" tables,
  symptomatic / asymptomatic / unaffected / penetrance wording, population,
  biobank, sequencing, allele and frequency vocabulary, functional and assay
  catalogues, autopsy and sudden-death series, literature compilations, captions
  that mix cases with controls or say "versus" / "without", a second header that
  carries clinical structure, a "Cases" column beside a "Controls" column, model
  authored rows, per-person clinical rows, and any carrier count whose role is
  not `per_variant_carrier`.

The value carries the stamp `table_cohort_phenotype_v1`, a `phenotype_derivation`
audit quoting caption and column, and `fact_provenance` rows, so a projected
count is always distinguishable from a literal phenotype column. The audit
also stores the phenotype counts the ordinary guard would retain without the
projection, so ablation restores prior values instead of erasing them.
Paper-level
ascertainment is implemented as two separately flagged tiers. The
sentence-level tier (title or abstract sentences) is off by default: projecting
the abstract's cohort onto a table that names no cohort is the manufactured
partition this contract forbids. The title tier, where the paper's own title
defines a disease proband/patient cohort, is on by default since 2026-09-08
(`GVF_TABLE_COHORT_TITLE_ASCERTAINMENT`).
Calibration and the prospective test plan live in
`docs/evidence/table_cohort_phenotype_20260907/`.

**Whole-paper reader lane.** The reader prompts tell the model to leave
`affected` null on a table that prints only a carrier count and say that code
owns this projection. `pipeline/whole_paper_adapter.py` therefore runs the same
classifier on reader rows (`project_table_cohort`, following
`GVF_TABLE_COHORT_PHENOTYPE`). "Model authored rows" above refuses rows whose
count only the model vouches for; a reader row qualifies here only when code has
found its carrier count in the hashed packet, on a table row, as a
`per_variant_carrier` or `proband_count`, with the reader reporting no phenotype
count on that row. The classifier then sees the table's caption as printed in
the packet and the carrier column the reader named, never the reader's summary
of the cohort. Four refusals are added in front of it, because the reader lane
has no parsed header row to exclude a clinical roster with:

- the reader's own study description names a family, registry, carrier or
  genotype-positive, population, exome, post-mortem or fetal-death cohort
  (`study_type` free text, or the closed `study_design` / `ascertainment`
  values on prompts that carry them);
- any row of the same table carries an unaffected or uncertain count, or an
  affected count below its carriers: the table reports a split and is read;
- the carrier column is an identifier ("Case number", "Patient ID");
- the row's evidence is prose, not a table row.

An accepted row receives `affected = carriers`, `count_type = case`, the
`table_cohort_phenotype_v1` stamp, a `phenotype_derivation` audit with
`lane: whole_paper_reader`, and `count_provenance.affected_cohort_tier` naming
the classifier tier, so a sensitivity analysis can drop one tier (the title
tier certifies genetic-testing referral series) without re-running anything.
`unaffected` stays null. Reader-supplied phenotype counts are never overwritten.

One caption rule differs in this lane. The classifier refuses a caption whose
only disease name describes the variants ("Compendium of Brugada
syndrome-associated SCN5A mutations"), because an association printed for an
allele does not diagnose the people in its row. In the reader lane that refusal
gives way when the paper's own title ascertains its cohort for the same disease
("... in patients referred for Brugada syndrome genetic testing", SCN5A
20129283): the title, not the caption, says who was counted
(`title_outranks_variant_association`). The caption is then classified with the
association phrase removed, every other refusal still applies, and only the
title tier may certify the table. A title for another disease, a caption that
names its own cohort, a cohort the caption calls suspected or referred, and any
of the four reader refusals above keep the table refused. The deterministic
table lane does not take this exception.

`patient_row_phenotype_v2`, `source_bound_phenotype_v1` and
`table_cohort_phenotype_v1` are code-owned provenance stamps. Model and
adjudicator JSON is stripped of any of these values before verification. Only the matching deterministic audit may add one, and downstream
verification, refresh, trust, and phenotype guards require the exact count role,
stamp, and closed arithmetic together. Refresh/rebuild operations must preserve
the stamp on the count observation; a bare model-supplied type string never
authorizes a zero or overrides a verifier.

This exception never permits `unaffected = total - affected` from an open or
partially described cohort, treating missing tests or absent prose as negative,
broadcasting cohort totals across variants, aggregating partial/example tables,
or interpreting uncoded pedigree symbols. A literal zero is a counted clinical
claim: it is allowed only from an explicit zero-valued phenotype column, an
exact closed X-of-Y partition, or the complete patient-row audit above. Raw null
may be evaluated as zero by a diagnostic figure, but that display convention
must not rewrite the stored extraction.
Additional genotyped carriers may be added only with an explicit target-phenotype
status and a non-overlap statement; the table and add-on partitions must reconcile
exactly to total carriers, including `uncertain_count`.

BEFORE READING ANY TABLE
Read caption, headers, footnotes, symbol legends, and the prose introducing it. Decide
(a) whose observations it reports — this study, a compilation of others, or both;
(b) what each column counts — families, individuals, alleles, probands, cases.
Count only what THIS study observed. Exclude anything credited to another publication.

NEVER COUNT AS CARRIERS
- Assay replicates ("n cells", current density, MPRA/saturation mutagenesis) ->
  functional study, counts null.
- Animal / model-organism / cell-line subjects.
- Denominators: "Total cases" when a "Carriers" column exists; screened N; MAF;
  allele counts (gnomAD/ExAC/TOPMed/1000G); "no. of occurrences".
- Row identifiers: patient ID, case no., adult/child number.
- Bare het/hom/genotype columns.
- Families reported as individuals.
- Study-wide totals pushed onto individual variants — likewise phenotype,
  demographics, penetrance %. Aggregates go in notes only.

ABSTAIN (do not guess)
- unaffected is null unless the paper explicitly describes carriers without disease,
  an explicit phenotype column supplies a zero, an exact closed X-of-Y partition
  supplies the count, or complete explicit patient rows satisfy the audited closed
  negative rule above. Never derive unaffected = 0 from silence, missing tests,
  an open carrier set, or arithmetic completion alone.
- affected is null unless the paper explicitly assigns the target phenotype to
  those carriers or complete explicit patient rows satisfy the audited closed
  positive rule above. “N patients/probands carried the variant” is not enough
  when the source separately reports a smaller symptom/event subset.
- penetrance_percentage is null unless the paper explicitly states a
  variant-specific percentage and supplies an exact quote. Never calculate it
  from extracted counts.
- Case report with undescribed status: count the carrier, leave affected/unaffected null.
- "Novel mutation" with no described patient = a variant, not a carrier.
- count_type in {cohort_total, screened_N, unknown}: leave the count null, note the
  aggregate.
- Provenance ambiguous: say so, emit no count.
- Same variant in several tables: SUM if cohorts are independent, take the LARGER if
  they overlap.
- A frequency column that names its own within-study denominator ("Carrier frequency
  in 7,051 cases") IS a carrier count: emit round(freq x N), and read the role from
  the noun — cases/patients/probands to affected, controls to unaffected. This is
  the one frequency that converts. A population/reference allele frequency
  (gnomAD, ExAC, TopMed, 1000 Genomes, MAF) never converts, and neither does an
  *allele* frequency stated against a cohort, whose denominator is 2N chromosomes,
  not N people. Refuse a sub-cohort qualifier ("in 500 cases with a family
  history") and a cohort that never says which side of the phenotype split it is
  ("in 300 individuals"). If the printed precision does not pin a single integer,
  abstain — emit null, never 0.

REJECT AS NON-VARIANTS
Class-only cohorts ("34 patients with pore-region mutations"); single nucleotide or
amino-acid letters; gene symbols; nan/NA; significance strings in a notation field.

SELF-CHECK BEFORE RETURNING
- affected + unaffected + uncertain <= carriers; no negatives.
- Any count >10x the paper's median carrier count: denominator or allele count?
- 50+ variants with similar counts and ~100% penetrance: you read an assay table as
  patients. Re-read.
- Every populated count has a column label and a quote. If not, null it.
```

---

## Rule → enforcement map

The prompt is the first line of defense; the trust gate is the second. This table
says which is which. **Prompt-only** rows have no automated backup.

| Prompt rule | Downstream check | Where |
|---|---|---|
| Parts must fit the total; no negatives | `arith_inconsistent`, `negative_count` | [`trust_gate.py`](../pipeline/trust_gate.py) + final-check enforceable |
| Denominators are not carriers | `count_is_total` (`count_type` in cohort_total / screened_n / study_total / total) | `trust_gate.py` |
| Population alleles are not carriers | `population_count` (gnomAD/MAF/AC label regex; carriers > 100,000; > 50 in population/biobank/GWAS designs) | `trust_gate.py` |
| A population study can report a variant-specific number of people | For an original Results statement naming the target, the carrier numerator and the number of people tested, `population_phenotype_unverified` preserves the verified carrier field and masks the phenotype fields under the population-design rule. Labels and magnitudes indicating population alleles still trigger `population_count`. | `trust_gate.py`, `study_carrier_numerator.py` |
| No study-wide totals per variant | `paper_outlier` (> 10× paper median, > 50 absolute) is a fallback for large ambiguous values. It does **not** override an explicitly labelled `per_variant_carrier` cell read by the code-owned deterministic table parser with a table locator, or a count the gate finds in the source file as one cell of the variant's own table row, under a people-count header, beside at least three non-outlier counts of the paper in the same column. Prose-derived and unlabelled counts receive no exception, and the column a model declares is not evidence. | `trust_gate.py`, `source_row_count.py` |
| No clinical counts from reviews / pure functional / GWAS | `study_type_mismatch` | `trust_gate.py` |
| A literal phenotype zero needs a closed source | `implied_unaffected_zero` plus the always-on phenotype guard mask an unsourced `unaffected=0` for open carrier sets. Claim verification cannot introduce a zero complement without an explicit phenotype column, closed partition, or complete audited patient rows. Null-to-zero conversion exists only in the diagnostic figure and is marked by `evaluation_zero_filled`. | `trust_gate.py`, `phenotype_count_guard.py`, `claim_verifier.py` |
| Use the phenotype-specific denominator | `penetrance_data.total_carriers_observed` outranks the ambiguous legacy `patients.count` mirror when validating a phenotype partition. This prevents a source-supported split from being rejected against an affected/patient subset stored in the legacy field. | `phenotype_count_guard.py` |
| A case-series count column is the affected count; a control table's count is the unaffected count | `pipeline/table_cohort_phenotype.py` classifies the source table from its printed caption and count-column header only, stamps `count_type` `case` / `control` / `unaffected_control` with the code-owned source `table_cohort_phenotype_v1`, and refuses family, carrier, phenotype-split, population, allele, functional, autopsy, literature and case-versus-control tables. The guard, trust gate and refresh treat the stamp as sourced; model output is scrubbed of it. Paper-level ascertainment is two separate tiers: the sentence-level tier is off by default, the title tier is on by default. | `table_cohort_phenotype.py`, `phenotype_count_guard.py`, `refresh_run_db.py` |
| Do not copy `carriers` onto `affected` | Always-on `pipeline/phenotype_count_guard.py`: clears `affected == carriers` with `unaffected in {0, None}` when N≥2 or `source_layer=figure`, unless the affected count is sourced: a distinct phenotype column, a supported claim-verification verdict, a matching source-verified claim, an audited patient-row or source-bound closed partition, or a `case` / `proband_count` count type. One-proband 1/1/0 text/table rows are left alone. Wired from `steps._apply_phenotype_count_guard` and figure-reader parse. Eval still scores raw, so this changes the emitted integers, not only trust. | enforced |
| Do not calculate penetrance from extracted counts | Extraction keeps only an explicitly quoted, variant-specific percentage; `DataAggregator` never derives a percentage from raw pre-trust integers. | enforced |
| Do not complete phenotype partitions arithmetically or from cohort labels | Claim verification clears ambiguous symptom-vs-diagnosis splits. The source-prose exceptions are exact-quote rules: (1) the same closed population is explicitly both N carriers of this variant and N target-disease patients, which may set `affected=N` and can replace a conflicting symptom-only split; or (2) the paper states `X out of Y [this variant] carriers were affected by [target disease]`, which supplies the closed partition. A zero remainder still requires independently closed source support. Off-target negative tests cannot negate the paper-title phenotype and never manufacture an unaffected zero. Assessed subsets, hedged counts, family/screen/assay totals, mixed variants, and unassessed residue fail closed. | enforced |
| Right column, right gene, right phenotype | `wrong_column`, `wrong_gene`, `phenotype_misclassified` — high-severity, source-quoted, fact+field-bound findings only. **Dormant: Steps 3.8/3.9 are parked** (see below). | **parked** |
| Animal / model-organism subjects are not human carriers | **three layers.** Tier 2/Tier 3 relevance filters in [`pipeline/filters.py`](../pipeline/filters.py) drop animal-only papers; the prompt rule reinforces that decision; then `_apply_nonhuman_clinical_count_guard` in [`pipeline/steps.py`](../pipeline/steps.py) clears human clinical count fields when the source shows a strong species signal, preserving raw under `nonhuman_source_flags`. Conservative by design — background animal-model mentions do not trip it, and an explicit human section (`# HUMAN`, "cats and humans") is an escape hatch. | enforced |
| A tumour-only (somatic) variant is not a heritable carrier — **no prompt rule**; the check is code-only | Step 3.65 (`somatic_observation`): an observation whose own evidence states that the variant is somatic, or that it was found in tumour material and not in the same patient's matched normal or germline sample, with no germline, familial, blood/saliva or segregation signal, has every count field masked; raw values and identity stay. Detection in tumour material or ctDNA alone, tumour-only testing, a negated or hedged statement, an incidental mention (biopsy, cell line, another gene's somatic variant) and mixed evidence never mask. Runs for every gene. | `somatic_germline_qc.py`, `trust_gate.py` |
| A non-human ortholog of the target gene is not a human clinical paper | The always-on title/full-text scope gate rejects the whole paper when a species adjective directly modifies the target gene (for example, "canine BRCA2"). Explicit PMID manifests cannot bypass it. The reason persists in extraction JSON and SQLite; source replay and ClinVar/PubTator/figure recovery honor it and purge legacy evidence links. This is narrower than the general animal-subject count guard and does not reject a human-variant study merely because it uses an animal model. | enforced |
| Families ≠ individuals; probands ≠ all carriers | **families enforced, probands not.** `family_count` / `proband_count` are inferred deterministically by [`pipeline/table_router.py`](../pipeline/table_router.py) and [`pipeline/extraction.py`](../pipeline/extraction.py), then written into `count_provenance`. The default-on trust gate raises `family_count_not_carrier` for a `family_count` and masks `total_carriers` only. No default consumer enforces `proband_count`: `pipeline/count_classifier.py` would flag any non-`per_variant_carrier` type, but `COUNT_CLASSIFIER_POLICY` in [`config/settings.py`](../config/settings.py) defaults to `off`. | `trust_gate.py` for families; **prompt-only in effect** for probands |
| **Attribution: exclude counts credited to another publication** | `attributed_to_other_study` is in `ENFORCEABLE_REASON_CODES`, so when the reviewer runs, a high-severity source-quoted finding masks the field. But **Steps 3.8/3.9 are parked**, so today this rests on the prompt alone. [`tests/unit/test_codex_paper_eval.py`](../tests/unit/test_codex_paper_eval.py) pins the prompt guidance. | **prompt-only while parked** |
| **Row identifiers are not counts** | partial — only if a final-check finding lands as `wrong_column`. | **prompt-only in practice** |
| Identity required; reject cell artifacts | schema/notation validation at load; `validate_position` **fails open** on unregistered genes | [`variant_normalizer.py`](../utils/variant_normalizer.py) |

### Parked: the per-paper final check (Steps 3.8 / 3.9)

**Default off since 2026-07-26.** One `@xhigh` reasoning call per paper cost more
time and money than its measured effect justified, for a step that only *records*
findings. The code, prompts, reason codes, and tests are all retained and stay
green in CI, so this is a dormant switch and not a deletion.

Revive **both together**:

```bash
PAPER_FINAL_CHECK_ENABLED=1 PAPER_FINAL_CHECK_GATE_ENABLED=1 \
  gvf gvf-run <GENE> --email <you> --output ./results
```

Enabling only the composer (3.9) is a trap: with no live reviewer it can only
refuse *stale* stored findings, and stale findings raise a stage failure
demanding a "reviewer replay" that can never happen
([`cli/gvf_run.py`](../cli/gvf_run.py), `run_gvf_pipeline`) — every run would fail
acceptance forever.

What parking costs: every reason code in the table above whose enforcement point
is `paper_final_check_gate.py` goes dormant, which is why those rows read
*parked* rather than *enforced*. What it does **not** cost: field trust already
composed into existing DBs survives, because the structural gate (Step 3.7)
deliberately preserves stored `paper_final_check:` reasons
([`trust_gate.py`](../pipeline/trust_gate.py)). The structural rules — the whole
gold-free set — are unaffected and still run.

The standing design verdict (three-model review, 2026-07-20) is that the
replacement is *not* a cheaper auditor but a **deterministic coverage-diff plus
closed-loop re-extraction**: an open-loop LLM reviewer that only writes findings
cannot fix what it finds.

### How quarantine behaves

Soft, per-fact, reversible. The gate writes `trust_tier`, `trust_reasons`, and
`trust_rule_version` (a content hash of the rule set) onto the
`penetrance_data` row. It **never deletes the row and never NULLs the stored
value**, so a rule change re-tiers existing facts instead of destroying
evidence. Masking is per-field where a reason allows it.

Consumers read a projection, not a mutation:
`cli/compare_variants.py --trust-tier trusted` (the default) replaces quarantined
count fields with `NULL` at query time while keeping the identity row — so PMID
and unique-variant recall are unaffected and only the number is withheld.
`--trust-tier all` is the raw diagnostic mode.

**Exception worth knowing.** The general non-human subject/count guard is a
*pre-DB clear*, not a tier:
it zeroes the count in the extraction JSON before migration, keeping the raw value
in `nonhuman_source_flags` and a summary in
`extraction_metadata.nonhuman_count_guard`. So no `penetrance_data` row carries a
`trust_tier` explaining it — the audit trail lives in the extraction JSON, not the
database. This is the same shape as the legacy `carrier_guard` / `vf`-quarantine
guards that [`TASKS.md`](../TASKS.md) wants folded into the trust record.
The target-gene-ortholog exclusion is different: it is paper-level, persists as
`extraction_metadata.paper_scope_exclusion_reason`, and blocks all downstream
evidence recovery for that PMID.

---

## Changing the contract

1. Edit this doc first — it is the spec.
2. Update `_CORE_RULES` in [`pipeline/prompts.py`](../pipeline/prompts.py) — one
   edit reaches `EXTRACTION_SYSTEM_PROMPT`, `COMPACT_EXTRACTION_SYSTEM_PROMPT`
   and `CONTINUATION_SYSTEM_PROMPT`. Keep it
   brace-free (it is concatenated into `str.format` templates) and keep it terse:
   instruction overhead is paid on every paper and competes with the paper for the
   window. Only the JSON output schemas are per-prompt. Compact mode triggers above
   `HIGH_VARIANT_THRESHOLD` (30) variants.
3. If a new rule deserves automated backup, add a reason code to
   `trust_gate.RULE_IDS` (and to `REASON_FIELDS` if it should mask one field
   rather than the whole fact). `rule_version()` changes automatically.
4. Regression-check on [`benchmarks/curated_extraction_eval/`](../benchmarks/curated_extraction_eval/README.md)
   — seconds, and free to score.
5. Confirm any headline claim with `scripts/run_recall_suite.py` before writing a
   number anywhere. Six recall axes are scored: PMIDs, variant rows, unique
   variants, patients (carriers), affected, unaffected — plus MAE/RMSE on
   carriers/affected/unaffected and the gold-PMID precision proxy.
6. Append a row to [`PROTOCOL_CHANGELOG.md`](PROTOCOL_CHANGELOG.md).
