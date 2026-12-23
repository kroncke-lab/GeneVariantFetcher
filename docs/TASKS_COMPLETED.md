# Completed GVF Checklist Items

Items checked off in [`TASKS.md`](../TASKS.md) and moved here unchanged on
2026-12-01, under the section headings they came from. This is a record.
Open work, and completed items from the two most recent sections, stay in
`TASKS.md`. Statements here describe the day each item was closed.

## Active grant continuation — 2026-09-19

### Approved Figure 2 delivery — 2026-09-27

- [x] Ship the user-approved compact Figure 2 with four named reduced-penetrance
      examples and Tukey whiskers to the canonical OneDrive grant paths. All 54
      shipped files, including the prior-version archive, match their SHA256
      readbacks; the portable recipe reproduces both approved PNGs byte for byte.
      Updated root discovery files, figure plans, captions, final status and the
      Claude restart handoff. See the [application-builder entry point and delivery evidence](evidence/grant_figure2_reduced_penetrance_20260927/README.md).
      The frozen 791-variant cohort and model outputs are unchanged; source-count
      reconciliation, particularly L552S, remains pending. The application handoff
      tells the document builder where to insert the approved image/caption;
      Word/PDF application masters were not rebuilt in this delivery.
### BRCA2 repair continuation — 2026-09-27

- [x] Repair shared dense-table/header extraction and replay cached Dorling
      S7/S16 and GEMO tables into separate, source-hashed views. Include
      GCK/LDLR negative controls; normalization measurements must never become
      unaffected counts. See the [repair evidence](evidence/brca2_repairs_20260927/README.md).
- [x] Replace silent female-source whitelist exclusion with an auditable
      decision ledger, explicit unresolved states, corrected endpoint/sex
      partitions and participant-overlap blockers. Inventory all 575 observed
      PMIDs; completed scoped source decisions cover 31 papers, including 22
      of the 74 priority papers. This is not a completed review of every paper.
- [x] Add and test an exact case/control association likelihood, source-bound
      model intake, fold-safe DBD/functional-feature comparisons, splice routing
      and truncating controls. Preserve gnomAD handling and S=10. Absolute risk
      requires compatible calibration evidence; case-only fractions are not
      lifetime penetrance estimates.
- [x] Validate the repairs with 3,156 passing offline unit tests, followed by
      44 passing model-boundary tests after the final verification-flag guard.
      DBD/SGE expansions did not improve BBJ held-out prediction; retain the
      negative result and do not promote an unvalidated prior.
- [x] Finish the interrupted September 23 full figure audit (2026-09-24).
      The completed audit (`results/grant_figure_selection_20260921/audit_20260923/FIGURE_SET_AUDIT_20260923.md`)
      closes all required verification and preserves the original figures.
- [x] Build and locally verify all five replacement thesis figures (2026-09-24).
      The gallery, separate legends and build notes (`results/grant_figure_selection_20260921/continuation_20260924/build/03_Preliminary_Data/Figures/figure_set_20260923_thesis/README.md`)
      use corrected clinical ledgers, clean held-out feature fitting, actual
      hierarchical refits, and rare/unfiltered sensitivity analyses. BRCA2 is
      female breast cancer with the source limitation retained. Mixed and
      negative results remain visible. Artwork has no titles, subtitles or
      explanatory footnotes. Frozen evidence and gold_120b remain untouched.
- [x] Complete the plan-required Codex/Grok CLI reviews and OneDrive delivery
      (2026-09-24). GPT-6 Astra/ultra and Grok-4.7/xhigh independently passed
      all five figures with no actionable defects. All 108 package files were
      delivered to the plan's live OneDrive paths and read back with matching
      SHA256 hashes. Both review reports, their reconciled disposition, the
      full audit, portable gallery, separate legends, data/ledgers, recipe,
      top-level build notes and manifest are included. Grant Word files,
      Zotero and bibliography are unchanged. See
      the continuation evidence (`results/grant_figure_selection_20260921/continuation_20260924/`).
- [x] Mine the existing grant literature sets for stronger variant-specific
      clinical examples (2026-09-21). The curated-source shortlist (`results/curated_variant_search_20260921/README.md`)
      prioritizes BRCA2 W2626C (Li2022/Pal2024), HNF1A P475L (current expert
      VUS with replicated association), LDLR C352Y/P181R/T434R, GCK D124N
      (diagnosis-specific observation), and optional HNF4A R114W already in
      the MODY sources. L3101R is now P/LP. Direct source/supplement reviews,
      current classifications, denominator checks and three completed public
      CLI consultations (Claude Opus5, Agy/Gemini, Grok) are retained. The
      11,063-record lexical screen is not manual adjudication of every paper.
      No frozen inputs, fits, figures or grant master files changed; the map
      readiness ledger identifies missing clinical evidence and endpoint work.
- [x] Reframe the funding rationale around established cardiac feasibility,
      noncardiac clinical need and proposed generalization (2026-09-21).
      The grant rationale (`reports/figure_build_20260919/codex_resume/penetrance_grant_rationale_20260921/README.md`)
      links independently checked cardiac studies, current condition-specific
      ClinVar assertions and measured clinical expression. GCK V455E is expert
      LP with explicitly intermediate effects; LDLR G137S and BRCA2 Y3035S add
      P/LP or conflicting examples. Separate BRCA2 breast/ovarian maps are a
      proposed endpoint-specific test, analogous to SCN5A LQT3/Brugada.
      Published BCCR/OCCR evidence remains distinct from missense 3D estimates.
      Claude Opus 5, Agy/Gemini and Grok reviewed this revised public rationale.
      Current noncardiac 3D superiority is not a prerequisite for demonstrating
      the clinical need or motivating the funded work; model validation remains
      a proposed scientific task. No frozen counts or grant master files changed.
- [x] Scrutinize BRCA2 structures and modest-risk divergence examples
      (2026-09-21). The expert audit and two companion figures (`reports/figure_build_20260919/codex_resume/structure_scrutiny_20260921/README.md`)
      distinguish predicted human F12 from mouse 1MIU/1MJE, quantify domain,
      fragment and side-chain-COM sensitivity, and record unavailable PAE.
      Screened all 5,734 substitutions with complete donor attribution for
      20 cases. LDLR G335S has an appealing 8.37% density but genotype-confounded
      source evidence; G137S is genuinely associated, with little 3D/sequence
      difference and only a pediatric negative in the frozen ledger. GCK V455E
      has 3/28 diagnosed-diabetes observations, an endpoint distinct from mild
      hyperglycemia. No example validates 5–10% clinical risk from 3D density.
      Claude Opus 5, Agy/Gemini and Grok public-topic consultations completed;
      their factual errors and applicability limits are explicitly adjudicated.
      BRCA1 R1699Q–ovarian cancer is documented only as a prospective extension.
- [x] Add BRCA2–female breast cancer and audit clinical/AVI divergences
      (2026-09-21). The four-gene comparison and case figures (`reports/figure_build_20260919/codex_resume/brca2_divergence_20260921/README.md`)
      use 3,017 corrected female protein substitutions, native BRCA2 MAVE
      scores, matched score coverage, and labeled local structures. The mapped
      candidate analysis retains 1,767 substitutions and complete donor
      attribution for 20 mapped examples. GCK G68D is a qualified geometric
      illustration; most supporting low fractions are population-only, and
      V455E has excluded clinical diabetes evidence. BRCA2 Y3035S and LDLR
      D482N are failure controls. No general incremental 3D accuracy or
      statistical orthogonality claim is supported; no model fitting or
      held-out evaluation was performed. Preserve all earlier freezes.
- [x] Add AlphaGenome Atlas HNF1A/GCK/LDLR residue/structure plots and LDLR
      uptake/abundance MAVE plots, including direct residue means and the
      unchanged distance-only kernel. See the
      functional comparisons (`reports/figure_build_20260919/codex_resume/functional_comparison_20260921/README.md`).
      All-score and common-substitution controls are shown (1,267 LDLR variants
      shared across counts, AVI and both assays). Scores retain their native
      meanings; no risk calibration, fitting, evaluation or clinical-input
      repair was performed. V4 clinical curves remain unchanged.
- [x] Revise HNF1A/GCK/LDLR to density profiles with nine variant-count callouts,
      removing reference bins and pooled-region plots. Prefer the
      new noncardiac density figure (`reports/figure_build_20260919/codex_resume/noncardiac_residue_density_v4_20260920/README.md`).
      V4 enlarges LDLR's ectodomain with a separate full-width plate and uses
      GCK V401I (0/24, all gnomAD) as the zero-fraction example. All 1,956 density
      values are exactly V3's; only rendering and that callout changed.
      Latest revision colors low/medium/high profiles and uses one donor per
      unique protein substitution, with distance-only weights and gnomAD
      presumed unaffected inside A/(A+U+G). Brett explicitly prefers no strong
      carrier weighting; selected implementation has none. Source counts and
      previous figures are preserved; the new densities consolidate alternative
      DNA encodings of the same population-only amino-acid substitution.
      The ~20% examples and eight structure dots remain. HNF1A P379S is outside
      the fragment. See the gnomAD/weighting audit (`reports/figure_build_20260919/codex_resume/density_gnomad_audit_20260920/README.md`).
- [x] Select BRCA2–female breast cancer as the fourth noncardiac pair, following
      Brett's request and the existing corrected female evidence. This
      supersedes the earlier VHL-first candidate preference. VHL/RET remain
      unstarted alternatives; no new extraction was needed for BRCA2.
- [x] Make KCNQ1 residue-level penetrance density the primary browser comparison,
      using matched estimator/geometry, paired structures, full sequence profiles
      and a common-donor control. See residue-density comparison (`reports/figure_build_20260919/codex_resume/kcnq1_residue_density_20260920/README.md`).
      It is additive, agent-performed and exploratory; the original WP7 donor
      grain and figures are preserved. Predictive-ceiling prerequisites below remain.
- [x] Compare frozen KCNQ1 evidence with the archived Variant Browser reference
      as a headroom benchmark. See the reference comparison (`reports/figure_build_20260919/codex_resume/kcnq1_reference_headroom_20260920/README.md`).
      KCNQ1 is useful for paired automated-versus-curated evidence studies;
      reference agreement is not an independently measured predictive ceiling.
- [x] Strengthen structure contrast and research biological plausibility with
      Grok consultation and primary literature. Prefer the
      Sept 20 structure revision and research (`reports/figure_build_20260919/codex_resume/biology_review_20260920/README.md`).
      The three-gene noncardiac panel is the main draft; current KCNQ1 is an
      exploratory companion. Frozen counts and previous figures are preserved.
- [x] Appraise and continue Claude's interrupted figure build without changing
      frozen extraction/shards or inspecting gold_120b failures. Agent-performed
      report, corrected tables, nine figure drafts/design panels and restart
      instructions are in
      the dated build report (`reports/figure_build_20260919/codex_resume/FIGURE_BUILD_20260919.md`)
      and restart handoff (`reports/figure_build_20260919/codex_resume/CLAUDE_RESTART_HANDOFF_20260919.md`).
- [x] Revise all nine panels for a clear takeaway, stronger contrast and simpler
      comparisons after user feedback. Prefer the
      revised figure gallery (`reports/figure_build_20260919/codex_resume/visual_v2/GALLERY.md`).
      Original scientific tables and detailed panels are preserved; the visual
      revision does not satisfy pending scientific release prerequisites.
- [x] Required external numerical reviews and grant-plan/style checks were
      completed for the replacement thesis set on September 24. The user
      authorized both CLI reviews and OneDrive delivery; all 108 package files
      passed Finder readback hash verification. This supersedes the former
      approval/access blockers for this build.
- [x] The older figure-build dependency order is superseded by the completed
      September 24 continuation (`results/grant_figure_selection_20260921/continuation_20260924/README.md`)
      and its final build notes. Preserve the once-only gold_120b freeze and
      treat the exposed, leaking WP8 analysis as exploratory. The completed
      thesis build does not clear unrelated disease-specific release gates
      or authorize older protocol-improvement tasks against gold_120b.

## Grant penetrance interpretation and next analysis gate

- [x] **Preserve and sync the useful grant work to main (2026-09-12).** GVF's
      six pending commits, dated grant evidence and tested `source_path` CSV
      compatibility fix are committed/pushed; the grant-freeze tag is remote.
      The sibling BayesianPenetranceEstimator source/compact evidence is
      preserved and its divergent main histories reconciled without discarding
      either side. Its sync record is `docs/REPOSITORY_SYNC_20260912.md` there.
- [x] **Audit the five penetrance histograms with Grok consultation.** The
      arithmetic reproduces, but population-penetrance interpretation fails:
      synthetic unaffected gnomAD counts, a selected literature universe,
      singleton/shared-prior modes, incomplete allele joins and incomparable
      AUC subsets. Original evidence retained; corrected explanation,
      same-row AUC, diagnostic figure and executable audit:
      [`penetrance audit`](evidence/penetrance_audit_20260912/README.md).
- [x] **Compare priors, counts and genomic predictors assuming gnomAD is
      unaffected, as requested (2026-09-12).** Preserve the five frozen fits;
      plot prior/posterior/count distributions and prior against affected,
      unaffected, AlphaMissense, GPN-Star-M and AlphaGenome AVI. Most rows
      have no unaffected counts; common variants dominate gnomAD totals.
      BRCA2 already has near-zero priors, with affected singletons moving
      toward 0.09 in the S=10 update. Same-row predictor comparisons and
      reproducible evidence:
      [`prior/count/predictor analysis`](evidence/prior_count_predictors_20260912/README.md).
- [x] **Recover the empirical-posterior density method and plan execution with
      Grok (2026-09-12).** The user specifies variant-only LOO, retaining other
      substitutions at the same residue; a full-dataset empirical Beta prior
      and count-updated posterior donors; a short sine/sigmoid kernel; and
      polymer distances in disorder on correctly numbered biological units.
      Recover the original formulas and preflight all 8,317 count-bearing rows,
      including synonymous variants omitted from prior histograms. Detailed
      choices, empirical parameters, source recovery and reviews:
      [`structural density plan`](evidence/structural_density_plan_20260912/PLAN.md).
- [x] **Execute the initial GCK empirical-posterior density pilot (2026-09-12).** Fit the
      historical saturating-weight mean/MSE Beta moments on the full eligible
      gene dataset, then update each variant with affected and unaffected
      counts (gnomAD assumed unaffected). Use equal-variant posterior donors;
      exclude only the target variant across all chain copies. Keep other
      substitutions at its residue. Use the clarified normalized sigmoid:
      half weight at 3 Angstrom, about 0.132% at 20 Angstrom, with a positive
      tail beyond 20 and no hard distance or sequence cutoff. Apply
      3.8*sqrt(sequence separation) polymer fallback
      within disordered segments. Validate isoform/canonical numbering in a
      complete biological monomer, propagate the explicit centroid metric,
      retain support/missingness, and test the planned kernel sensitivities.
      Full-dataset hyperparameters stay fixed in this primary LOO calculation;
      do not substitute raw-count donors or leave-whole-residue-out validation.
      Completed 20 geometry/kernel scenarios: 245 supported experimental
      targets, 249 AlphaFold targets, and 16 open-state polymer targets.
      The 242-target internal comparison found essentially no incremental gain
      from density beyond AlphaMissense. Code, plots, checks and source audits:
      [`GCK structural pilot`](evidence/gck_structural_pilot_20260912/README.md).
- [x] **Redo the empirical prior and GCK density including population-only
      variants (2026-09-12).** The initial empirical universe was literature
      selected. The corrected union contains 180,613 units across five genes,
      including 175,186 observed QC-passing population alleles from complete
      gene spans plus boundary padding. All gnomAD carriers are assumed
      unaffected; alpha adds affected and beta adds all unaffected counts.
      GCK's primary prior changes from mean 80.7% to 1.989%
      (alpha 0.042974, beta 2.117582). Canonical coding/splice sensitivity is
      23.742%; retain this scope distinction. The structural redo uses 634
      missense donors, including 385 population-only units, with 614 supported
      experimental targets. Twenty geometry/kernel scenarios, fixed-geometry
      prior sensitivities and variant-only LOO preserve same-residue neighbors
      and positive distance tails. Density adds only a tiny gain over AM on
      the expanded comparison and none on the original 242 targets.
      Source snapshots, count/identity checks, predictor comparisons, Grok
      review, plots and reproducible scripts:
      [`population-inclusive redo`](evidence/population_inclusive_penetrance_20260912/README.md).
- [x] **Keep empirical priors separate by gene and type (2026-09-12).**
      Missense and nonsense now have distinct empirical priors in every gene,
      including observed population variants of the matching type. Neither
      prior includes synonymous, frameshift, splice or noncoding variants.
      Nonsense means nonsense/stop_gained only. Fit 10,512 canonical missense
      and 788 canonical nonsense units, preserving counts and the historical
      mean/MSE formula. GCK missense mean is 37.04% (alpha 1.08116,
      beta 1.83760); nonsense mean is 70.59% (alpha 3.63675, beta 1.51516).
      An unaffected singleton gives 27.59% and 59.12%, respectively.
      The GCK structural rerun uses its missense prior and the unchanged
      634 missense donors only; no nonsense donors enter that density.
      This supersedes applying the full-gene prior to either requested type.
      Independent audit reproduces all 30 primary/sensitivity fits; singleton
      counts and the historical low n=1 fitting weight remain explicit:
      [`priors by type`](evidence/class_matched_penetrance_20260912/README.md).
- [x] **Extend structure with the new missense priors (2026-09-12).**
      Completed HNF1A, LDLR, KCNQ1, and explicitly partial BRCA2 domain runs;
      reused GCK's frozen class-specific replay. Preserve actual assembly
      copies, canonical WT mapping, positive sigmoid tails, same-segment IDR
      polymer routing, and variant-only global outer LOO. Priors remain
      gene-by-missense; all gnomAD carriers add to beta as unaffected.
      Supported targets: HNF1A 726/785, LDLR 1206/1376, KCNQ1 975/1061,
      BRCA2 127/6656; these include explicitly labeled polymer-only estimates.
      HNF1A/KCNQ1 improve over AM alone, but sequence proximity captures most
      of the improvement. BRCA2 has only 72 canonical COM positions and no
      whole-gene structural claim. All 218 PPA tests and independent output,
      geometry, and selected LOO reconstructions pass:
      [`missense structural extension`](evidence/missense_structural_extension_20260912/README.md).
- [x] **Correct BRCA2 polymer coverage and sanity-check all five maps with
      Agy and Grok CLI reviews (2026-09-13).** The prior BRCA2 run omitted
      locally cached AlphaFold fragments and full-sequence candidate IDRs.
      Canonical mapping, source-exclusive local fragment geometry and
      same-segment polymer distances now support 6,326/6,656 missense units:
      4,389 polymer, 1,810 local AlphaFold and 127 experimental. All previous
      experimental scores reproduce; broader assumed-polymer sensitivity
      supports 6,651. Six scenarios, complete variant-only outer LOO and
      independent weight/prediction/metric audits are frozen. Across genes,
      neighborhood scores are posterior-derived features, not individual
      disease probabilities. GCK WT-like D217N has own posterior 0.47% versus
      neighborhood score 33.0%; source/count-conditioned permutations do not
      establish a distinct 3D advantage over sequence proximity. Evidence,
      corrected figures and reviewer dispositions:
      [`structural sanity audit`](evidence/structural_sanity_20260913/README.md).
- [x] **Audit BRCA2 distance weighting and correct catalogue-as-patient evidence
      (2026-09-13).** The broad floor was driven by contaminated affected counts
      and averaging individually shrunk posteriors, not predominantly by the
      >20 Å tail. Quarantined 4,070 proven ClinVar-catalogue observations from
      PMID 40664060 and restored its five real missense patient observations.
      Rebuilt clinical/population ownership before refitting: 4,584 missense
      units, A=2,085, all 1,516,774 missense gnomAD carriers preserved as U;
      corrected α=0.202612, β=4.219486, prior mean 4.58%. With unchanged h=3
      geometry, 4,371 targets are supported and the median density is 4.57%.
      This supersedes prior BRCA2 counts/priors/residue plots and invalidates
      reuse of their predictive metrics as corrected validation. The live
      regex parser now refuses catalogue annotations as patient counts and
      preserves explicit classifications; 15 new regressions and all 3,064
      offline tests pass. Fresh Agy/Grok consultations used synthetic examples
      after detailed-data transmission was blocked; real-data checks were local.
      [`Count, distance and prior audit`](evidence/brca2_distance_prior_audit_20260913/README.md).
- [x] **Refresh all five residue plots after source/endpoint corrections
      (2026-09-14).** Quarantine the remaining 227 reviewed BRCA2 missense
      affected assignments without germline/endpoint partitions; separate GCK
      hypoglycemia, neonatal diabetes and diagnosis-only endpoints; correct
      reviewed HNF1A non-MODY observations, LDLR MI/FH and affected-relative
      partitions, and KCNQ1 carrier/event totals. Rebuild complete population
      unions, separate missense/nonsense priors and variant-only LOO density
      with unchanged biological-unit/local-frame geometry and same-IDR polymer
      routing. Preserve h=2/3/5 sensitivity, raw-fraction and one-prior pooled
      diagnostics; display own posteriors and A/U counts alongside residue
      means. BRCA2's median variant neighborhood is 3.36% and its median
      weight beyond 20 Å is 0.474%; the remaining floor mainly reflects donor
      prior shrinkage. GCK's unaffected singleton still has a 25.78% own
      posterior, not proof of MODY at every residue. Independent union,
      source-delta, prior, geometry, exclusion, matrix and plot checks plus
      fresh Agy/Grok/Claude conceptual consultations are recorded in
      [`corrected residue profiles`](evidence/residue_density_refresh_20260914/README.md).
- [x] **Investigate BRCA2 sex denominators and high-penetrance claims
      (2026-09-14).** The accepted baseline is committed; Brett subsequently
      authorized publishing the reviewed source/count evidence to the public
      `kroncke-lab/GeneVariantFetcher` main branch.
      Reproduce retained observations and verify exact joint XX/XY counts for
      six alleles. Confirm male cases in the current numerator, identify the
      highest own posterior as a BRCA1-table misattribution, and record five
      omitted controls for a separate BRCA2 allele. Its all-sex plots and
      six-allele sensitivity are frozen historical evidence; the matched
      female analysis below now owns the female breast-cancer endpoint.
      [Audit, source patches and execution plan](evidence/brca2_sex_endpoint_audit_20260914/README.md).
- [x] **Rebuild a verified BRCA2 female breast-cancer subset (2026-09-14).**
      Correct the BRCA1/P27 misassignments, restore explicit controls, rebuild
      the Japanese women's supplement and match exact XX counts for all 4,419
      eligible population DNA alleles. Separate missense/nonsense joins and
      exclude indel/point-label conflicts, including a source-confirmed
      frameshift masquerading as nonsense. Nine verified clinical studies
      produce 3,033 missense units (722 A, 708 clinical U, 760,268 population U)
      and 138 nonsense units. Refit the existing type-specific priors and repeat
      fixed structure/polymer/variant-only LOO with h=2/3/5 Å. Raw-gold median
      residue score is 0.487%; blue median is 1.823% and still reflects the
      historical prior. Complete count/weight/hash checks passed; Agy, Grok and
      Claude CLI method reviews are documented.
      [Current female endpoint evidence and plots](evidence/brca2_female_breast_20260914/README.md).

## Completed $150 model-routing tests; derived-count acceptance gate

- [x] Decide whether routine Astra inclusion is worth its API cost. The new
      eight-paper panel and full cheaper-reader remediation complete; all
      apparent Astra-only numeric candidates are recovered by cheaper Grok.
      The retained baseline audit and unchanged-validator replay show no new
      accepted Astra count. Keep defaults unchanged; Astra low is an untested
      option for manual investigation after a properly configured cheaper call,
      not an automatic fallback policy. Report and budget audit:
      `docs/evidence/astra_value_20260906/README.md`.
- [x] Retry Grok 4.6 and expand the bounded Astra roster test. All 24 primary
      requests return on eight packets from seven opened papers; the repeated
      DOC representation remains separate from the 93 distinct people.
      Astra low/medium produce identical source-derived counts. Two post-hoc
      strict-schema probes repair the observed citation issues. Grok's live
      production route works; counterbalanced controls do not attribute earlier
      timeouts solely to cap spelling. No default or holdout promotion.
      Evidence: `docs/evidence/model_followup_20260906/README.md`.
- [x] Complete a source-frozen 12-paper opened calibration of Grok 4.3 versus
      Astra medium and an independent Astra clinical reader. All final arms
      locked before scoring. Corrected Grok 4.6 failed deployment-health probes;
      no corrected paper arm or accuracy ranking. Pilots remain unscored.
      Results, cost reserves, source audits and Claude/Grok/Agy reviews:
      [`model-routing report`](evidence/model_routing_20260906/README.md).
      No primary/default promotion or tranche-04 opening. Runtime compatibility,
      failed-call accounting and post-score figure layout are verified on main.
- [x] **Adversarial phenotype safety / fast-path audit (2026-09-07; new ~$50 envelope).**
      Corrected the 30059973 diagnosis: its deterministic path supplies 185
      carrier-bearing variant rows but no A/U; later tables report different
      ECG, symptom and follow-up endpoints. Do not copy carrier counts to fit
      gold. Selected headers now pass clinical/negation/assay exclusions;
      patient/proband headers need table-local disease context; conflicting
      caption anchors refuse and caption resolution is cached. Added bounded,
      diagnostic-only phenotype coverage metadata on deterministic/router
      success. Grok and AGY CLI reviews are dispositioned in
      [`the report`](evidence/fastpath_20260907/README.md).
      Free opened-lock replay preserves the previous projection's scores;
      the 90% precision acceptance gate remains unmet without post-hoc exclusions.
      A broader archive sweep identifies and prevents the patient-header
      projection on a 263-variant literature-review table. No new holdout,
      paid extraction arm, headline or default-off stage promotion.
- [x] **Five-item pass on Brett's 2026-09-08 instructions** (evidence:
      `docs/evidence/phenotype_supply_20260908/README.md`).
      1. **Curator adjudications approved by Brett and applied** (`gold_v2_*`
         columns; record `item1_gold_adjudication/ADJUDICATIONS_20260908.md`).
         SCN5A 20129283: one row per printed Table 4 nucleotide change (47
         consolidated, 69 per-centre duplicates excluded). SCN5A 30059973:
         Table 14 phenotype split for 12 variants, explicit-null phenotype for
         173. Ceiling note: duplicate gold rows capped identity recall at
         98.1%, now 99.1% (RYR2 28404607's WES compendium holds 26 of the 64
         that remain and still needs a decision). On the opened locks the
         projection's new affected values become 458 exact / 0 wrong. The
         frozen continuation answer key predates the change; cut a new
         registry version before the next campaign so tranche scores use it.
      2. **Title-ascertainment tier shipped, default on**
         (`GVF_TABLE_COHORT_TITLE_ASCERTAINMENT`): +48 exact / 0 wrong on the
         opened locks, cardiac affected exact recovery 50.7% → 55.0%; one table
         stamped across 497 archived cardiac papers. Continuation headings and
         the fixed-width parser's implicit-row label fixed alongside.
      3. **Sentence-level paper tier stays off**: on the cardiac archive it
         fires on a footnote (KCNH2 11854117) and on a drug-challenge cohort
         (SCN5A 29709244) whose gold split it would overwrite. Non-cardiac
         tables are out of scope per Brett.
      4. **Manual-acquisition worklist**
         (`docs/evidence/manual_acquisition_20260908/`): 363 papers ranked by
         gold rows behind the acquisition ceiling; top 150 = 83.5% of 1,314
         rows, 57 of them without institutional access. EZproxy is retired as
         a route.
      5. **Tranche 05 opened and scored** as one live arm of current main
         (`20260908_protocol_cont120_05_baseline`, PLAN preregistered, $7.07):
         identity 297/145/158 (recall 65.3%, precision 67.2%, counted-extra
         97.7%), cardiac four 270/141/157. The projection lane classified no
         table: the tranche holds no deterministic count table (575
         deterministic rows without counts, 286 model rows), so the within-arm
         ablation is identical off and on, the second null with a reason after
         tranche 04. Tranche 04's never-run candidate slot was closed by an
         append-only `abandon_arm` ledger event so 05 could open in order.

## Previous $100 improvement campaign

- [x] **Assess model capability and the claimed ceiling (2026-09-06).**
      Claude, Grok and Agy CLI reviews plus a direct raw-response probe confirm
      that neither the selected recall forecast nor source-notation triage is
      a measured limit relative to humans. RYR2 18929323's primary model itself
      omits explicit carrier totals; downstream clearing is not the cause in
      that run. No new extraction or model A/B was run. Assessment and review
      receipts: `docs/evidence/model_ceiling_assessment_20260906/README.md`.
- [x] Validate the unchanged reader on continuation tranches 02 and 03.
      Both paired 120-attempt tranches completed and failed the registered
      identity and carrier-count rules. Pooled recall is essentially flat;
      the A/U gain is dominated by one 408-count row with unresolved unit and
      study attribution. Previously-unscored subsets and post-hoc influence
      checks are descriptive only. Grok and Agy reviewed both stages.
      New API proxy $40.04289; active campaign **$44.73454 used / $55.26546
      remaining**. No Anthropic used for these tests/reviews. Report and revised
      scope-specific forecast: `docs/evidence/tranche_validation_20260905/README.md`.
      Tranche 04 remains unopened; no headline/default-stage promotion.
- [x] Recover and validate SCN5A 25163546's actual article-specific supplement.
      The publisher ZIP contains the 53-page variant-table PDF and methods DOCX.
      A separate fresh, source-only locked check recovers 20 TP / 0 FP / 0 FN,
      with all carrier/A/U counts NULL. Managed corpus upgrade and normal
      cache reuse preserve all 20 cDNA strings and fold the two components
      once. This supersedes the earlier body-only failure; it is outside the
      two paired tranches. See `supplement_check_results.json` and
      `cache_reuse_check.json` in the same evidence directory.
- [x] Implement supported recall improvements on main with Claude, Grok and
      Agy CLI review. The new campaign ran 15 fresh attempts over nine papers:
      ten-attempt prototype, four-attempt source-matched final ablation, and
      the second recovered body. SCN5A 20031634 improves from 0/0/13 to
      **11/2/2 TP/FP/FN**, with eight matched A/U pairs all exact. The final
      four-attempt arm keeps 55 TP / 6 FN while reducing prototype extras from
      11 to 6. All three speculative parser rules were withdrawn; retain the
      source insertion validator, repository fallback and measurement fixes.
      SCN5A 25163546 was 0/0/20 in that body-only check; the subsequent
      supplement check above supersedes its source status. Test proxy **$4.692**; Claude consult **$3.072**;
      Grok/Agy billing unavailable. The old $84.035 campaign stays separate.
      This is opened calibration, not a passing discovery/confirmation or
      headline promotion. Final offline suite: **2,890 passed**. Evidence:
      `docs/evidence/recall_campaign_20260905/README.md`.
- [x] Correct the old R594Q root-cause attribution. Its model returned
      `variants=[]`; a narrative mention is not an extracted identity. The
      diagnostic now uses structured response identity fields. Rebuilt the
      opened continuation-01 diagnostic in the new campaign evidence directory,
      preserving the old report and all 34 original audit hashes. Malformed
      JSON without parseable variant rows still needs direct trace inspection.
- [x] **Mixed-gold tranche campaign (started 2026-09-03; Brett's /goal: 3-4
      tranches, recall up and MAE down, papers only, grok 4.6 + agy advice).**
      **Cohort-size correction 2026-09-03:** Brett specified that each tranche
      should be approximately the 118-attempt Gate-2 size. The already-scored
      49-attempt tranches 01–02 remain immutable calibration evidence; unopened
      03–29 are abandoned in `mixed_gold/abandonment_log.jsonl`. The replacement
      `mixed_gold_continuation_120/` excludes the 90 consumed PMIDs and partitions
      the remaining 1,324 attempts into 11 article-atomic tranches of 120–121.
      Arm schedule (both reviewers agree): every tranche pairs baseline =
      frozen `506a949c` vs candidate = cumulative fixes; confirmation is only
      the *identical* candidate runtime on the next unopened tranche.
      Acquisition ceiling measured first (`docs/evidence/
      gold_source_presence_sweep_20260903.md`: 15.8% hard / 28.7% wide of
      runnable gold rows; this measures identity presence, not completeness
      of count-bearing tables or phenotype evidence).
      Tranche 01 baseline locked: paper-derived 155/61/87 (recall 64.0%,
      precision 71.8%); 70/87 misses acquisition, 5 reachable
      (`scripts/recall_audit/fn_root_cause.py`). Candidate `b56f469f` (six
      gene-agnostic fixes, `docs/evidence/mixed_gold_tranche01_20260903.md`)
      scored: 157/54/85, recall +0.83 pp (**below the +1.0 pp discovery
      bar → `reject_or_revise_candidate`**), precision +2.65 pp,
      counted-extra precision 82→91%, carriers supplied 48→125 (conditional
      MAE 0.812→0.104), affected 101→81 (guard interaction, fixed in v2).
      Tranche 01 cost by the public-price proxy: baseline $4.369 + candidate
      $4.206 = **$8.575** (registry estimate was $10.25 paired); ledger
      $44.519 + $8.575 = **$53.094 used / $46.906 remaining** before tranche
      02; tranche 02 baseline $4.555 (1.124 M tokens) → **$57.649 used /
      $42.351 remaining** before the tranche 02 candidate. Tranche 02 = v2 discovery: baseline 268/54/35
      (recall 88.45%), candidate 267/55/36 (−0.33 pp;
      `reject_or_revise_candidate`; secondary count rule also not passed).
      **Every arm difference was model run-to-run variance** (protein
      notation or carrier value present in one arm's extraction row and
      absent in the other's, temperature 0) — a paired tranche with ~5
      reachable rows cannot resolve a reading change from provider
      nondeterminism (`docs/evidence/mixed_gold_tranche02_20260903.md`).
      Tranche 01's secondary endpoint as a locked diagnostic only: e2e
      carrier MAE 2.68 → 1.95, coverage 31% → 80%, all criteria held.
      Ledger after tranche 02 (candidate $4.406): **$62.055 used / $37.945
      remaining**. The 49-attempt tranche 03 was NOT opened: per the
      cohort-size correction above, the campaign continues on
      `mixed_gold_continuation_120/` tranche 01 (120 attempts, 384 gold rows,
      hard ceiling 87 rows) as a v2 discovery under both rules; baseline arm
      `runs/20260903_protocol_cont120_01_baseline` locked: **263/138/121**,
      recall 68.49%, precision 65.59%, carriers 123/384 (MAE 0.236), $10.339
      (2.70 M tokens, 68 min) → ledger **$72.394 used / $27.606 remaining**;
      candidate arm (v2 runtime, commit 8cf78b39 after restoring the nine
      files that a docs commit made while frozen had swept back to
      `506a949c`): **261/141/123**, recall −0.52 pp, precision −0.66 pp
      (guard fails at the bound), carriers 123→130, e2e carrier MAE
      1.393→1.359 (UB +0.08); both rules reject. $11.641 → **final ledger
      $84.035 used / $15.965 remaining**; no further arm fits. Campaign
      summary and ranked next levers (acquisition worklist first; VF
      false-positive gate and linkage row ownership; source-only
      substitution promotion; prose exclusion lists; bare table cDNA;
      replicate arms before scoring again):
      `docs/evidence/mixed_gold_campaign_summary_20260903.md`.
      `docs/evidence/mixed_gold_cont120_01_20260903.md`.
      **Secondary count endpoint preregistered 2026-09-03** (before the
      tranche 02 candidate lock; commits a47e3a5a + 8ef743a4;
      `docs/evidence/mixed_gold_count_endpoint_preregistration_20260903.md`):
      end-to-end carrier MAE (miss/abstention = full error) with observed
      delta ≤ −0.05 and bootstrap upper bound < 0, coverage-on-matched
      non-decreasing, and a hard identity guard (recall LB ≥ −1 pp, precision
      LB ≥ −2 pp, observed recall delta ≥ 0). Identity stays primary;
      tranche 01/02 identity verdicts stand. Rule parameters go in
      `mixed_gold/secondary_endpoints.json` (sibling of the registry, whose
      digest every scored arm binds). Both reviewers (agy, grok) judged this
      legitimate given the measured acquisition ceiling, provided it never
      re-adjudicates burned tranches and never loosens the identity rule.
- [x] **Make the Step 3.7 outlier rule source-structural (2026-09-04).** An
      explicitly labelled `per_variant_carrier` cell from the code-owned
      deterministic table parser now outranks the within-paper median heuristic;
      prose-derived, model-authored, and unlabelled values remain eligible for
      `paper_outlier`. Canonical table/row/column locators now persist into
      `fact_provenance`. Zero-extraction replays on copies of the locked mixed-02
      arms restored SCN5A E1784K (PMID 30059973) at 69 carriers to the trusted
      projection; the gold-118 prose-derived KCNH2 K897T value of 56 remained
      quarantined. Original locks and the accepted headline are unchanged. Full
      offline suite: 2,841 passed.
- [x] **Diagnose current recall and carrier MAE across the two completed
      ~120-attempt locks (2026-09-04).** Gold 118 is 543/275/89 (85.918%
      recall; carrier e2e MAE 1.112) on its legacy trusted projection; Mixed
      120 is 261/141/123 (67.969%; 1.359) on the paper-derived primary lane, so
      the identity scores are not a head-to-head comparison. Acquisition plus
      figure/unsearchable notation explains 66/89 and 112/123 false negatives.
      Missing identities or counts create 94-95% of carrier absolute error;
      wrong supplied values create only 5-6%. V1 missed the identity gate, V2
      did not replicate, and temporary-copy `tg6` replays had zero eligible rows
      in these locks. Ranked paper and MAE worklists:
      `docs/evidence/current_protocol_diagnostic_20260904/`. The formal
      `gold_120b` tier remains registered but unrun; no paid arm was opened.
      Full unit suite: 2,843 passed.
- [x] **Audit a mixed affected/unaffected failure panel with Grok and Agy
      (2026-09-05).** Ranked 336 completed attempts from four opened locks;
      selected 22 unique papers / 30 attempts, including 14 papers with some
      A/U capture (two exact controls) and eight with none. Traced source,
      request, extraction and guard behavior; separated identity FP/FN from
      missing and wrong counts and from endpoint disagreements. Recovered
      full papers for SCN5A 20031634 and 25163546 from author repositories,
      verified identity/provenance, and synced both to the external corpus
      through the builder after dry run. The 20031634 Table 1 audit preserves
      all 13 family rows and unknown phenotype; no counts were written to a
      database and no new extraction arm or score was opened. Evidence and
      reviewer dispositions:
      `docs/evidence/phenotype_failure_panel_20260905/README.md`.
      Diagnostic utility and difference-figure tests: 12 passed.
- [x] **Implement the manual repository recovery as a general fallback
      (2026-09-05).** Normal harvesting now tries indexed article copies after
      publisher failure regardless of PubMed's free flag; the standalone
      paywall helper shares that path. All Unpaywall/OpenAlex locations and
      repository landing links precede HAL DOI search; actual PDF/header
      validation, bounded requests, original PDF hashes and body-only status
      travel with the source. Both requested papers pass the real normal
      downloader; a fixed 14-other-paper test downloads one additional body
      (29650123), whose good existing corpus source is retained. This does not
      recover its missing mutation roster or establish count improvement.
      Full offline suite: 2,865 passed. The corpus builder upgraded only
      SCN5A 25163546's source after dry run; historical locks are unchanged.
      Evidence: `docs/evidence/repository_fallback_20260905/README.md`.
- [x] **Harden malformed metadata failure reporting (2026-09-06).** Summary
      arithmetic now counts actual variant rows rather than model metadata.
      Cached string/invalid totals have offline regressions; the archived BRCA1
      failure also replays on copies with no model calls and all hashes intact.
      Extraction failures
      after run-directory allocation receive failed RUN_STATUS in that exact
      directory. Lower-level CLI failure results also exit nonzero. Packaging,
      portable CI calibration receipts and current-doc cleanup are recorded in
      `docs/evidence/maintenance_20260906/README.md`. No locked attempt replaced.
- [x] **Close the repeated source-positive phenotype-count loss across all
      stages and rerun the full cardiac cohort (2026-09-03).** Code-owned
      provenance is now non-forgeable, refresh preserves it, exact patient-row
      and source-bound partitions survive verification/trust, and dedicated
      carrier denominators outrank the legacy patient mirror. Fresh gold-blind
      lock `20260902_false_zero_recovery_gold118` completed 118/118 attempts;
      required cases survived as W4645R 4/2/2, C2277R 8/7/1, G357S
      185/97/62, P2328S 62/17/42, and Y652X 6/6/NULL. The figure and its raw
      CSV/JSON are generated automatically at score time. Full suite: 2,736
      passed. The run validates the repair but is not promoted because the
      fresh stochastic extraction has lower identity recall and carrier/affected
      supply than the accepted headline.
- [x] Consolidate every worthwhile local branch/worktree change onto `main`;
      preserve the stale pre-merge stash as historical recovery material.
- [x] Freeze the accepted 118-attempt headline and run two new gold-blind,
      pre-lock validations. Neither passed all promotion gates; do not select
      the best metric from different stochastic runs.
- [x] Merge the source-backed scanner/table/structural fixes and targeted-refresh
      usage telemetry. Full result:
      `docs/evidence/gold118_source_recovery_lock_20260824.md`.
- [x] Repair AHA collapsed cohort tables, bind the upgraded PMID 15466642 source,
      and complete one final sealed validation. The source-bound lock passed
      every promotion gate and is now authoritative: 554 TP / 283 FP / 78 FN,
      87.66% recall, 66.19% raw precision, 94.59% count-bearing-only precision,
      and carrier MAE 0.193 over 207 supplied rows. Full result:
      `docs/evidence/gold118_aha_table_lock_20260824.md`.
- [x] Preregister the exact BRCA1/BRCA2/BMPR2 150-paper evaluation as 30
      calibration + 20 holdout papers per gene, with frozen source hashes,
      exhaustive-paper precision, explicit `NONE`, and family-count exclusion.
- [x] **Close the gold-150 cross-gene holdout firewall (2026-08-25).** The
      original split ranked `sha256("<seed>|<GENE>|<PMID>")`, so a PMID shared by
      two genes was ranked independently under each. Six PMIDs were calibration
      for one gene and holdout for another, putting **5 of the 20 BRCA1 holdout
      papers into BRCA2 calibration**; seven of the eight cross-gene PMIDs were
      also bound to different source bytes per gene. Fixed before any answer key
      existed. **Curate from
      `benchmarks/curated_extraction_eval/gold150_preregistered_20260825_amended/`**;
      the 20260824 tree is preserved and marked superseded. Verify with
      `scripts/audit_split_firewall.py` before curation and again before holdout
      release. Known residual: the holdout roster is tracked in git, so this
      cohort is answer-key blind, not roster-sequestered.
- [x] **Report the provenance lanes separately.** New registry-created runs lock
      paper-derived identities as the primary score, ClinVar/PubTator as an
      external audit plus secondary linkage-assisted diagnostic, and ambiguous
      `mixed`/legacy/unknown origins as an unscored attribution-quality lane.
      The historical headline mixes paper
      extraction with ClinVar/PubTator linkage. Locked-DB replay: paper-derived
      only is 512/125/120 (P 80.38%, R 81.01%) versus 554/283/78 (P 66.19%,
      R 87.66%) linkage-assisted. Linkage FPs are KCNQ1 79, SCN5A 72, KCNH2 7,
      RYR2 0 — which is why RYR2 looks clean, and why "the top five FP papers are
      just gold-incomplete" is too strong (95 of those 162 extras are linkage
      rows, including all 63 on KCNQ1 19632626). Do not delete linkage rows.
- [x] **Mix the complete named-variant gold inventory into protocol-regression
      tranches.** `benchmarks/evaluation_tiers/mixed_gold/` inventories 1,534
      gene-paper attempts: 1,422 source-available attempts appear exactly once
      in 29 deterministic, article-atomic tranches; 111 unavailable and one
      quarantined wrong-paper attempt remain explicit. Per-tranche one-arm cost
      is $4.98–$5.30; paired baseline/candidate cost is $9.96–$10.61, or
      $12.45–$13.26 with headroom. No paid extraction was run. Consume in
      registry order; any inspected score burns that tranche for confirmation.
      Setup/scoring enforce baseline-before-candidate, one score per arm, and
      append-only consumption. The paired decision is preregistered and applied
      by `run_eval.py compare`; scoring also verifies the exact setup-pinned
      composite gold digest, locks observed gold-free RUN_STATUS evidence, and
      refuses a registry-managed re-lock without its burn contract. Reviews and
      dispositions: `docs/evidence/mixed_gold_grok_review_20260903.md` and
      `docs/evidence/mixed_gold_claude_review_20260903.md`. Full unit suite:
      **2,751 passed**.

## 1. Re-establish the scientific baseline

- [x] **Act on the 2026-08-24 blind proof result, then stage the reviewer
      surface.** The proof run is DONE and locked at
      `benchmarks/codex_paper_eval/runs/20260824_postfix_gold118` (118
      attempts, clean tree `e4910d9`, 42 min, $11.32 list-price proxy).
      Identity is flat versus the 2026-08-21 lock (TP 546 = 546, FP 290→284,
      recall 86.26%→86.39%); count coverage rose (count-bearing rows
      187→208) and matched-row MAE rose with it. Full comparison and the
      source-mix control are in `docs/RECALL_HISTORY.md` 2026-08-24.
      Decisions this leaves open:
      (a) adjudicate the two single affected values off by 7 (KCNH2
      22338672, KCNH2 16029385) — they carry 14 of the +17 error units,
      while RYR2 30403697 and KCNQ1 26496715 each gained 5 exact values;
      (b) decide whether the coverage/accuracy tradeoff is accepted as
      shipped, or whether extraction should emit fewer marginal counts;
      (c) claim verification grew 188→232 calls because more rows carry
      counts, absorbing the vision lane's −22% saving — batching a paper's
      cards into one call is the standing lever if cost needs to fall.
      Only then stage the reviewer surface.

      **2026-08-24 follow-through:** source adjudication did not support masking
      either dominant KCNH2 value to improve the benchmark: PMID 16029385
      supports the extracted 16-person clinical group while the fixture says 9,
      and PMID 22338672 supports seven K897T torsades carriers while the fixture
      says zero. Preserve both as answer-key review items and score any corrected
      gold as a separately versioned snapshot. A generic grouped-header repair
      was instead replayed on SCN5A PMID 29709101; together with structural-only
      projection it yields the source-backed diagnostic in `RECALL_STATUS.md`
      (548/632 recall matches; carrier MAE 0.226) without mutating the lock.
      The fresh grouped/structural and source-recovery locks are now complete.
      The latter restored accepted recall and lowered carrier MAE to 0.198, but
      failed carrier coverage (197 < 206) and count-bearing-only precision
      (93.396% < 93.694%), so neither lock was promoted. Targeted refresh usage
      telemetry is fixed. The attributable ledger is $33.0688 used / $66.9312
      remaining; do not spend it on another best-replicate attempt.
      Post-lock acquisition diagnostics also re-folded four run-local source
      files (RYR2 19216760/22222782/34661651 and SCN5A 29544605); the immutable
      predictions/report hashes are unchanged, but the source-binding check now
      correctly detects those files as drifted. Restore the exact selection-
      hashed snapshots from archival storage, or create a clean scaffold, before
      treating this run directory as a source-valid parent for another lock.

      **Final source-bound follow-through:** the clean replacement scaffold
      bound the repaired AHA source and completed 118/118 gold-free extractions
      before lock. Its 554/283/78 result passes every identity, precision,
      coverage, and MAE floor and supersedes the postfix headline. The final
      ledger is $44.51906260 used / $55.48093740 remaining; do not spend it on
      another gold-118 replicate. Continue with human exact-150 calibration.

## 4a. Shared pipeline reliability (landed 2026-09-02)

- [x] **One canonical source-text policy** (`utils/source_text.py`) used by the
      table router, extraction, the scanner, the normalizer, and the LLM-input
      funnel. Explicit closed substitution tables, deliberately not NFKC. Eight
      real-source tokens went from dropped to parsed; corpus-wide over the eight
      sentinels 711 → 712 router-parsed tokens with zero regressions.
- [x] **Nested archive expansion** (`.zip` only, depth/size/cycle bounded,
      zip-slip refused). Recovered a 14,012-char supplementary PDF holding a
      per-patient variant table that had never reached any extraction route.
      Verified live: that paper's run source grew 82,211 → 96,557 bytes with the
      recovered tables present exactly once.
- [x] **Cross-route identity as a detector plus a spelling-only fold**
      (`pipeline/variant_identity.py`). Candidates are selected by shared
      coordinate digits, so the writer and the read-only detector implement the
      same relation. A field present on one side only is refused, so the
      relation cannot bridge two conflicting rows through a missing value.
      Every database-linkage ingest now uses the shared resolver instead of its
      own raw-string helper.
- [x] **Finalized-list denominators** (`pipeline/source_ledger.py`). Also fixed
      the single-carrier predicate, which read two non-existent schema keys and
      therefore flagged every paper in every run.
- [x] **Typed count roles and zero provenance** persisted on `penetrance_data`,
      additive and nullable. Historical zeros are not rewritten.
- [x] **Protocol fingerprint** covering the text policy, identity rules, ledger
      and archive budget.
- [x] **Re-fold no longer trades real converted text for a converter
      placeholder**, per label rather than all-or-nothing.
- [x] **Make the count roles load-bearing.** The trust gate now reads the
      persisted role column, falling back to the JSON provenance blob, so a
      declared family count is masked from carrier-facing totals even when that
      blob is missing. Previously the role reached the gate only through a LEFT
      JOIN to `variant_papers`, and a missing or malformed blob silently made a
      family count read as an individual count.
- [x] **One canonical DOI path** (`utils/doi.py`). Four modules each carried the
      same boundary-free pattern, so a DOI printed in rendered page text with
      the next word glued on ("...25052734Submission") became an identifier that
      cannot resolve; that failed the validation run's paywall-fetch stage. The
      trim is structural (capitalised words glued onto a trailing digit), not an
      allowlist, and 13 real DOIs across this corpus's publishers are unchanged.
- [x] **Stop over-splitting on a derived coordinate.** `genomic_position` was
      sparse-refusing in the fold predicate, so two rows with byte-identical
      cDNA *and* protein stayed separate when only one carried a coordinate. It
      is now conflict-only, and the fold carries the coordinate forward. This is
      the class of all five residual foldable pairs in the validation run.

## 5. Engineering handoff follow-ups

- [x] Make phenotype-zero claims source-closed and paper-target aware, then run
      the complete 118-paper blinded cohort. `20260902_zero_claim_guard_gold118`
      completed and locked; 2,726 tests pass. D1790G is 30/30/NULL and G400A is
      1/1/NULL under the shared protocol. The automated recovery figure is
      generated by `lock_and_score.sh`; its CSV preserves raw null separately
      from evaluation-zero filling. The only stored-zero/positive-gold mismatch,
      V141M PMID 28491547, is a documented legacy-gold definition conflict.
