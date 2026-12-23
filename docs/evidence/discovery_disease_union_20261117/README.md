# PubMed discovery: disease union and a synonym check (2026-11-17)

$0 measurement: NCBI E-utilities, PubMind and ClinGen, no model call.
Script: `scripts/recall_audit/discovery_gold_coverage.py --compare-union`.
Gold: every row of `benchmarks/evaluation_tiers/mixed_gold/inventory.tsv`
(1,534 gene–PMID pairs over eight genes; 1,198 of them have a gold row that
counts at least one carrier, affected or unaffected person, called *carrier
gold* below). Runtime code reads no gold; only this measurement does.

## Summary

- **Union, not restriction (new default), ranked restrict-first.** Over the
  eight genes, `union4` finds 1,410 gold PMIDs against 1,233 for the
  disease-restricted discovery with no cap, and 1,406 against 1,229 under the
  default cap of 10,000; carrier gold 1,135 against 1,016 (1,131 against
  1,012 under the cap). Every PMID the restrict scope returns (its five
  disease-restricted queries, PubMind, Europe PMC) ranks by the restrict
  scope's own count, ahead of every PMID only an open keyword lane returns, so
  under any cap the union keeps every PMID the restrict scope keeps: under
  caps of 200, 500, 1,000, 2,000 and 10,000 it keeps 323, 606, 1,007, 1,244
  and 1,406 gold PMIDs against 323, 606, 999, 1,223 and 1,229, and drops none
  of the restrict scope's kept PMIDs at any of them. PMIDs discovered 45,796 →
  77,792; kept under the cap 29,872 → 43,613; passing Tier 1 under the cap
  (the Tier 2 load) 29,698 → 43,233. ESearch requests 107 → 381 (+274: 115
  for the open lanes, 159 counts for the synonym check, 7 of them the
  symbol's). On the four cardiac genes with the manual clause this
  workstation runs (sum of the per-gene rows): 1,188 → 1,378 gold PMIDs for
  7,099 → 11,649 PMIDs.
- **The first pass's ranking lost restrict PMIDs under a binding cap.** It
  counted each open lane as one more query, so a disease paper earned two
  counts per keyword lane and PubMind still one (`union4_flat`): under the
  cap of 200 that `gvf discover` uses it kept 267 gold PMIDs against the
  restrict scope's 323, dropping 101 the restrict scope kept (33 at 1,000, 21
  at 2,000), and at the default cap it dropped all 216 PubMind PMIDs the
  restrict scope kept for BRCA2 (89 of BRCA1's 93 and 372 of APOE's 733
  dropped PMIDs were PubMind's). Counting an open lane once with its
  restricted twin, a disease term breaking ties (`union4_distinct`), or
  PubMind too (`union4_distinct_pubmind`), finds more gold at caps of 500 to
  2,000 (up to 629, 1,040 and 1,290) but still drops restrict-kept gold at
  every cap below 10,000 (up to 10, 5, 32 and 26) and, at the default cap,
  216 (141) of BRCA2's PubMind PMIDs. At the default cap the restrict-first
  ranking keeps 3 to 4 fewer gold PMIDs than the alternatives, all APOE's (2
  of 6 against 5 or 6), PMIDs the restrict scope already finds and ranks past
  the cap.
- **Four open keyword lanes, not five.** The fifth (the gene query without the
  clause) adds 6 gold PMIDs, all SCN5A in-vitro studies whose gold rows count
  no person, for 29,857 more PMIDs (9,234 more under the cap).
- **Synonym check: keep a synonym when at least 1% of its PubMed records also
  name the symbol.** It drops 22 of 82 synonyms (IVF, HB1, VF1, IRIS, FAD,
  AD2, FHC, ...), keeps hERG (6.0%) and Nav1.5 (28.3%), and removes 42,137
  PMIDs from the union with no gold PMID lost; under the cap it finds 30 more
  gold PMIDs than the union with every synonym in the open lanes (1,406
  against 1,376). With disease terms a dropped synonym is still named in the
  disease-restricted queries; without them it is searched in second-tier
  queries ranked last (below). The check cannot keep a synonym with more than
  100 times the symbol's records, so a gene whose official symbol is rare can
  lose its usual name from the open lanes (STING for STING1: 118 of its 15,302
  records name STING1, 43% of STING1's 274). When the check drops a synonym it
  counts the symbol's records once, and a dropped synonym with more records
  than the symbol is logged as a warning (here IVF, IRIS and FHC; 29 of 120
  drops on 48 genes without gold, STING among them). Synonyms the user names
  with `gvf extract --synonym` are not checked; `gvf discover --synonym` does
  not mark them yet (`cli/discover.py` is outside this change).
- **A failed count is retried, then searched as the restrict scope searches
  it.** The count now asks again after an `ERROR` reply or a reply that is
  not JSON (three replies in all), as `PubMedClient` does; the first pass
  failed at once, and every later synonym went unchecked into the open lanes.
  A synonym still undecided is left out of the open lanes when there are
  disease terms (the restricted queries name it, as before), and named in the
  first tier when there are none. If every count fails, the union with
  disease terms still keeps every restrict-kept PMID at every cap and finds
  1,388 gold PMIDs under the default cap (`union4_symbol_only`), against
  1,376 with every synonym in the open lanes, the first pass's fallback, in
  the same ranking (`union4_unchecked`; 1,375 in the first pass's ranking,
  which also dropped 7 restrict-kept SCN5A gold PMIDs).
- **Runs without disease terms keep every synonym, dropped ones ranked last.**
  This workstation runs BRCA2 that way (no `MANUAL_DISEASE_ALIASES` entry,
  ClinGen fetch failing), and so does `gvf discover` without `--disease`. The
  first-tier queries name the symbol and the kept synonyms; five second-tier
  queries name only the dropped ones (`open5_tiered`). It discovers what the
  every-synonym discovery discovers (185,574 PMIDs, 1,416 gold, plus 7 PMIDs
  indexed between the fetch dates), and under caps of 200 to 10,000 keeps 302,
  664, 984, 1,322 and 1,416 gold PMIDs against 274, 617, 872, 1,125 and
  1,342. It drops one every-synonym-kept gold PMID, at the cap of 2,000 (SCN5A
  11417215, whose gold rows count no person; PubMind returns it, so it ranks
  last in the first tier). The first pass did not search dropped synonyms at
  all there (`open5_checked`: the same gold here, but 78,353 fewer PMIDs than
  the every-synonym discovery, and a STING1 run would not have searched STING).
- **Tier 1 does not reduce the added load.** It passes 31,265 of the 31,996
  PMIDs the union adds (97.7%; under the cap 13,535 of 13,741), so nearly all
  of them reach Tier 2, and 172 of the 177 added gold PMIDs.
- **Found on the way, not changed here:** gvf-run's ClinGen fetch fails
  certificate verification on this workstation, so it runs with the manual
  disease aliases only; and the batched abstract fetch falls back to one
  request per PMID for every batch of more than 60 PMIDs.

## Question

`gvf-run` always builds a disease context and appends its disease clause
(`AND ("term"[Title/Abstract] OR ...)`) to every PubMed query, so discovery
only finds papers whose title or abstract names a disease term. And every NCBI
Gene alias goes into the queries verbatim, including abbreviations that mean
something else (SCN5A's `IVF`, BRCA2's `FAD`, BRCA1's `IRIS`). Two changes were
measured: search the keyword queries without the disease clause as well (a
union), and check each alias before a query without the clause names it.

## What changed

- New setting `DISCOVERY_DISEASE_SCOPE` (`config/settings.py`,
  `.env.example`), default `union`. `restrict` restores the previous
  discovery exactly.
- `gene_literature/discovery.py::build_discovery_query_tiers` returns the
  queries in two tiers. The restrict scope has one: the five previous queries
  (gene query plus four keyword lanes, every synonym, disease clause when
  there are disease terms). The union scope with disease terms keeps them as
  its first tier and adds the four keyword lanes without the clause, naming
  the symbol and the synonyms the check keeps, as its second tier; the gene
  query without a keyword clause stays disease-restricted. Without disease
  terms, its first tier is the five queries naming the symbol and the kept
  synonyms, and its second tier the same five naming only the dropped ones.
  `build_discovery_queries` lists both tiers.
- `rank_discovered_pmids(first_tier_hits, second_tier_hits)`: a PMID that a
  first-tier query, PubMind or Europe PMC returns ranks by the number of
  those that return it (then oldest), exactly as without the second tier; a
  PMID only the second tier returns ranks after all of them, by its own
  count. The PMID cap keeps a prefix, so it removes second-tier PMIDs first.
  `PMIDDiscoveryResult.second_tier_pmids` lists them; `fetch_pmids` reports
  `pmids_second_tier` and `pmids_second_tier_kept`, and the over-cap warning
  says how many of the removed PMIDs were second-tier.
- `gene_literature/synonym_finder.py::check_aliases_for_open_search`, called
  from `discover_pmids_for_gene` in the union scope: two PubMed counts per
  synonym (`"alias"[Title/Abstract]`, then the same AND the symbol) through
  `SynonymFinder.count_pubmed_records`, one when no record names the synonym,
  and one more for the symbol when a synonym is dropped. A synonym is kept
  when at least 1% of its records also name the symbol
  (`MIN_ALIAS_SYMBOL_SHARE`). `count_pubmed_records` asks again after an
  `ERROR` reply or a reply that is not JSON (up to three replies, 1 then 2
  seconds apart).
- A count that still fails leaves that synonym and every synonym not yet
  checked undecided (`keep` None, `error` set), and no other count is sent.
  `open_search_synonyms` names an undecided synonym in the queries without
  the clause only when there are no disease terms. A synonym in
  `user_synonyms` (`fetch_pmids(user_synonyms=...)`, passed by
  `cli/automated_workflow.py` from `gvf extract --synonym`) is kept without a
  count.
- Each check, with its counts and any error, is in
  `PMIDDiscoveryResult.alias_checks` and in `<gene>_pmids_alias_checks.json`
  beside `<gene>_pmids.txt` (with `disease_clause` and `open_synonyms`); the
  dropped synonyms are logged, a failed count and a dropped synonym with more
  records than the symbol as warnings. `fetch_pmids` reports
  `disease_scope`, `synonyms_dropped_open` and `alias_checks_failed`. A failed
  count is not a failed query: `failed_queries`, `queries_total` and the
  `DiscoveryError` rules count only searches.

## Results

The configurations, each with PubMind merged and every hit of every query
read: `restrict` is the previous discovery with the disease terms
`build_gene_disease_context` builds with no `--disease` (manual defaults plus
every ClinGen label); `union4` is the new default; the rest are the
alternatives weighed. `restrict_manual` / `union4_manual` use the manual
defaults only, which is what this workstation actually runs (see *ClinGen
labels never reach gvf-run here* below); BRCA2 has no manual entry, so its
`union4_manual` row is a run without disease terms. `open5_*` are runs
without disease terms. The ranking column says how a configuration orders its
PMIDs for the cap: `tiered` is production's.

### All 8 genes, by configuration

| Configuration | Queries | PMIDs discovered | Gold found, no cap | PMIDs kept, cap 10,000 | Gold found, cap 10,000 | Carrier gold found, no cap / cap | Pass Tier 1, no cap | Pass Tier 1, cap | ESearch requests (added vs baseline) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `restrict`: (a) restrict scope, production disease terms (manual + ClinGen) | 40 | 45,796 | 1,233 (80.4%) | 29,872 | 1,229 (80.1%) | 1,016 / 1,012 | 45,356 | 29,698 | 107 |
| `union4`: (b) union scope: (a) ranked first, then 4 keyword lanes without the clause, checked synonyms | 72 | 77,792 | 1,410 (91.9%) | 43,613 | 1,406 (91.7%) | 1,135 / 1,131 | 76,621 | 43,233 | 381 (+274 vs `restrict`) |
| `union4_flat`: (b)'s queries ranked by one count over all of them (the first pass) | 72 | 77,792 | 1,410 (91.9%) | 43,613 | 1,409 (91.9%) | 1,135 / 1,134 | 76,621 | 43,236 | 381 (+274 vs `restrict`) |
| `union4_distinct`: (b)'s queries, an open lane and its restricted twin counted once, a disease term breaking ties | 72 | 77,792 | 1,410 (91.9%) | 43,613 | 1,409 (91.9%) | 1,135 / 1,134 | 76,621 | 43,239 | 381 (+274 vs `restrict`) |
| `union4_distinct_pubmind`: as `union4_distinct`, PubMind breaking ties as a disease term does | 72 | 77,792 | 1,410 (91.9%) | 43,613 | 1,410 (91.9%) | 1,135 / 1,135 | 76,621 | 43,240 | 381 (+274 vs `restrict`) |
| `union5`: (a) ranked first, then all 5 queries without the clause, checked synonyms | 80 | 107,649 | 1,416 (92.3%) | 52,847 | 1,412 (92.0%) | 1,135 / 1,131 | 101,681 | 50,539 | 458 (+351 vs `restrict`) |
| `union4_unchecked`: (a) ranked first, then 4 keyword lanes without the clause, every synonym | 72 | 119,929 | 1,410 (91.9%) | 51,294 | 1,376 (89.7%) | 1,135 / 1,126 | 117,307 | 50,796 | 285 (+178 vs `restrict`) |
| `union4_symbol_only`: (a) ranked first, then 4 keyword lanes without the clause, the symbol alone (every count failed) | 72 | 71,913 | 1,392 (90.7%) | 41,220 | 1,388 (90.5%) | 1,131 / 1,127 | 70,967 | 40,948 | 206 (+99 vs `restrict`) |
| `union4_checked_both`: checked synonyms in both tiers (5 restricted, then 4 open) | 72 | 77,364 | 1,410 (91.9%) | 43,355 | 1,407 (91.7%) | 1,135 / 1,132 | 76,205 | 42,973 | 381 (+274 vs `restrict`) |
| `restrict_manual`: (a) with the manual disease terms only (ClinGen fetch failed) | 40 | 71,248 | 1,220 (79.5%) | 38,699 | 1,216 (79.3%) | 1,005 / 1,001 | 67,480 | 38,497 | 161 |
| `union4_manual`: (b) with the manual disease terms only | 73 | 91,280 | 1,410 (91.9%) | 43,537 | 1,406 (91.7%) | 1,135 / 1,131 | 86,947 | 43,164 | 414 (+253 vs `restrict_manual`) |
| `open5_all`: no disease terms, restrict scope: 5 queries, every synonym | 40 | 185,574 | 1,416 (92.3%) | 60,340 | 1,342 (87.5%) | 1,135 / 1,108 | 167,417 | 57,935 | 307 |
| `open5_tiered`: no disease terms, union scope: 5 queries with the checked synonyms ranked first, then 5 naming only the dropped ones | 75 | 185,581 | 1,416 (92.3%) | 60,344 | 1,416 (92.3%) | 1,135 / 1,135 | 167,424 | 57,709 | 487 (+180 vs `open5_all`) |
| `open5_checked`: no disease terms: 5 queries, checked synonyms, dropped ones not searched (the first pass) | 40 | 107,221 | 1,416 (92.3%) | 52,589 | 1,416 (92.3%) | 1,135 / 1,135 | 101,265 | 50,189 | 351 (+44 vs `open5_all`) |

Gold: 1,534 gene–PMID pairs, of which 1,198 have a gold row counting at least one carrier, affected or unaffected person (carrier gold).

### Gold kept under each PMID cap (baseline-kept gold the configuration loses)

| Configuration | Baseline | Ranking | Cap 200 | Cap 500 | Cap 1,000 | Cap 2,000 | Cap 10,000 |
|---|---|---|---:|---:|---:|---:|---:|
| `restrict` | `restrict` | tiered | 323 (0) | 606 (0) | 999 (0) | 1,223 (0) | 1,229 (0) |
| `union4` | `restrict` | tiered | 323 (0) | 606 (0) | 1,007 (0) | 1,244 (0) | 1,406 (0) |
| `union4_flat` | `restrict` | flat | 267 (101) | 610 (5) | 1,009 (33) | 1,306 (21) | 1,409 (0) |
| `union4_distinct` | `restrict` | distinct | 321 (9) | 621 (4) | 1,023 (21) | 1,283 (26) | 1,409 (0) |
| `union4_distinct_pubmind` | `restrict` | distinct_pubmind | 324 (10) | 629 (5) | 1,040 (32) | 1,290 (11) | 1,410 (0) |
| `union5` | `restrict` | tiered | 323 (0) | 606 (0) | 1,007 (0) | 1,244 (0) | 1,412 (0) |
| `union4_unchecked` | `restrict` | tiered | 323 (0) | 606 (0) | 1,007 (0) | 1,243 (0) | 1,376 (0) |
| `union4_symbol_only` | `restrict` | tiered | 323 (0) | 606 (0) | 1,012 (0) | 1,244 (0) | 1,388 (0) |
| `union4_checked_both` | `restrict` | tiered | 327 (0) | 607 (0) | 1,013 (0) | 1,245 (0) | 1,407 (0) |
| `restrict_manual` | `restrict_manual` | tiered | 335 (0) | 598 (0) | 980 (0) | 1,210 (0) | 1,216 (0) |
| `union4_manual` | `restrict_manual` | tiered | 335 (0) | 598 (0) | 1,001 (0) | 1,234 (0) | 1,406 (0) |
| `open5_all` | `open5_all` | tiered | 274 (0) | 617 (0) | 872 (0) | 1,125 (0) | 1,342 (0) |
| `open5_tiered` | `open5_all` | tiered | 302 (0) | 664 (0) | 984 (0) | 1,322 (1) | 1,416 (0) |
| `open5_checked` | `open5_all` | tiered | 302 (0) | 664 (0) | 984 (0) | 1,322 (1) | 1,416 (0) |

### Baseline-kept PMIDs each configuration drops under each PMID cap (of them, PMIDs PubMind returned)

| Configuration | Baseline | Cap 200 | Cap 500 | Cap 1,000 | Cap 2,000 | Cap 10,000 |
|---|---|---:|---:|---:|---:|---:|
| `union4` | `restrict` | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) |
| `union4_flat` | `restrict` | 443 (430) | 632 (562) | 956 (792) | 1,595 (1,206) | 1,042 (677) |
| `union4_distinct` | `restrict` | 189 (162) | 433 (325) | 898 (585) | 1,240 (1,061) | 1,159 (282) |
| `union4_distinct_pubmind` | `restrict` | 159 (128) | 441 (303) | 1,040 (585) | 1,166 (802) | 1,537 (251) |
| `union5` | `restrict` | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) |
| `union4_unchecked` | `restrict` | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) |
| `union4_symbol_only` | `restrict` | 0 (0) | 0 (0) | 0 (0) | 0 (0) | 0 (0) |
| `union4_checked_both` | `restrict` | 14 (1) | 49 (2) | 173 (2) | 257 (1) | 295 (0) |
| `union4_manual` | `restrict_manual` | 7 (0) | 10 (0) | 11 (0) | 78 (0) | 768 (0) |
| `open5_tiered` | `open5_all` | 62 (1) | 164 (2) | 469 (3) | 1,850 (2) | 4,112 (0) |
| `open5_checked` | `open5_all` | 62 (1) | 164 (2) | 469 (3) | 1,850 (2) | 11,867 (0) |

The PMIDs `union4_checked_both` drops are those only an unchecked synonym
names in the restricted queries; those `union4_manual` drops are all BRCA2's,
a run without disease terms, where the dropped synonyms' PMIDs rank last.

### Per gene: gold kept under each cap, `restrict` → `union4` (`union4_flat`)

| Gene | Cap 200 | Cap 500 | Cap 1,000 | Cap 2,000 | Cap 10,000 |
|---|---:|---:|---:|---:|---:|
| SCN5A | 90 → 90 (66) | 188 → 188 (188) | 386 → 386 (377) | 546 → 546 (587) | 547 → 668 (668) |
| KCNQ1 | 77 → 77 (73) | 142 → 142 (142) | 240 → 240 (246) | 278 → 278 (293) | 278 → 299 (299) |
| KCNH2 | 83 → 83 (57) | 137 → 137 (137) | 217 → 217 (219) | 240 → 240 (248) | 240 → 253 (253) |
| RYR2 | 65 → 65 (67) | 126 → 126 (131) | 139 → 147 (152) | 139 → 158 (158) | 139 → 158 (158) |
| BRCA1 | 2 → 2 (1) | 2 → 2 (1) | 3 → 3 (2) | 5 → 5 (4) | 10 → 10 (10) |
| BRCA2 | 2 → 2 (1) | 5 → 5 (5) | 5 → 5 (5) | 5 → 7 (7) | 5 → 8 (8) |
| MYBPC3 | 3 → 3 (2) | 5 → 5 (5) | 7 → 7 (7) | 8 → 8 (8) | 8 → 8 (8) |
| APOE | 1 → 1 (0) | 1 → 1 (1) | 2 → 2 (1) | 2 → 2 (1) | 2 → 2 (5) |

### Per gene: gold kept under each cap, `restrict_manual` → `union4_manual`

| Gene | Cap 200 | Cap 500 | Cap 1,000 | Cap 2,000 | Cap 10,000 |
|---|---:|---:|---:|---:|---:|
| SCN5A | 91 → 91 | 186 → 186 | 388 → 388 | 544 → 544 | 544 → 668 |
| KCNQ1 | 79 → 79 | 138 → 138 | 226 → 226 | 272 → 272 | 272 → 299 |
| KCNH2 | 84 → 84 | 136 → 136 | 215 → 215 | 238 → 238 | 238 → 253 |
| RYR2 | 73 → 73 | 124 → 124 | 134 → 155 | 134 → 158 | 134 → 158 |
| BRCA1 | 2 → 2 | 2 → 2 | 3 → 3 | 5 → 5 | 10 → 10 |
| BRCA2 | 1 → 1 | 5 → 5 | 5 → 5 | 7 → 7 | 8 → 8 |
| MYBPC3 | 4 → 4 | 6 → 6 | 7 → 7 | 8 → 8 | 8 → 8 |
| APOE | 1 → 1 | 1 → 1 | 2 → 2 | 2 → 2 | 2 → 2 |

### What each configuration adds to its baseline, no cap

| Configuration | Baseline | New PMIDs | New gold | New carrier gold | New gold passing Tier 1 | New non-gold | New non-gold passing Tier 1 | Baseline gold lost |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `union4` | `restrict` | 31,996 | 177 | 119 | 172 | 31,819 | 31,093 | 0 |
| `union4_flat` | `restrict` | 31,996 | 177 | 119 | 172 | 31,819 | 31,093 | 0 |
| `union4_distinct` | `restrict` | 31,996 | 177 | 119 | 172 | 31,819 | 31,093 | 0 |
| `union4_distinct_pubmind` | `restrict` | 31,996 | 177 | 119 | 172 | 31,819 | 31,093 | 0 |
| `union5` | `restrict` | 61,853 | 183 | 119 | 176 | 61,670 | 56,149 | 0 |
| `union4_unchecked` | `restrict` | 74,133 | 177 | 119 | 172 | 73,956 | 71,779 | 0 |
| `union4_symbol_only` | `restrict` | 26,117 | 159 | 115 | 155 | 25,958 | 25,456 | 0 |
| `union4_checked_both` | `restrict` | 31,996 | 177 | 119 | 172 | 31,819 | 31,093 | 0 |
| `union4_manual` | `restrict_manual` | 20,032 | 190 | 130 | 185 | 19,842 | 19,282 | 0 |
| `open5_tiered` | `open5_all` | 7 | 0 | 0 | 0 | 7 | 7 | 0 |
| `open5_checked` | `open5_all` | 7 | 0 | 0 | 0 | 7 | 7 | 0 |

### What each configuration adds to its baseline, cap 10,000

| Configuration | Baseline | New PMIDs | New gold | New carrier gold | New gold passing Tier 1 | New non-gold | New non-gold passing Tier 1 | Baseline gold lost |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `union4` | `restrict` | 13,741 | 177 | 119 | 172 | 13,564 | 13,363 | 0 |
| `union4_flat` | `restrict` | 14,783 | 180 | 122 | 175 | 14,603 | 14,399 | 0 |
| `union4_distinct` | `restrict` | 14,900 | 180 | 122 | 175 | 14,720 | 14,516 | 0 |
| `union4_distinct_pubmind` | `restrict` | 15,278 | 181 | 123 | 176 | 15,097 | 14,895 | 0 |
| `union5` | `restrict` | 22,975 | 183 | 119 | 176 | 22,792 | 20,665 | 0 |
| `union4_unchecked` | `restrict` | 21,422 | 147 | 114 | 145 | 21,275 | 20,953 | 0 |
| `union4_symbol_only` | `restrict` | 11,348 | 159 | 115 | 155 | 11,189 | 11,095 | 0 |
| `union4_checked_both` | `restrict` | 13,778 | 178 | 120 | 173 | 13,600 | 13,397 | 0 |
| `union4_manual` | `restrict_manual` | 5,606 | 190 | 130 | 185 | 5,416 | 5,246 | 0 |
| `open5_tiered` | `open5_all` | 4,116 | 74 | 27 | 70 | 4,042 | 3,720 | 0 |
| `open5_checked` | `open5_all` | 4,116 | 74 | 27 | 70 | 4,042 | 3,720 | 0 |

### Per gene: `restrict` ((a) restrict scope, production disease terms (manual + ClinGen))

| Gene | Gold PMIDs | PMIDs discovered | Gold found, no cap | PMIDs kept, cap 10,000 | Gold found, cap 10,000 | Pass Tier 1, no cap | Pass Tier 1, cap | ESearch requests |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| SCN5A | 757 | 2,311 | 547 (72.3%) | 2,311 | 547 (72.3%) | 2,270 | 2,270 | 5 |
| KCNQ1 | 305 | 2,102 | 278 (91.1%) | 2,102 | 278 (91.1%) | 2,070 | 2,070 | 5 |
| KCNH2 | 262 | 2,033 | 240 (91.6%) | 2,033 | 240 (91.6%) | 2,015 | 2,015 | 5 |
| RYR2 | 178 | 878 | 139 (78.1%) | 878 | 139 (78.1%) | 864 | 864 | 5 |
| BRCA1 | 10 | 17,699 | 10 (100.0%) | 10,000 | 10 (100.0%) | 17,420 | 9,963 | 56 |
| BRCA2 | 8 | 901 | 5 (62.5%) | 901 | 5 (62.5%) | 896 | 896 | 5 |
| MYBPC3 | 8 | 1,647 | 8 (100.0%) | 1,647 | 8 (100.0%) | 1,624 | 1,624 | 5 |
| APOE | 6 | 18,225 | 6 (100.0%) | 10,000 | 2 (33.3%) | 18,197 | 9,996 | 21 |
| **All** | 1534 | 45,796 | 1233 (80.4%) | 29,872 | 1229 (80.1%) | 45,356 | 29,698 | 107 |

### Per gene: `union4` ((b) union scope: (a) ranked first, then 4 keyword lanes without the clause, checked synonyms)

| Gene | Gold PMIDs | PMIDs discovered | Gold found, no cap | PMIDs kept, cap 10,000 | Gold found, cap 10,000 | Pass Tier 1, no cap | Pass Tier 1, cap | ESearch requests |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| SCN5A | 757 | 3,243 | 668 (88.2%) | 3,243 | 668 (88.2%) | 3,179 | 3,179 | 38 |
| KCNQ1 | 305 | 3,094 | 299 (98.0%) | 3,094 | 299 (98.0%) | 3,030 | 3,030 | 34 |
| KCNH2 | 262 | 3,189 | 253 (96.6%) | 3,189 | 253 (96.6%) | 3,121 | 3,121 | 27 |
| RYR2 | 178 | 2,189 | 158 (88.8%) | 2,189 | 158 (88.8%) | 2,116 | 2,116 | 22 |
| BRCA1 | 10 | 22,803 | 10 (100.0%) | 10,000 | 10 (100.0%) | 22,302 | 9,963 | 112 |
| BRCA2 | 8 | 13,061 | 8 (100.0%) | 10,000 | 8 (100.0%) | 12,889 | 9,959 | 47 |
| MYBPC3 | 8 | 1,898 | 8 (100.0%) | 1,898 | 8 (100.0%) | 1,869 | 1,869 | 30 |
| APOE | 6 | 28,315 | 6 (100.0%) | 10,000 | 2 (33.3%) | 28,115 | 9,996 | 71 |
| **All** | 1534 | 77,792 | 1410 (91.9%) | 43,613 | 1406 (91.7%) | 76,621 | 43,233 | 381 |

### Per gene: what `union4` adds to `restrict`

| Gene | New PMIDs | New PMIDs passing Tier 1 | New gold (passing Tier 1) | New carrier gold | Gold lost | New PMIDs, cap 10,000 | New gold, cap | Gold lost, cap | ESearch requests added (synonym checks) | Synonyms the check drops |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| SCN5A | 932 | 909 | 121 (117) | 69 | 0 | 932 | 121 | 0 | +33 (29) | CDCD2, CMPD2, HB1, HB2, HBBD, IVF, PFHB1, SSS1, VF1 |
| KCNQ1 | 992 | 960 | 21 (20) | 16 | 0 | 992 | 21 | 0 | +29 (25) | KCNA8, Kv1.9, WRS |
| KCNH2 | 1,156 | 1,106 | 13 (13) | 12 | 0 | 1,156 | 13 | 0 | +22 (18) | ERG-1 |
| RYR2 | 1,311 | 1,252 | 19 (19) | 19 | 0 | 1,311 | 19 | 0 | +17 (13) | none |
| BRCA1 | 5,104 | 4,882 | 0 (0) | 0 | 0 | 0 | 0 | 0 | +56 (17) | IRIS |
| BRCA2 | 12,160 | 11,993 | 3 (3) | 3 | 0 | 9,099 | 3 | 0 | +42 (22) | BRCC2, FACD, FAD, GLM3, PNCA2 |
| MYBPC3 | 251 | 245 | 0 (0) | 0 | 0 | 251 | 0 | 0 | +25 (21) | CMH4, FHC |
| APOE | 10,090 | 9,918 | 0 (0) | 0 | 0 | 0 | 0 | 0 | +50 (14) | AD2 |

### Per gene: what `union4_manual` adds to `restrict_manual`

| Gene | New PMIDs | New PMIDs passing Tier 1 | New gold (passing Tier 1) | New carrier gold | Gold lost | New PMIDs, cap 10,000 | New gold, cap | Gold lost, cap | ESearch requests added (synonym checks) | Synonyms the check drops |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| SCN5A | 948 | 925 | 124 (120) | 72 | 0 | 948 | 124 | 0 | +33 (29) | CDCD2, CMPD2, HB1, HB2, HBBD, IVF, PFHB1, SSS1, VF1 |
| KCNQ1 | 1,030 | 998 | 27 (26) | 22 | 0 | 1,030 | 27 | 0 | +29 (25) | KCNA8, Kv1.9, WRS |
| KCNH2 | 1,169 | 1,119 | 15 (15) | 12 | 0 | 1,169 | 15 | 0 | +22 (18) | ERG-1 |
| RYR2 | 1,403 | 1,344 | 24 (24) | 24 | 0 | 1,403 | 24 | 0 | +17 (13) | none |
| BRCA1 | 5,104 | 4,882 | 0 (0) | 0 | 0 | 0 | 0 | 0 | +56 (17) | IRIS |
| BRCA2 | 0 | 0 | 0 (0) | 0 | 0 | 768 | 0 | 0 | +21 (22) | BRCC2, FACD, FAD, GLM3, PNCA2 |
| MYBPC3 | 288 | 281 | 0 (0) | 0 | 0 | 288 | 0 | 0 | +25 (21) | CMH4, FHC |
| APOE | 10,090 | 9,918 | 0 (0) | 0 | 0 | 0 | 0 | 0 | +50 (14) | AD2 |

### Per gene: what `open5_tiered` adds to `open5_all`

| Gene | New PMIDs | New PMIDs passing Tier 1 | New gold (passing Tier 1) | New carrier gold | Gold lost | New PMIDs, cap 10,000 | New gold, cap | Gold lost, cap | ESearch requests added (synonym checks) | Synonyms the check drops |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| SCN5A | 3 | 3 | 0 (0) | 0 | 0 | 2,352 | 74 | 0 | +34 (29) | CDCD2, CMPD2, HB1, HB2, HBBD, IVF, PFHB1, SSS1, VF1 |
| KCNQ1 | 0 | 0 | 0 (0) | 0 | 0 | 0 | 0 | 0 | +30 (25) | KCNA8, Kv1.9, WRS |
| KCNH2 | 4 | 4 | 0 (0) | 0 | 0 | 4 | 0 | 0 | +23 (18) | ERG-1 |
| RYR2 | 0 | 0 | 0 (0) | 0 | 0 | 0 | 0 | 0 | +13 (13) | none |
| BRCA1 | 0 | 0 | 0 (0) | 0 | 0 | 730 | 0 | 0 | +17 (17) | IRIS |
| BRCA2 | 0 | 0 | 0 (0) | 0 | 0 | 768 | 0 | 0 | +21 (22) | BRCC2, FACD, FAD, GLM3, PNCA2 |
| MYBPC3 | 0 | 0 | 0 (0) | 0 | 0 | 0 | 0 | 0 | +26 (21) | CMH4, FHC |
| APOE | 0 | 0 | 0 (0) | 0 | 0 | 262 | 0 | 0 | +16 (14) | AD2 |

### Per gene, every configuration: gold found with no cap / under the cap (PMIDs discovered)

| Gene (gold) | `restrict` | `union4` | `union4_flat` | `union4_distinct` | `union4_distinct_pubmind` | `union5` | `union4_unchecked` | `union4_symbol_only` | `union4_checked_both` | `restrict_manual` | `union4_manual` | `open5_all` | `open5_tiered` | `open5_checked` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| SCN5A (757) | 547/547 (2,311) | 668/668 (3,243) | 668/668 (3,243) | 668/668 (3,243) | 668/668 (3,243) | 674/674 (4,412) | 668/638 (26,313) | 655/655 (2,897) | 668/668 (3,171) | 544/544 (2,260) | 668/668 (3,208) | 674/600 (40,126) | 674/674 (40,129) | 674/674 (4,340) |
| KCNQ1 (305) | 278/278 (2,102) | 299/299 (3,094) | 299/299 (3,094) | 299/299 (3,094) | 299/299 (3,094) | 299/299 (4,235) | 299/299 (3,638) | 298/298 (2,738) | 299/299 (3,093) | 272/272 (2,060) | 299/299 (3,090) | 299/299 (5,283) | 299/299 (5,283) | 299/299 (4,234) |
| KCNH2 (262) | 240/240 (2,033) | 253/253 (3,189) | 253/253 (3,189) | 253/253 (3,189) | 253/253 (3,189) | 253/253 (6,370) | 253/253 (3,196) | 249/249 (2,220) | 253/253 (3,189) | 238/238 (2,019) | 253/253 (3,188) | 253/253 (6,387) | 253/253 (6,391) | 253/253 (6,370) |
| RYR2 (178) | 139/139 (878) | 158/158 (2,189) | 158/158 (2,189) | 158/158 (2,189) | 158/158 (2,189) | 158/158 (5,632) | 158/158 (2,189) | 158/158 (1,596) | 158/158 (2,189) | 134/134 (760) | 158/158 (2,163) | 158/158 (5,632) | 158/158 (5,632) | 158/158 (5,632) |
| BRCA1 (10) | 10/10 (17,699) | 10/10 (22,803) | 10/10 (22,803) | 10/10 (22,803) | 10/10 (22,803) | 10/10 (24,869) | 10/10 (36,728) | 10/10 (22,759) | 10/10 (22,682) | 10/10 (17,699) | 10/10 (22,803) | 10/10 (51,507) | 10/10 (51,507) | 10/10 (24,748) |
| BRCA2 (8) | 5/5 (901) | 8/8 (13,061) | 8/8 (13,061) | 8/8 (13,061) | 8/8 (13,061) | 8/8 (14,237) | 8/8 (16,865) | 8/8 (12,668) | 8/8 (13,061) | 8/8 (26,625) | 8/8 (26,625) | 8/8 (26,625) | 8/8 (26,625) | 8/8 (14,237) |
| MYBPC3 (8) | 8/8 (1,647) | 8/8 (1,898) | 8/8 (1,898) | 8/8 (1,898) | 8/8 (1,898) | 8/8 (2,198) | 8/8 (2,271) | 8/8 (1,769) | 8/8 (1,713) | 8/8 (1,600) | 8/8 (1,888) | 8/8 (3,038) | 8/8 (3,038) | 8/8 (2,013) |
| APOE (6) | 6/2 (18,225) | 6/2 (28,315) | 6/5 (28,315) | 6/5 (28,315) | 6/6 (28,315) | 6/2 (45,696) | 6/2 (28,729) | 6/2 (25,266) | 6/3 (28,266) | 6/2 (18,225) | 6/2 (28,315) | 6/6 (46,976) | 6/6 (46,976) | 6/6 (45,647) |

## Decisions

1. **Union over restriction.** `union4` adds 177 gold PMIDs with no cap and
   under the cap, 119 of them carrier gold. The gain is in the cardiac genes:
   SCN5A +121, KCNQ1 +21, RYR2 +19, KCNH2 +13; BRCA2 +3 (it reaches 8 of 8).
   The price is the PMIDs: +31,996 discovered, +13,741 kept under the cap,
   and Tier 1 passes nearly all of them, so Tier 2 screens about 13,500 more
   abstracts for these eight genes. Under the cap most of the increase is
   BRCA2's (901 → 10,000 kept); BRCA1 and APOE already fill the cap with the
   restrict scope's PMIDs and keep exactly those.
2. **Restrict-first ranking.** Of the rankings of `union4`'s queries, only
   this one keeps every PMID the restrict scope keeps under every cap, which
   makes the union a change that can only add papers, whatever the gene and
   the cap: the property a default needs on genes without gold to check it
   against. The alternatives find more gold at caps of 500 to 2,000
   (`union4_distinct_pubmind`: +23, +33 and +46) by letting PMIDs that match
   many keyword lanes but no disease term displace restrict PMIDs that match
   few; they lose restrict-kept gold at every cap below 10,000 and displace
   PubMind PMIDs (BRCA2: 141 or 216 at the default cap). Ranking every PMID by
   distinct keyword lanes is a change to the restrict scope's own order as
   well, to be measured on its own.
3. **Four open keyword lanes, not five.** `union5` also runs the gene query
   without the clause: +6 gold PMIDs (all SCN5A: 22101522, 24563546,
   25370050, 26636939, 26667357, 26786162; protein kinase C, lacosamide,
   calmodulin, propofol and syntrophin studies of expressed channels whose 18
   gold rows all count zero carriers), 0 more carrier gold, for +29,857
   PMIDs with no cap and +9,234 under the cap.
4. **Check synonyms before an open query names them.** With every synonym in
   the open lanes (`union4_unchecked`) the union finds the same 1,410 gold
   PMIDs with 42,137 more PMIDs, and under the cap 30 fewer gold PMIDs (1,376
   against 1,406; SCN5A 638 against 668): IVF's 34,973 records take the cap
   places the open lanes have. It costs 159 counts over the eight genes (at
   most two per synonym, one for each of the 12 synonyms no record names, and
   one for the symbol of each of the 7 genes with a dropped synonym).
5. **The restricted queries keep every synonym.** Checking synonyms there too
   (`union4_checked_both`) finds the same gold with 428 fewer PMIDs; it was
   not adopted, since the union would then no longer keep every PMID the
   restrict scope keeps (it drops 14 to 295 of them across the caps).
6. **Without disease terms, dropped synonyms are searched last, not dropped.**
   There every query is open. With every synonym ranked alike (`open5_all`,
   the previous behaviour) discovery finds 1,416 gold PMIDs in 185,574 PMIDs
   and keeps 1,342 under the cap; with the dropped synonyms in a second tier
   (`open5_tiered`) it finds the same and keeps 1,416. Leaving the dropped
   synonyms out (`open5_checked`, the first pass) keeps as much gold here, but
   cannot find what only a dropped synonym names (STING1's STING, 15,302
   records), which the restrict scope found. The second tier costs 136
   ESearch requests over the eight genes.
7. **A failed count is retried, then the synonym is searched as restrict
   searches it.** A transient `ERROR` reply no longer leaves a synonym
   unchecked. After three failed replies the run is likely in an outage, so
   the remaining synonyms are not counted (one failed count instead of one
   per synonym). With disease terms an undecided synonym stays out of the
   open lanes: an undecided junk synonym (IVF) would take cap places there,
   and the restricted queries already name it. Without disease terms leaving
   it out would search less than the restrict scope, so it is named in the
   first tier. Either way discovery never searches less than the restrict
   scope. The failure is recorded on each check (`error`), in
   `<gene>_pmids_alias_checks.json`, in a warning and in
   `stats["alias_checks_failed"]`; it is not a failed query, because no
   search is missing.
8. **Synonyms the user names are not checked.** A user who names a synonym
   has decided to search it.

## Synonym checks

`check_aliases_for_open_search` keeps a synonym when at least 1% of the
PubMed records naming it (title or abstract) also name the gene symbol. The
share separates the two kinds of synonym across a wide gap: every dropped
synonym with records is at or below 0.76% (MYBPC3's FHC, 8 of 1,056; then
HB2 0.31%, AD2 and HB1 0.22%, IRIS 0.12%, IVF 0.05%, FAD 0.008%, and 15 at
0%), and the lowest kept is SCN5A's ICCD at 1.53% (5 of 327). hERG, KCNH2's
most-used name, is at 6.04% (271 of 4,485 records) because most hERG papers
are drug-block pharmacology that never names KCNH2; it still adds 728 PMIDs
and 4 gold PMIDs to the open lanes that nothing else names, and Nav1.5 adds
233 PMIDs and 18 gold PMIDs. A synonym more than 100 times as frequent as the
symbol is always dropped, since it cannot share more records with the symbol
than the symbol has; that is the case the warning covers.

Thresholds from 0.5% to 2% drop the same synonyms apart from FHC (kept at
0.5%) and ICCD (dropped at 2%), with the same gold; 5% also drops SCN5A HH1,
KCNQ1 RWS, KCNH2 ERG1 and APOE LPG and removes 4 gold PMIDs from the open
queries. 1% sits in the middle of the flat range on a log scale. The one gold
PMID the 1% rule takes out of the open queries (SCN5A 11417215, a study of
idiopathic ventricular fibrillation (IVF) mutations whose gold rows count no
person) is still discovered: PubMind returns it.

The rules weighed, evaluated exactly on the per-synonym hit lists (a PMID
leaves an open query only when every name matching it is dropped):

### Candidate synonym rules, all genes

| Rule | Synonyms dropped | PMIDs removed from `union4_unchecked` (gold) | PMIDs removed from a run without disease terms (gold) | Keeps hERG, Nav1.5 | Drops IVF, HB1, VF1 | Dropped |
|---|---:|---:|---:|---|---|---|
| no check: keep every synonym | 0 | 0 (0) | 0 (0) | yes | **no** | none |
| share >= 1% (production) | 22 | 42,140 (1) | 78,365 (1) | yes | yes | SCN5A CDCD2, SCN5A CMPD2, SCN5A HB1, SCN5A HB2, SCN5A HBBD, SCN5A IVF, SCN5A PFHB1, SCN5A SSS1, SCN5A VF1, KCNQ1 KCNA8, KCNQ1 Kv1.9, KCNQ1 WRS, KCNH2 ERG-1, BRCA1 IRIS, BRCA2 BRCC2, BRCA2 FACD, BRCA2 FAD, BRCA2 GLM3, BRCA2 PNCA2, MYBPC3 CMH4, MYBPC3 FHC, APOE AD2 |
| share >= 0.5% | 21 | 41,767 (1) | 77,339 (1) | yes | yes | SCN5A CDCD2, SCN5A CMPD2, SCN5A HB1, SCN5A HB2, SCN5A HBBD, SCN5A IVF, SCN5A PFHB1, SCN5A SSS1, SCN5A VF1, KCNQ1 KCNA8, KCNQ1 Kv1.9, KCNQ1 WRS, KCNH2 ERG-1, BRCA1 IRIS, BRCA2 BRCC2, BRCA2 FACD, BRCA2 FAD, BRCA2 GLM3, BRCA2 PNCA2, MYBPC3 CMH4, APOE AD2 |
| share >= 2% | 23 | 42,173 (1) | 78,686 (1) | yes | yes | SCN5A CDCD2, SCN5A CMPD2, SCN5A HB1, SCN5A HB2, SCN5A HBBD, SCN5A ICCD, SCN5A IVF, SCN5A PFHB1, SCN5A SSS1, SCN5A VF1, KCNQ1 KCNA8, KCNQ1 Kv1.9, KCNQ1 WRS, KCNH2 ERG-1, BRCA1 IRIS, BRCA2 BRCC2, BRCA2 FACD, BRCA2 FAD, BRCA2 GLM3, BRCA2 PNCA2, MYBPC3 CMH4, MYBPC3 FHC, APOE AD2 |
| share >= 5% | 27 | 43,118 (4) | 81,853 (4) | yes | yes | SCN5A CDCD2, SCN5A CMPD2, SCN5A HB1, SCN5A HB2, SCN5A HBBD, SCN5A HH1, SCN5A ICCD, SCN5A IVF, SCN5A PFHB1, SCN5A SSS1, SCN5A VF1, KCNQ1 KCNA8, KCNQ1 Kv1.9, KCNQ1 RWS, KCNQ1 WRS, KCNH2 ERG-1, KCNH2 ERG1, BRCA1 IRIS, BRCA2 BRCC2, BRCA2 FACD, BRCA2 FAD, BRCA2 GLM3, BRCA2 PNCA2, MYBPC3 CMH4, MYBPC3 FHC, APOE AD2, APOE LPG |
| shape: drop 3 characters or fewer | 13 | 29,588 (4) | 57,170 (5) | yes | yes | SCN5A HB1, SCN5A HB2, SCN5A HH1, SCN5A IVF, SCN5A VF1, KCNQ1 LQT, KCNQ1 RWS, KCNQ1 WRS, RYR2 RyR, BRCA2 FAD, MYBPC3 FHC, APOE AD2, APOE LPG |
| shape: drop 4 letters or fewer | 14 | 43,586 (5) | 85,951 (46) | **no** | **no** | SCN5A HBBD, SCN5A ICCD, SCN5A IVF, KCNQ1 LQT, KCNQ1 RWS, KCNQ1 WRS, KCNH2 hERG, RYR2 RyR, BRCA1 IRIS, BRCA1 PSCP, BRCA2 FACD, BRCA2 FAD, MYBPC3 FHC, APOE LPG |
| frequency: drop more records than the symbol | 5 | 38,362 (5) | 69,239 (45) | **no** | **no** | SCN5A IVF, KCNH2 hERG, RYR2 RyR, BRCA1 IRIS, MYBPC3 FHC |
| frequency: drop more than 5x the symbol's records | 1 | 22,779 (1) | 34,945 (1) | yes | **no** | SCN5A IVF |
| variant language: drop below 10% of records | 15 | 38,092 (1) | 65,933 (1) | yes | **no** | SCN5A CDCD2, SCN5A HB2, SCN5A ICCD, SCN5A IVF, SCN5A VF1, KCNQ1 KCNA8, KCNQ1 Kv1.9, KCNQ1 RWS, KCNQ1 WRS, KCNH2 H-ERG, BRCA1 BRCC1, BRCA1 IRIS, BRCA2 GLM3, BRCA2 PNCA2, APOE LPG |
| variant language: drop below 20% of records | 22 | 39,289 (1) | 70,548 (1) | yes | yes | SCN5A CDCD2, SCN5A HB1, SCN5A HB2, SCN5A ICCD, SCN5A IVF, SCN5A VF1, KCNQ1 KCNA8, KCNQ1 Kv1.9, KCNQ1 RWS, KCNQ1 WRS, KCNH2 H-ERG, RYR2 RYR-2, RYR2 RyR, BRCA1 BRCC1, BRCA1 IRIS, BRCA1 PSCP, BRCA2 BRCC2, BRCA2 FACD, BRCA2 GLM3, BRCA2 PNCA2, APOE AD2, APOE LPG |

### Synonym checks (kept when at least 1% of the synonym's records also name the symbol)

| Gene | Synonym | Records | With symbol | Share | Kept | Records ÷ symbol's | Variant-language share | Only this synonym: PMIDs (gold) | Of those, beyond (a) in `union4_unchecked` (gold) | Of those, inside (a) (gold) |
|---|---|---:|---:|---:|---|---:|---:|---:|---:|---:|
| SCN5A | Nav1.5 | 1033 | 292 | 28.27% | yes | 0.4258 | 0.4356 | 722 (32) | 233 (18) | 58 (9) |
| SCN5A | CDCD2 | 2 | 0 | 0.00% | **no** | 0.0008 | 0.0 | 2 (0) | 0 (0) | 0 (0) |
| SCN5A | CMD1E | 2 | 1 | 50.00% | yes | 0.0008 | 0.5 | 1 (0) | 1 (0) | 0 (0) |
| SCN5A | CMPD2 | 10 | 0 | 0.00% | **no** | 0.0041 | 0.2 | 10 (0) | 3 (0) | 0 (0) |
| SCN5A | HB1 | 454 | 1 | 0.22% | **no** | 0.1871 | 0.1278 | 348 (0) | 131 (0) | 0 (0) |
| SCN5A | HB2 | 318 | 1 | 0.31% | **no** | 0.1311 | 0.0881 | 212 (0) | 46 (0) | 0 (0) |
| SCN5A | HBBD | 43 | 0 | 0.00% | **no** | 0.0177 | 0.4186 | 43 (0) | 21 (0) | 0 (0) |
| SCN5A | HH1 | 317 | 14 | 4.42% | yes | 0.1307 | 0.2555 | 299 (3) | 102 (3) | 3 (0) |
| SCN5A | ICCD | 327 | 5 | 1.53% | yes | 0.1348 | 0.0306 | 322 (0) | 33 (0) | 1 (0) |
| SCN5A | IVF | 34973 | 18 | 0.05% | **no** | 14.4159 | 0.0733 | 34,952 (1) | 22,779 (1) | 74 (0) |
| SCN5A | LQT3 | 516 | 250 | 48.45% | yes | 0.2127 | 0.7112 | 242 (7) | 0 (0) | 242 (7) |
| SCN5A | PFHB1 | 2 | 0 | 0.00% | **no** | 0.0008 | 1.0 | 2 (0) | 2 (0) | 0 (0) |
| SCN5A | SSS1 | 38 | 0 | 0.00% | **no** | 0.0157 | 0.2632 | 38 (0) | 18 (0) | 0 (0) |
| SCN5A | VF1 | 87 | 0 | 0.00% | **no** | 0.0359 | 0.069 | 86 (0) | 38 (0) | 0 (0) |
| KCNQ1 | Kv7.1 | 292 | 163 | 55.82% | yes | 0.1204 | 0.4829 | 124 (0) | 36 (0) | 11 (0) |
| KCNQ1 | KVLQT1 | 375 | 86 | 22.93% | yes | 0.1546 | 0.5173 | 229 (4) | 54 (0) | 70 (4) |
| KCNQ1 | ATFB1 | 0 | – | – | yes | 0.0 | – | 0 (0) | 0 (0) | 0 (0) |
| KCNQ1 | ATFB3 | 0 | – | – | yes | 0.0 | – | 0 (0) | 0 (0) | 0 (0) |
| KCNQ1 | JLNS1 | 3 | 3 | 100.00% | yes | 0.0012 | 1.0 | 0 (0) | 0 (0) | 0 (0) |
| KCNQ1 | KCNA8 | 2 | 0 | 0.00% | **no** | 0.0008 | 0.0 | 1 (0) | 0 (0) | 0 (0) |
| KCNQ1 | KCNA9 | 5 | 1 | 20.00% | yes | 0.0021 | 0.6 | 1 (0) | 0 (0) | 0 (0) |
| KCNQ1 | Kv1.9 | 1 | 0 | 0.00% | **no** | 0.0004 | 0.0 | 1 (0) | 0 (0) | 0 (0) |
| KCNQ1 | LQT | 399 | 63 | 15.79% | yes | 0.1645 | 0.6316 | 267 (1) | 60 (0) | 165 (1) |
| KCNQ1 | LQT1 | 597 | 240 | 40.20% | yes | 0.2462 | 0.665 | 267 (4) | 0 (0) | 267 (4) |
| KCNQ1 | RWS | 501 | 21 | 4.19% | yes | 0.2066 | 0.0699 | 473 (0) | 196 (0) | 0 (0) |
| KCNQ1 | SQT2 | 27 | 11 | 40.74% | yes | 0.0111 | 0.5556 | 15 (0) | 5 (0) | 3 (0) |
| KCNQ1 | WRS | 1049 | 0 | 0.00% | **no** | 0.4326 | 0.0791 | 1,048 (0) | 544 (0) | 1 (0) |
| KCNH2 | hERG | 4485 | 271 | 6.04% | yes | 4.1566 | 0.2366 | 3,870 (44) | 728 (4) | 537 (40) |
| KCNH2 | HERG1 | 238 | 27 | 11.34% | yes | 0.2206 | 0.3361 | 121 (0) | 51 (0) | 15 (0) |
| KCNH2 | Kv11.1 | 301 | 97 | 32.23% | yes | 0.279 | 0.4419 | 79 (0) | 21 (0) | 13 (0) |
| KCNH2 | KVLQT2 | 0 | – | – | yes | 0.0 | – | 0 (0) | 0 (0) | 0 (0) |
| KCNH2 | ERG-1 | 62 | 0 | 0.00% | **no** | 0.0575 | 0.2581 | 21 (0) | 8 (0) | 0 (0) |
| KCNH2 | ERG1 | 368 | 15 | 4.08% | yes | 0.3411 | 0.2609 | 281 (0) | 101 (0) | 3 (0) |
| KCNH2 | H-ERG | 15 | 2 | 13.33% | yes | 0.0139 | 0.0667 | 3 (0) | 0 (0) | 0 (0) |
| KCNH2 | LQT2 | 645 | 190 | 29.46% | yes | 0.5978 | 0.6868 | 301 (3) | 0 (0) | 301 (3) |
| KCNH2 | SQT1 | 58 | 16 | 27.59% | yes | 0.0538 | 0.8276 | 27 (0) | 16 (0) | 4 (0) |
| RYR2 | ryanodine receptor 2 | 564 | 408 | 72.34% | yes | 0.2088 | 0.3741 | 153 (5) | 37 (0) | 32 (5) |
| RYR2 | ARVC2 | 7 | 5 | 71.43% | yes | 0.0026 | 0.8571 | 1 (0) | 0 (0) | 1 (0) |
| RYR2 | ARVD2 | 16 | 12 | 75.00% | yes | 0.0059 | 0.9375 | 4 (0) | 0 (0) | 4 (0) |
| RYR2 | RYR-2 | 92 | 75 | 81.52% | yes | 0.0341 | 0.163 | 0 (0) | 0 (0) | 0 (0) |
| RYR2 | RyR | 3153 | 492 | 15.60% | yes | 1.1673 | 0.1541 | 2,641 (0) | 557 (0) | 27 (0) |
| RYR2 | VACRDS | 0 | – | – | yes | 0.0 | – | 0 (0) | 0 (0) | 0 (0) |
| RYR2 | VTSIP | 1 | 1 | 100.00% | yes | 0.0004 | 1.0 | 0 (0) | 0 (0) | 0 (0) |
| BRCA1 | BRCC1 | 2 | 1 | 50.00% | yes | 0.0001 | 0.0 | 1 (0) | 0 (0) | 0 (0) |
| BRCA1 | FANCS | 27 | 18 | 66.67% | yes | 0.0012 | 0.7407 | 9 (0) | 4 (0) | 1 (0) |
| BRCA1 | breast cancer 1 | 1161 | 366 | 31.52% | yes | 0.0495 | 0.3006 | 793 (0) | 0 (0) | 793 (0) |
| BRCA1 | BRCAI | 31 | 20 | 64.52% | yes | 0.0013 | 0.7419 | 11 (0) | 1 (0) | 7 (0) |
| BRCA1 | BROVCA1 | 0 | – | – | yes | 0.0 | – | 0 (0) | 0 (0) | 0 (0) |
| BRCA1 | IRIS | 26794 | 33 | 0.12% | **no** | 1.1421 | 0.057 | 26,759 (0) | 13,925 (0) | 121 (0) |
| BRCA1 | PNCA4 | 0 | – | – | yes | 0.0 | – | 0 (0) | 0 (0) | 0 (0) |
| BRCA1 | PPP1R53 | 0 | – | – | yes | 0.0 | – | 0 (0) | 0 (0) | 0 (0) |
| BRCA1 | PSCP | 117 | 7 | 5.98% | yes | 0.005 | 0.1368 | 110 (0) | 39 (0) | 2 (0) |
| BRCA1 | RNF53 | 0 | – | – | yes | 0.0 | – | 0 (0) | 0 (0) | 0 (0) |
| BRCA2 | FANCD1 | 148 | 122 | 82.43% | yes | 0.011 | 0.7973 | 23 (0) | 19 (0) | 0 (0) |
| BRCA2 | BRCC2 | 6 | 0 | 0.00% | **no** | 0.0004 | 0.1667 | 6 (0) | 2 (0) | 0 (0) |
| BRCA2 | FACD | 60 | 0 | 0.00% | **no** | 0.0044 | 0.1167 | 60 (0) | 17 (0) | 0 (0) |
| BRCA2 | breast cancer 2 | 562 | 98 | 17.44% | yes | 0.0417 | 0.2384 | 464 (0) | 350 (0) | 0 (0) |
| BRCA2 | BROVCA2 | 0 | – | – | yes | 0.0 | – | 0 (0) | 0 (0) | 0 (0) |
| BRCA2 | FAD | 12337 | 1 | 0.01% | **no** | 0.9144 | 0.2059 | 12,315 (0) | 3,783 (0) | 0 (0) |
| BRCA2 | FAD1 | 63 | 25 | 39.68% | yes | 0.0047 | 0.5397 | 16 (0) | 7 (0) | 0 (0) |
| BRCA2 | FANCD | 13 | 2 | 15.38% | yes | 0.001 | 0.3846 | 9 (0) | 8 (0) | 0 (0) |
| BRCA2 | GLM3 | 6 | 0 | 0.00% | **no** | 0.0004 | 0.0 | 6 (0) | 2 (0) | 0 (0) |
| BRCA2 | PNCA2 | 1 | 0 | 0.00% | **no** | 0.0001 | 0.0 | 1 (0) | 0 (0) | 0 (0) |
| BRCA2 | XRCC11 | 3 | 2 | 66.67% | yes | 0.0002 | 1.0 | 1 (0) | 1 (0) | 0 (0) |
| MYBPC3 | MYPBC3 | 18 | 13 | 72.22% | yes | 0.0181 | 0.9444 | 4 (0) | 2 (0) | 2 (0) |
| MYBPC3 | MYBP-C | 259 | 27 | 10.42% | yes | 0.2598 | 0.471 | 148 (0) | 29 (0) | 39 (0) |
| MYBPC3 | cMyBP-C | 368 | 97 | 26.36% | yes | 0.3691 | 0.5082 | 41 (0) | 6 (0) | 8 (0) |
| MYBPC3 | cardiac myosin-binding protein C | 604 | 190 | 31.46% | yes | 0.6058 | 0.5795 | 0 (0) | 0 (0) | 0 (0) |
| MYBPC3 | cardiac myosin binding protein C | 604 | 190 | 31.46% | yes | 0.6058 | 0.5795 | 0 (0) | 0 (0) | 0 (0) |
| MYBPC3 | myosin-binding protein C cardiac | 15 | 6 | 40.00% | yes | 0.015 | 0.7333 | 0 (0) | 0 (0) | 0 (0) |
| MYBPC3 | myosin binding protein C cardiac | 15 | 6 | 40.00% | yes | 0.015 | 0.7333 | 0 (0) | 0 (0) | 0 (0) |
| MYBPC3 | CMD1MM | 0 | – | – | yes | 0.0 | – | 0 (0) | 0 (0) | 0 (0) |
| MYBPC3 | CMH4 | 3 | 0 | 0.00% | **no** | 0.003 | 0.6667 | 1 (0) | 0 (0) | 1 (0) |
| MYBPC3 | FHC | 1056 | 8 | 0.76% | **no** | 1.0592 | 0.2528 | 1,026 (0) | 373 (0) | 186 (0) |
| MYBPC3 | LVNC10 | 0 | – | – | yes | 0.0 | – | 0 (0) | 0 (0) | 0 (0) |
| APOE | APO-E | 3191 | 1087 | 34.06% | yes | 0.0991 | 0.2849 | 1,125 (0) | 460 (0) | 52 (0) |
| APOE | apolipoprotein E | 21208 | 14184 | 66.88% | yes | 0.6589 | 0.2594 | 0 (0) | 0 (0) | 0 (0) |
| APOE | apolipoprotein-E | 21208 | 14184 | 66.88% | yes | 0.6589 | 0.2594 | 0 (0) | 0 (0) | 0 (0) |
| APOE | AD2 | 1332 | 3 | 0.22% | **no** | 0.0414 | 0.1824 | 1,329 (0) | 414 (0) | 49 (0) |
| APOE | ApoE4 | 4519 | 2784 | 61.61% | yes | 0.1404 | 0.2547 | 1,450 (0) | 141 (0) | 1,134 (0) |
| APOE | LDLCQ5 | 0 | – | – | yes | 0.0 | – | 0 (0) | 0 (0) | 0 (0) |
| APOE | LPG | 2158 | 67 | 3.10% | yes | 0.067 | 0.0778 | 2,073 (0) | 528 (0) | 32 (0) |

**Out of sample.** `--alias-check-genes` runs the check alone on 48 genes
outside the inventory (`ALIAS_CHECK_GENES`), where nothing can be scored: 25
cardiac, cancer-predisposition, neurological and metabolic genes, five genes
renamed after much of their literature used another symbol (KMT2A, GBA1,
PRKN, ELP1, MRE11), and 18 genes HGNC renamed since 2018 (SEPTIN9, H3-3A,
H3-3B, H1-4, TENT5C, CCN2, NSD2, KMT2D, KMT5B, ODAD1, ODAD2, DNAAF11, DNAAF4,
STING1, TAFAZZIN, MRTFA, KNL1, COQ8A). It drops 120 of 342 synonyms; 70
others have no record. The dropped synonyms are abbreviations that mostly
mean something else (MECP2's RS, 65,378 records; CALM1's caM, 43,844;
CACNA1C's TS; APC's GS; DSP's DP; FBN1's MASS; DNAAF4's RD; MRTFA's MAL;
PCSK9's PC9, none of whose 1,613 records names PCSK9), disease or locus
names, and a few names of the gene that rarely appear with its symbol:
TNNT2's cTnT (36 of 4,674 records; cardiac troponin T is also a serum marker),
KMT2A's HRX (0 of 150) and ALL-1 (4 of 2,736), CHEK2's CDS1 (1 of 342), and
STING1's STING (118 of 15,302) and ERIS (0 of 249). Every renamed gene keeps
its former symbol (KMT2A's MLL 4.75%, GBA1's GBA 4.85%, PRKN's PARK2 6.00%,
ELP1's IKBKAP 24.35%, MRE11's MRE11A 13.23%, STING1's TMEM173 13.79%, TAFAZZIN's TAZ
4.17%, H3-3A's H3F3A 1.46%, the lowest), and so do TP53's P53 (5.94%) and
CHEK2's CHK2 (2.81%). Some kept synonyms bring in mostly other literature,
which costs screening and cap places: CFTR's CF (10.55% of 67,784 records),
HFE's HH (3.23% of 16,052), TAFAZZIN's TAZ (4.17% of 4,841, mostly the
YAP/TAZ pathway), FBN1's WMS (1.31%) and CHEK2's RAD53 (the yeast gene,
1.11%). A dropped synonym is still named in the disease-restricted queries,
so a paper that names it and a disease term is still found; without disease
terms it is searched in the second tier, so nothing the restrict scope finds
is lost when the cap does not bind. 29 of the 120 drops have more records
than the symbol and are logged as warnings; most are such abbreviations
(caM, RS, TS, DP, MASS, RD), and STING is the gene's usual name.

### Synonym check on 48 genes without gold (kept when at least 1% of the synonym's records also name the symbol)

| Gene | Symbol's records | Synonyms | No record | Dropped: synonym (share of its records naming the symbol; records) | Lowest share kept | Dropped with more records than the symbol (warned) |
|---|---:|---:|---:|---|---|---|
| LMNA | 2,469 | 18 | 2 | CDDC (0.00%; 17), FPL (0.50%; 1,811), IDC (0.04%; 4,827), LDP1 (0.00%; 14), LFP (0.02%; 4,759), PRO1 (0.00%; 450) | LMN1 (5.88%; 34) | IDC, LFP |
| MYH7 | 1,504 | 10 | 5 | CMH1 (0.00%; 18), MYHCB (0.00%; 3), SPMD (0.00%; 222), SPMM (0.00%; 19) | MPD1 (15.71%; 70) | none |
| TTN | 2,126 | 12 | 4 | CMH9 (0.00%; 20), CMPD4 (0.00%; 3), TMD (0.10%; 11,479) | LGMD2J (42.86%; 14) | TMD |
| PKP2 | 519 | 1 | 0 | none | ARVD9 (100.00%; 1) | none |
| DSP | 5,603 | 2 | 1 | DP (0.11%; 35,099) | – | DP |
| FLNC | 519 | 11 | 4 | ABP-280 (0.00%; 71), ABPA (0.00%; 1,532), FLN2 (0.00%; 22), MPD4 (0.00%; 6), RCM5 (0.00%; 1) | ABPL (2.86%; 35) | ABPA |
| TNNT2 | 630 | 7 | 1 | CMH2 (0.43%; 463), CMPD2 (0.00%; 10), RCM3 (0.00%; 4), TnTC (0.00%; 33), cTnT (0.77%; 4,674) | CMD1D (25.00%; 4) | cTnT |
| KCNJ2 | 539 | 7 | 1 | HHBIRK1 (0.00%; 1), HHIRK1 (0.00%; 2) | IRK1 (1.27%; 158) | none |
| CACNA1C | 1,024 | 11 | 3 | CACH2 (0.00%; 5), CACN2 (0.00%; 15), CACNL1A1 (0.00%; 10), CCHL1A1 (0.00%; 1), TS (0.11%; 39,532) | Ca(V)1.2 (8.51%; 1,128) | TS |
| CALM1 | 318 | 13 | 1 | CAM2 (0.80%; 125), CAMB (0.00%; 251), CAMC (0.00%; 125), CAMI (0.00%; 361), CAMIII (0.00%; 8), CPVT4 (0.00%; 1), DD132 (0.00%; 1), PHKD (0.00%; 6), PHKD1 (0.00%; 1), caM (0.08%; 43,844) | CAM3 (1.96%; 51) | CAMI, caM |
| TP53 | 31,970 | 5 | 1 | BCC7 (0.00%; 2) | P53 (5.94%; 119,677) | none |
| PTEN | 26,134 | 11 | 2 | CWS1 (0.00%; 1), DEC (0.03%; 19,547), GLM2 (0.00%; 19), MHAM (0.00%; 26) | BZS (1.89%; 424) | none |
| MLH1 | 6,052 | 8 | 3 | COCA2 (0.00%; 5), FCC2 (0.00%; 12) | hMLH1 (6.62%; 1,797) | none |
| MSH2 | 5,215 | 9 | 2 | COCA1 (0.00%; 2), FCC1 (0.00%; 73), LCFS2 (0.00%; 1), LYNCH1 (0.00%; 1) | hMSH2 (9.21%; 1,303) | none |
| PALB2 | 1,818 | 3 | 2 | none | FANCN (87.93%; 58) | none |
| ATM | 22,371 | 8 | 0 | AT1 (0.04%; 11,698), ATA (0.97%; 6,617), ATC (0.39%; 6,099), ATD (0.14%; 2,939), ATE (0.03%; 13,589), TELO1 (0.00%; 7) | ATDC (4.00%; 125) | none |
| CHEK2 | 2,030 | 8 | 2 | CDS1 (0.29%; 342), HuCds1 (0.00%; 2), LFS2 (0.00%; 4) | RAD53 (1.11%; 630) | none |
| APC | 33,750 | 7 | 2 | DP2 (0.24%; 833), DP3 (0.24%; 413), GS (0.14%; 35,241) | BTPS2 (14.29%; 7) | GS |
| SCN1A | 1,862 | 14 | 5 | NAC1 (0.00%; 538) | SCN1 (22.50%; 40) | none |
| MECP2 | 4,116 | 9 | 2 | RS (0.14%; 65,378), RTS (0.01%; 10,599) | PPMX (25.00%; 20) | RS, RTS |
| LDLR | 8,321 | 3 | 1 | none | LDL receptor (26.08%; 8,252) | none |
| PCSK9 | 7,750 | 7 | 1 | FHCL3 (0.00%; 16), PC9 (0.00%; 1,613) | FH3 (1.70%; 59) | none |
| CFTR | 14,053 | 7 | 2 | MRP7 (0.00%; 102) | CF (10.55%; 67,784) | none |
| HFE | 4,134 | 5 | 2 | none | HH (3.23%; 16,052) | none |
| FBN1 | 1,889 | 12 | 1 | MASS (0.01%; 1,384,737), MFLS (0.00%; 77), SGS (0.10%; 4,212), SSKS (0.00%; 12) | WMS (1.31%; 2,060) | MASS, SGS |
| KMT2A | 1,707 | 12 | 1 | ALL-1 (0.15%; 2,736), ALL1 (0.00%; 230), CXXC7 (0.00%; 1), GAS7 (0.00%; 145), HRX (0.00%; 150), HTRX (0.00%; 83), HTRX1 (0.00%; 35), TRX1 (0.00%; 1,174) | MLL (4.75%; 6,365) | ALL-1 |
| GBA1 | 1,063 | 3 | 0 | GCB (0.00%; 2,036), GLUC (0.00%; 1,712) | GBA (4.85%; 3,051) | GCB, GLUC |
| PRKN | 874 | 4 | 1 | PDJ (0.00%; 56) | AR-JP (3.33%; 120) | none |
| ELP1 | 216 | 6 | 0 | DYS (0.04%; 2,633), FD (0.36%; 19,002) | IKAP (19.05%; 126) | DYS, FD |
| MRE11 | 2,385 | 4 | 1 | MRE11B (0.00%; 1) | MRE11A (13.23%; 189) | none |
| SEPTIN9 | 170 | 7 | 2 | AF17q25 (0.00%; 3), MSF (0.00%; 2,047), SINT1 (0.00%; 7) | MSF1 (4.76%; 21) | MSF |
| H3-3A | 89 | 4 | 1 | H3F3 (0.00%; 16) | H3F3A (1.46%; 549) | none |
| H3-3B | 52 | 3 | 1 | none | H3F3B (7.56%; 119) | none |
| H1-4 | 185 | 7 | 1 | H1s-4 (0.00%; 1) | RMNS (1.52%; 66) | none |
| TENT5C | 29 | 1 | 0 | none | FAM46C (14.63%; 82) | none |
| CCN2 | 1,248 | 7 | 1 | IBP-8 (0.00%; 2), KMD (0.00%; 321), NOV2 (0.00%; 11) | CTGF (11.64%; 5,643) | none |
| NSD2 | 363 | 8 | 1 | KMT3F (0.00%; 2), TRX5 (0.00%; 8) | WHS (2.83%; 776) | none |
| KMT2D | 1,375 | 9 | 2 | AAD10 (0.00%; 6), ALR (0.42%; 1,200), KMS (0.00%; 1,879) | MLL2 (19.01%; 426) | KMS |
| KMT5B | 62 | 4 | 0 | CGI-85 (0.00%; 1), CGI85 (0.00%; 1) | SUV420H1 (13.75%; 80) | none |
| ODAD1 | 11 | 2 | 0 | CILD20 (0.00%; 1) | CCDC114 (7.69%; 26) | none |
| ODAD2 | 7 | 3 | 1 | gudu (0.00%; 20) | ARMC4 (5.00%; 40) | gudu |
| DNAAF11 | 6 | 5 | 2 | LRTP (0.00%; 50), tilB (0.00%; 53) | LRRC6 (5.71%; 35) | LRTP, tilB |
| DNAAF4 | 24 | 7 | 2 | DYX1 (0.00%; 14), EKN1 (0.00%; 5), RD (0.00%; 31,992) | DYX1C1 (5.83%; 103) | RD |
| STING1 | 274 | 10 | 0 | ERIS (0.00%; 249), NET23 (0.00%; 2), STING (0.77%; 15,302), STING-beta (0.00%; 3), hMITA (0.00%; 1) | MITA (1.09%; 274) | STING |
| TAFAZZIN | 401 | 8 | 1 | EFE (0.49%; 617), EFE2 (0.00%; 8) | G4.5 (3.69%; 271) | EFE |
| MRTFA | 449 | 5 | 0 | MAL (0.18%; 9,855) | BSAC (1.36%; 295) | MAL |
| KNL1 | 206 | 9 | 2 | CT29 (0.00%; 8), D40 (0.29%; 351) | AF15Q14 (22.22%; 9) | D40 |
| COQ8A | 60 | 6 | 0 | none | CABC1 (7.14%; 14) | none |

342 synonyms over 48 genes; 120 dropped, 70 named by no record, 29 dropped with more records than the symbol.

## Other findings

**ClinGen labels never reach gvf-run here.**
`gene_literature/disease_context.py::fetch_clinigen_gene_validity_curations`
reads ClinGen's CSV with `urllib`, which fails certificate verification on
this workstation (`CERTIFICATE_VERIFY_FAILED ... unable to get local issuer
certificate`; Python's default CA file is `/private/etc/ssl/cert.pem`);
`curl` and `requests` (certifi) download the same file. The context records
the warning and continues with the manual aliases, so this workstation runs
`restrict_manual`, and a gene without a `MANUAL_DISEASE_ALIASES` entry (BRCA2
here, and any gene nobody has studied) gets no disease clause and no disease
in the Tier 2 prompt. The script reads the CSV with `requests` for the
`restrict` rows. Not changed here: the fix also changes the Tier 2 prompt and
the extraction priority terms, which need their own measurement.
Reproduce: `PYTHONPATH=. .venv/bin/python -c "from gene_literature.disease_context import build_gene_disease_context as b; print(b('SCN5A', None).warnings)"`.

**Batched abstract fetch falls back to one PMID per request.** PubMed's text
EFetch reply glues the numbers of records 61, 121 and 181 onto the line
before them (`... [Indexed for MEDLINE]61. J Cardiovasc ...`,
`Conflict of interest statement: None.61. Stem Cell Res ...`,
`PMID: 20301690121. Ocul Immunol ...`).
`harvesting/abstracts.py::split_abstract_records` requires a blank line before
every number, so it rejects every reply of more than 60 records, and
`fetch_abstract_texts` then fetches each of that batch's 200 PMIDs alone: 10
of 10 random 200-PMID batches from this set failed the split; a 60-PMID batch
split cleanly and a 61-PMID batch did not. A fresh `gvf-run` therefore sends
about one EFetch request per discovered PMID instead of one per 200 (here
43,613 PMIDs under the cap in the union scope, 29,872 before it, over the
eight genes); a fix in `harvesting/abstracts.py` (60 PMIDs per request, or
splitting on the `PMID:` lines as `split_text_records` in the script does)
removes nearly all of those requests. For this measurement, the first attempt
through `fetch_abstract_texts` cached 1,000 records in about 5 minutes per
worker; `split_text_records` recovered 2,000 of 2,000 records of those 10
batches (whitespace in the wrapped citation line aside, the same text as the
one-PMID records; 0 of 2,000 Tier 1 decisions differ), and the run that
fetched the other 171,012 records took 27 minutes with three workers.

**Tier 1 drops 9 gold PMIDs wherever they are discovered**, 3 of them carrier gold:
SCN5A 10471492 (Schott 1999, "Cardiac conduction defects associate with
mutations in SCN5A", a record without an abstract), KCNQ1 29151524 and RYR2
35663620 (short case reports). The keyword pattern matches whole words
(`\bmutation\b`), so "mutations" and "variants" do not count. 10471492 is
among the PMIDs the union adds. This is `pipeline/filters.py` and
`config/constants.py`, outside this change.

## Commands

Run from the repository root with the project virtualenv. `get_settings()`
loads `.env` (NCBI_EMAIL, NCBI_API_KEY); no credential is printed or written.

```bash
# Every number above from the cache alone (writes this folder; tables.md,
# per_gene.csv and synonym_checks.csv are reproduced byte for byte, and
# summary.json apart from its "generated" time):
PYTHONPATH=. .venv/bin/python scripts/recall_audit/discovery_gold_coverage.py \
    --compare-union --cache-dir tmp/discovery_union_pass2_20261117/cache --offline

# The synonym check alone on the 48 genes without gold (writes
# alias_checks_out_of_sample.md and .csv here):
PYTHONPATH=. .venv/bin/python scripts/recall_audit/discovery_gold_coverage.py \
    --alias-check-genes --cache-dir tmp/discovery_union_pass2_20261117/cache --offline

# Without --offline, whatever the cache lacks is fetched from NCBI, PubMind
# and ClinGen. A threshold other than production's 1% (--no-write keeps this
# folder):
PYTHONPATH=. .venv/bin/python scripts/recall_audit/discovery_gold_coverage.py \
    --compare-union --cache-dir tmp/discovery_union_pass2_20261117/cache --offline \
    --min-symbol-share 0.02 --no-write
```

The cache (`tmp/discovery_union_pass2_20261117/cache/`, git-ignored) is a
copy of the first pass's cache (`tmp/discovery_union_20261117/cache/`, itself
begun from the 2026-11-14 cache
`.claude/worktrees/literature-phenotype-genotype-9c0089/tmp/discovery_coverage_20261114/cache`,
whose every-hit query lists are reused when their query text matches), with
the PubMed counts and synonyms of the 18 renamed genes added from a review's
live run of `--alias-check-genes` the same day. It holds every hit of each
query by query text (`queries/`), the PubMed counts (`pubmed_counts.json`),
ClinGen's CSV, the PubMind lists, the synonyms
`pipeline.steps.discover_synonyms` resolved, and the PubMed text records
(`abstracts.sqlite`). Text records were fetched with production's EFetch
request (`harvesting.abstracts._efetch_abstract_text`, 200 PMIDs per request)
and split by `split_text_records` in the script (see *Batched abstract fetch
falls back to one PMID per request* above); a PMID a batch did not supply was
fetched alone with `utils.pubmed_utils.fetch_paper_abstract`, as production
does. Tier 1 is `pipeline.filters.KeywordFilter` with `TIER1_MIN_KEYWORDS`
from settings (1) on that text, a PMID without one passing as in
`filter_papers`.

Two kinds of query have no cached list of their own and are answered from
cached lists (`measure_union_gene`; `summary.json` marks each as `derived`),
since PubMed evaluates a Boolean query record by record: a second-tier query
naming only the dropped synonyms is the every-synonym query with the same
keyword clause, restricted to the PMIDs the dropped synonyms' own queries
return; an open lane naming the symbol alone (`union4_symbol_only`) is the
every-synonym lane restricted to the symbol's own query. A query with a
cached list (for example a single dropped synonym's gene query) uses it.

## Files

- `tables.md`: every table the script writes (the ones above and the rest).
- `summary.json`: per gene and configuration: query lists, ESearch requests per
  query, sizes, gold found, gold and dropped baseline PMIDs under each cap,
  Tier 1 counts, new and lost gold PMIDs, synonym checks and rule
  evaluations, and the totals.
- `per_gene.csv`: one row per configuration and gene.
- `synonym_checks.csv`: one row per gene and synonym.
- `alias_checks_out_of_sample.md`, `.csv`: the synonym check on the 48 genes
  without gold (PubMed counts, decisions and warnings only).

No cache, PMID list beyond gold PMIDs, or abstract text is stored here.

## Caveats

- Discovery only: no Tier 2 call, acquisition or extraction. The added gold
  PMIDs still have to pass Tier 2, be acquired and be extracted; only a
  scored run turns the discovery gain into a recall number.
- BRCA1, BRCA2, MYBPC3 and APOE have 6 to 10 gold PMIDs each, so their rows
  show the cap and the PMID cost more than recall; the cap comparisons are
  mostly SCN5A, KCNQ1, KCNH2 and RYR2.
- PubMed changes daily. The restricted (manual clause) and every-synonym query
  lists of the four cardiac genes were read on 2026-11-14 and reused; every
  other list on 2026-11-17. The 7 PMIDs `open5_tiered` and `open5_checked`
  "add" to `open5_all` are papers indexed in between, not a real difference;
  the derived second-tier lists inherit the 2026-11-14 date where they rest on
  those lists.
- The threshold was set from the share distribution of these 82 synonyms. A
  real alias that appears with its symbol in under 1% of its records leaves
  the open lanes (never the restricted queries, and never a run without
  disease terms, where it is searched last); on the genes without gold those
  are TNNT2's cTnT, KMT2A's HRX and ALL-1, CHEK2's CDS1 and STING1's STING
  and ERIS. What that costs STING1 is inferred; there is no gold for it. The
  per-synonym checks in `<gene>_pmids_alias_checks.json` show each decision
  for a new gene.
- The ESearch request counts replay `PubMedClient.search` on the cached hit
  lists, so they are what production sends when nothing fails. The synonym
  counts go through `SynonymFinder`, which waits 0.34 s before each request:
  54 s of waiting for the 159 counts of the eight genes, plus round trips.
