# PubMed discovery coverage of the mixed-gold inventory — 2026-10-17

Does GVF's literature discovery even *list* the papers the gold standard was built from, and how much does the lexical `sorted(union)[:1,500]` cut cost? $0, no LLM, network only.

## Result

| Gene | Gold PMIDs | Union size (5 queries, relevance, ≤10k each) | Found: union, no cut | Found: lexical sort, first 1,500 (code rule) | Found: relevance round-robin, first 1,500 | +Europe PMC (beyond union) | +PubMind (beyond union) | Production path as wired (default sort, retmax 1,500/query, lexical cut, ∪ PubMind, lexical cut) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| SCN5A | 757 | 2,409 (+909 vs 1,500) | 621 (82.0%) | 613 (81.0%) | 498 (65.8%) | 0 (0.0%) | 24 (3.2%) | 598 (79.0%) |
| KCNQ1 | 305 | 2,418 (+918 vs 1,500) | 286 (93.8%) | 224 (73.4%) | 263 (86.2%) | 0 (0.0%) | 2 (0.7%) | 251 (82.3%) |
| KCNH2 | 262 | 1,068 (-432 vs 1,500) | 177 (67.6%) | 177 (67.6%) | 177 (67.6%) | 1 (0.4%) | 5 (1.9%) | 182 (69.5%) |
| RYR2 | 178 | 2,686 (+1,186 vs 1,500) | 150 (84.3%) | 107 (60.1%) | 147 (82.6%) | 0 (0.0%) | 3 (1.7%) | 153 (86.0%) |
| BRCA1 | 10 | 18,921 (+17,421 vs 1,500) | 10 (100.0%) | 4 (40.0%) | 3 (30.0%) | 0 (0.0%) | 0 (0.0%) | 5 (50.0%) |
| BRCA2 | 8 | 13,123 (+11,623 vs 1,500) | 8 (100.0%) | 2 (25.0%) | 2 (25.0%) | 0 (0.0%) | 0 (0.0%) | 6 (75.0%) |
| MYBPC3 | 8 | 981 (-519 vs 1,500) | 6 (75.0%) | 6 (75.0%) | 6 (75.0%) | 0 (0.0%) | 2 (25.0%) | 8 (100.0%) |
| APOE | 6 | 19,856 (+18,356 vs 1,500) | 4 (66.7%) | 1 (16.7%) | 1 (16.7%) | 0 (0.0%) | 2 (33.3%) | 6 (100.0%) |
| **ALL** | 1534 | 61,462 | 1262 (82.3%) | 1134 (73.9%) | 1097 (71.5%) | 1 (0.1%) | 38 (2.5%) | 1209 (78.8%) |

Percentages are of that gene's gold PMIDs (overall row: of all 1,534 gold PMIDs; its union size is the sum of per-gene unions). `+Europe PMC` / `+PubMind` count gold PMIDs that source returned and the PubMed union did not; their raw hit counts and overlap with the lexical cut are in the JSON. † Europe PMC failed for that gene. ‡ PubMind failed or timed out for that gene, so the production-path cell for it is PubMed-only.

## Reading

- The union of the five relevance-ranked queries finds 1262 (82.3%) of gold; the lexical cut keeps 1134 (73.9%), so the cut alone costs 128 gold papers (8.4 points of coverage).
- Cut cost per gene (union − lexical 1,500): SCN5A −8 (1.0 pts), KCNQ1 −62 (20.4 pts), KCNH2 −0 (0.0 pts), RYR2 −43 (24.2 pts), BRCA1 −6 (60.0 pts), BRCA2 −6 (75.0 pts), MYBPC3 −0 (0.0 pts), APOE −3 (50.0 pts).
- The second lexical cut at `discovery.py:203` (after the PubMind merge) is direction-dependent: gold found PubMed-only → after merge+cut: SCN5A 553→598, KCNQ1 270→251, KCNH2 177→182, RYR2 150→153, BRCA1 1→5, BRCA2 1→6, MYBPC3 6→8, APOE 2→6. Where the merged set exceeds the cap, PubMind's additions can push out gold papers PubMed had already found.
- A relevance-ordered cut at the same 1,500 keeps 1097 (71.5%).
- The production path as actually wired (no `sort`, `retmax=1,500` per query, then two lexical cuts) finds 1160 (75.6%) from PubMed alone and 1209 (78.8%) with PubMind merged.
- 6 of 8 genes have a PubMed union larger than 1,500: SCN5A (2,409), KCNQ1 (2,418), RYR2 (2,686), BRCA1 (18,921), BRCA2 (13,123), APOE (19,856).

## Methods

Script: `scripts/recall_audit/discovery_gold_coverage.py`, run 2026-10-17. Gold: every row of `benchmarks/evaluation_tiers/mixed_gold/inventory.tsv` regardless of `status` (1,534 distinct gene–PMID pairs). Queries are built with `gene_literature.discovery.build_gene_keyword_queries(gene, synonyms=None, disease=None, disease_terms=None)`, the same call `discover_pmids_for_gene` makes without a disease clause. Query template (GENE substituted):

0. `("GENE"[Title/Abstract])`
1. `("GENE"[Title/Abstract]) AND (variant OR mutation OR polymorphism)`
2. `("GENE"[Title/Abstract]) AND (pathogenic OR germline OR somatic OR hereditary)`
3. `("GENE"[Title/Abstract]) AND (case report OR cohort OR patient)`
4. `("GENE"[Title/Abstract]) AND (penetrance OR segregation OR co-segregation OR cosegregation OR "cascade screening" OR "cascade testing" OR "unaffected carrier" OR "asymptomatic carrier" OR "mutation carrier" OR kindred OR "prospective cohort")`

Each query was fetched with `utils.pubmed_utils.query_pubmed_with_entrez(query, max_results=10,000, sort="relevance")` (ordered list cached per query under `tmp/plan_exec_20261017/discovery/<GENE>_<i>.json`, with a `retmax=0` probe for the total hit count), and again with no `sort` and `max_results=1,500` (`<GENE>_<i>_default1500.json`) to reproduce what `gene_literature.pubmed_client.PubMedClient.search` actually sends from `discovery.py:174` — that client passes no `sort` parameter, so PubMed returns its default order (most recent first) and the production union is at most 5×1,500 recent PMIDs, not a relevance-ranked set. Cut rules: (b) `sorted(union)[:1,500]` exactly as `discovery.py:188`; (c) round-robin by rank position across the five relevance lists, first-seen order, cut at the same cap; production path = default-sort lists → union → `sorted()[:1,500]` → union PubMind → `sorted()[:1,500]` (`discovery.py:188` and `:203`). Europe PMC: `utils.pubmed_utils.query_europepmc(gene, max_results=1,500)` (the helper clamps `pageSize` to 1,000; `USE_EUROPEPMC` default is False). PubMind: `gene_literature.pubmind_fetcher.PubMindFetcher(email).fetch_pmids_for_gene(gene, max_results=1,500)` in a daemon thread with a 60 s budget per gene (`USE_PUBMIND` default is True). `max_papers_per_source` resolved to 1,500 from `config.settings.get_settings()`. NCBI pacing: 0.11 s between calls (with an API key; 0 E-utilities calls live in this invocation, 120 implied by the cached responses the numbers rest on; 0 LLM calls, $0). Credentials were read from the shell environment and are not recorded anywhere.

## Truncations and failures

Queries whose hit count exceeded the esearch `retmax` ceiling (10,000); only the returned prefix, in relevance order, was fetched (NCBI returns 9,999 for a relevance-sorted retmax of 10,000):

- BRCA1 query 0: PubMed reports 23,324 hits, esearch returned 9,999 (retmax ceiling)
- BRCA1 query 1: PubMed reports 17,782 hits, esearch returned 9,999 (retmax ceiling)
- BRCA1 query 3: PubMed reports 12,512 hits, esearch returned 9,999 (retmax ceiling)
- BRCA2 query 0: PubMed reports 13,420 hits, esearch returned 9,999 (retmax ceiling)
- BRCA2 query 1: PubMed reports 11,624 hits, esearch returned 9,999 (retmax ceiling)
- APOE query 0: PubMed reports 31,962 hits, esearch returned 9,999 (retmax ceiling)
- APOE query 3: PubMed reports 11,063 hits, esearch returned 9,999 (retmax ceiling)

- No network failures.

## Per-gene gold PMIDs the PubMed union never returned

- SCN5A (136): 10711933, 10727647, 11076825, 11304498, 11417215, 11535560, 11748091, 11807557, 12068034, 12123759, 12130695, 12401812, 12566525, 12569154, 12741715, 12835534, 13154113, 14645689, 14678148, 14736536, 14990510, 15028075, 15136511, 15210606, 15272045, 15579534, 15737654, 15805167, 15831816, 15878172, 15898185, 15992733, 16207794, 16244303, 16266366, 16477531, 16505387, 16520741, 16520744, 16674915, … (+96 more in JSON)
- KCNQ1 (19): 11351021, 12051962, 12566525, 15781747, 17222736, 19880070, 21131640, 21482651, 21956039, 23153844, 24689698, 27041096, 28739325, 30369311, 9272155, 9482580, 9702906, 9781056, 9799083
- KCNH2 (85): 10086971, 10220144, 10491368, 10517660, 10841244, 10862094, 10862095, 10862104, 10973849, 10987356, 11170080, 11332568, 11844290, 11854117, 11997281, 12062363, 12621127, 12808265, 14508592, 14556882, 14642687, 14642688, 14642689, 14642690, 14642691, 14714110, 14720170, 14998624, 14998625, 15043509, 15090700, 15176425, 15280442, 15572050, 15851119, 15913580, 15973763, 16029385, 16379539, 16470702, … (+45 more in JSON)
- RYR2 (28): 11208676, 15175074, 15721128, 16517285, 16918210, 17161793, 17199967, 18463390, 18752142, 18849218, 19398665, 19597050, 20106799, 22584762, 22608700, 23094885, 23479668, 23985380, 24147812, 25713214, 27198127, 27401738, 28600387, 28798025, 29447731, 30157307, 31605164, 32660257
- BRCA1: none
- BRCA2: none
- MYBPC3 (2): 33673806, 9541100
- APOE (2): 10432380, 2539388

Per-gene numbers, per-query hit counts, and every miss list: `discovery_gold_coverage.json` beside this file.
