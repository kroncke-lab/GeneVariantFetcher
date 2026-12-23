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

### Per gene: `restrict_manual` ((a) with the manual disease terms only (ClinGen fetch failed))

| Gene | Gold PMIDs | PMIDs discovered | Gold found, no cap | PMIDs kept, cap 10,000 | Gold found, cap 10,000 | Pass Tier 1, no cap | Pass Tier 1, cap | ESearch requests |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| SCN5A | 757 | 2,260 | 544 (71.9%) | 2,260 | 544 (71.9%) | 2,219 | 2,219 | 5 |
| KCNQ1 | 305 | 2,060 | 272 (89.2%) | 2,060 | 272 (89.2%) | 2,028 | 2,028 | 5 |
| KCNH2 | 262 | 2,019 | 238 (90.8%) | 2,019 | 238 (90.8%) | 2,001 | 2,001 | 5 |
| RYR2 | 178 | 760 | 134 (75.3%) | 760 | 134 (75.3%) | 749 | 749 | 5 |
| BRCA1 | 10 | 17,699 | 10 (100.0%) | 10,000 | 10 (100.0%) | 17,420 | 9,963 | 56 |
| BRCA2 | 8 | 26,625 | 8 (100.0%) | 10,000 | 8 (100.0%) | 23,286 | 9,961 | 59 |
| MYBPC3 | 8 | 1,600 | 8 (100.0%) | 1,600 | 8 (100.0%) | 1,580 | 1,580 | 5 |
| APOE | 6 | 18,225 | 6 (100.0%) | 10,000 | 2 (33.3%) | 18,197 | 9,996 | 21 |
| **All** | 1534 | 71,248 | 1220 (79.5%) | 38,699 | 1216 (79.3%) | 67,480 | 38,497 | 161 |

### Per gene: `union4_manual` ((b) with the manual disease terms only)

| Gene | Gold PMIDs | PMIDs discovered | Gold found, no cap | PMIDs kept, cap 10,000 | Gold found, cap 10,000 | Pass Tier 1, no cap | Pass Tier 1, cap | ESearch requests |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| SCN5A | 757 | 3,208 | 668 (88.2%) | 3,208 | 668 (88.2%) | 3,144 | 3,144 | 38 |
| KCNQ1 | 305 | 3,090 | 299 (98.0%) | 3,090 | 299 (98.0%) | 3,026 | 3,026 | 34 |
| KCNH2 | 262 | 3,188 | 253 (96.6%) | 3,188 | 253 (96.6%) | 3,120 | 3,120 | 27 |
| RYR2 | 178 | 2,163 | 158 (88.8%) | 2,163 | 158 (88.8%) | 2,093 | 2,093 | 22 |
| BRCA1 | 10 | 22,803 | 10 (100.0%) | 10,000 | 10 (100.0%) | 22,302 | 9,963 | 112 |
| BRCA2 | 8 | 26,625 | 8 (100.0%) | 10,000 | 8 (100.0%) | 23,286 | 9,961 | 80 |
| MYBPC3 | 8 | 1,888 | 8 (100.0%) | 1,888 | 8 (100.0%) | 1,861 | 1,861 | 30 |
| APOE | 6 | 28,315 | 6 (100.0%) | 10,000 | 2 (33.3%) | 28,115 | 9,996 | 71 |
| **All** | 1534 | 91,280 | 1410 (91.9%) | 43,537 | 1406 (91.7%) | 86,947 | 43,164 | 414 |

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
