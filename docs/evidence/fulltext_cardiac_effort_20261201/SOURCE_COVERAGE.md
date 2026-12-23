# Source coverage across the three cardiac panels

All 150 selected papers have a locally verified article body and at least one clinical observation linked to a pre-existing human annotation. All 150 text files match the SHA-256 recorded in the study manifests. The extraction prompt receives the frozen Markdown packet, including its appended text. Images, Office files and PDFs stored alongside the packet are counted separately below.

## What the text reader received

Entries are numbers of papers out of 50 unless shown in parentheses. “Original 50” is the strict November panel. “Next 50” and “Third 50” are its two disjoint replications. The 63 packets with a marked supplement were inspected for study-specific content.

| Text in the supplied packet | Original 50 | Next 50 | Third 50 |
|---|---:|---:|---:|
| Article body with a verified clinical observation | 50 | 50 | 50 |
| Marked supplemental material of any kind | 19 | 21 | 23 |
| Readable study-specific supplementary tables, results, or methods | 6 | 12 | 13 |
| Supplement consisted of figure captions or plot labels | 2 | 0 | 1 |
| Supplement contained an empty heading, file pointer or invalid conversion | 6 | 6 | 6 |
| Fold contained a copy of the main article, publisher pages or forms | 5 | 3 | 3 |
| No separately marked supplement text | 31 | 29 | 27 |
| Apparent pipe-formatted table before the supplemental section (blocks) | 15 (41) | 10 (27) | 17 (48) |
| Apparent pipe-formatted table anywhere in the packet (blocks) | 20 (104) | 17 (161) | 25 (168) |
| Dedicated figure captions (caption entries) | 33 (159) | 27 (118) | 22 (105) |
| Dedicated table captions (caption entries) | 16 (38) | 10 (19) | 12 (27) |
| Dedicated supplement descriptions (entries) | 8 (21) | 8 (14) | 6 (12) |
| Total packet size, bytes | 2,753,491 | 4,364,171 | 10,158,230 |

A readable supplement can contain laboratory methods, cell experiments or a summary of prior literature. Only the separately verified clinical targets enter the count benchmark. A figure caption can itself contain clinical measurements. A pointer to a figure or an OCR list of axis labels preserves considerably less information than the figure.

The table count detects consecutive Markdown pipe rows with at least two occupied cells on at least two lines. Some original tables appear as aligned plain text. PDF conversions can split one table across several blocks, duplicate blocks or turn a page layout into a table. Caption counts cover discrete entries under the generated figure and table caption sections. The per-paper record carries the actual source path, digest and starting line of each marked fold. Classification can be checked against the local article without needing the extraction outputs. [Per-paper source audit](source_panels.csv) · [Summary and field totals](source_panel_summary.json)

## Files stored alongside the text

| Local assets, papers (files) | Original 50 | Next 50 | Third 50 |
|---|---:|---:|---:|
| Images in the dedicated figure directory | 24 (167) | 20 (114) | 16 (88) |
| Any file in the supplement directory | 22 (126) | 21 (106) | 24 (107) |
| PDF or Office file identified from its contents | 10 (27) | 15 (21) | 16 (23) |
| Nonempty supplemental archive | 11 (11) | 8 (8) | 11 (11) |
| Standalone image in a supplement directory | 11 (82) | 8 (72) | 8 (68) |
| Archive with an image member identified by filename | 11 (82) | 8 (72) | 11 (80) |
| Archive with a document or spreadsheet member identified by filename | 5 (11) | 2 (3) | 3 (4) |
| Any locally available image in either directory or archive | 26 | 22 | 22 |

The file count includes extracted archive members when they also exist on disk. The same visual can be stored as a JPEG, GIF, archive member and an extracted file. These counts measure material available for a future image-aware or document-aware reader. They do not identify independent scientific panels or guarantee that every publisher attachment is available. For instance, third-panel SCN5A PMID 29672598 has a placeholder fold in Markdown and an actual local ZIP containing table pictures. In first-panel SCN5A PMID 27566755 the Markdown contains a recovered supplement with patient-frequency tables. Its adjacent file named as a ZIP has an XML response at its start. File signatures and ZIP member counts distinguish these cases.

## Four-gene corpus dry run

The local index contains **5,939 gene–paper records for 5,024 distinct PMIDs**. All indexed records have a corresponding directory and a canonical FULL_CONTEXT file. The index calls 4,942 rows “ok”, 996 “stub” and one “body_only”. A directory scan found 24 additional numeric paper directories lacking that canonical file. The live full-text digest differs from the index in two rows, KCNH2 PMID 36961397 and RYR2 PMID 32508047. The dry-run queue records digests of the actual selected bytes.

| Candidate source queue | Gene–paper jobs | Source bytes |
|---|---:|---:|
| KCNH2 | 860 | 225,200,762 |
| KCNQ1 | 1,375 | 762,655,798 |
| RYR2 | 436 | 169,166,164 |
| SCN5A | 934 | 486,076,188 |
| **All four genes** | **3,605** | **1,643,098,912** |

The four-gene queue covers **3,063 distinct PMIDs**. Each gene–paper job asks for a single gene, so some papers generate several jobs. The text screen found original-body structure in 3,586 jobs. It retained another 19 source-verified benchmark articles with nonstandard structure such as short case letters. Of the 3,605, **150 have the benchmark's independently reviewed body and clinical evidence**. The other 3,455 have provisional source eligibility. An original article on pig production traits (PMID 39834545) and a molecular simulation of KCNQ1 (PMID 29444113) both pass the body screen. Either can legitimately yield an empty patient extraction. The corpus-wide count of complete, clinically relevant, human-targeted papers requires additional adjudication. [Corpus counts and digests](corpus_queue_summary.json)

The screen checks actual local Markdown, cuts off dedicated references, captions and supplements during body triage, and searches for case or article sections with substantive text. It tries a cleaned or data-zone sibling if the canonical source fails. Four complete-looking siblings were selected. Among all 5,963 directories, 910 have an explicit abstract fallback, 85 have a very short or empty source, 24 lack a canonical file without a qualifying sibling, 324 trigger access-page review, 83 require abstract/short-body review and 951 have unstructured text. The 19 independently verified exceptions come from these review categories.

The median queued packet is 38,793 bytes. Sixty-three exceed 1 MB and 33 exceed 4 MB. The ten largest account for 1.20 GB. The largest single packet is 411,659,118 bytes. On the third panel alone the 8,381,006-byte KCNQ1 packet for PMID 32893267 accounts for 83% of input bytes. Single-request feasibility and cost depend on tokenization, provider context, rate limits and output allowances. A source-preserving chunked method requires its own record of which bytes reach which call and how the resulting observations are reconciled. The dry run made no API calls.

## Reproduce

From the repository root, this command checks the 150 locked packets, inspects adjacent files, writes the per-paper coverage tables and rebuilds the dry queue. The audit uses only the public-facing source manifests and local article directories. The JSONL queue contains gene, PMID, source path, SHA-256 and byte count. Its sibling audit CSV also includes all source triage outcomes, including rejected and review-only paths.

```sh
.venv/bin/python docs/evidence/fulltext_cardiac_effort_20261201/source_coverage.py --queue tmp/effort_20261201_screen/cardiac_source_queue.jsonl
```

The corpus is mutable, so a later snapshot can have additional files or different hashes. The index, generated queue and full directory-audit digests for this snapshot are recorded in the summary. Omitting the queue option reruns only the three frozen panels. [Coverage audit and dry-run source](source_coverage.py)
