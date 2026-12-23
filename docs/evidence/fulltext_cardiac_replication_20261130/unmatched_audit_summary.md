# Source check of unmatched predictions

Five of eight sampled GVF rows came from another gene or an earlier publication. Two were synonymous SCN5A variants observed in the current study, and one was an alternative spelling of an annotated KCNQ1 insertion. For both full-paper readers, six of eight sampled rows could be traced to a target-gene human observation or an annotated identity. The remaining two rows in each reader’s sample were ambiguous.

| Method | Eligible unmatched identities | Sampled | Source papers in sample | Current-study human observation | Annotated alias | Outside study or gene | Ambiguous |
|---|---:|---:|---:|---:|---:|---:|---:|
| Revised GVF | 66 | 8 | 5 | 2 | 1 | 5 | 0 |
| Codex CLI | 46 | 8 | 4 | 4 | 2 | 0 | 2 |
| Azure | 51 | 8 | 5 | 2 | 4 | 0 | 2 |

Three of the five out-of-scope GVF rows came from tables naming another gene. Two MYH7 variants appeared under RYR2, and one KCNQ1 variant appeared under KCNH2. The remaining two rows attributed variants from cited case reports to the current cohort. Four Codex CLI rows came from a single KCNH2 supplemental patient table.

The two full-paper readers shared four sampled identities, including both ambiguous calls. One article names K897T in a pooled discussion of common polymorphisms without identifying a K897T carrier. A second article prints Y315S alongside 944 A>T, which would change a tyrosine codon to phenylalanine. Another discrepancy could be resolved against the original lab file. Its RYR2 **EXON 3 DELETION** row retained the exact nucleotide spelling **169-?_273+?del**, matching an Azure prediction.

The 24 method-specific draws contain 20 distinct gene–PMID–variant keys. These small samples describe observed error types and reference omissions. They cannot establish overall precision or whether an individual carrier count is correct. All prospective scores and reference annotations remain as frozen.

The sample can be reproduced by running the selector on each final method score. Source line numbers are one-based and use Python’s UTF-8 text `splitlines()` convention. The ledger includes the article SHA-256, score SHA-256, selection hash, line locations, historical annotation lines where applicable, and row rationale. [Predeclared protocol](unmatched_audit_protocol.md) · [Sample and verdicts](unmatched_audit_sample.tsv) · [Selector](sample_unmatched.py)
