# Is the Sol max whole-paper reader ready to run on the corpus?

December 1, 2026. No model call was made for this note. Every number comes
from the 150 saved Sol max results, their source packets, the saved score and
the four cardiac reference files. [Recipe](scale_readiness.py) ·
[Output](scale_readiness.json)

## Verdict

Sol max reading the whole packet is the right reader for a complete paper. The
150-paper result reproduces from the raw responses, the prompt was the same
bytes on all three panels, and nearly every row it returned quotes the paper
verbatim.

It replaces the model stages of extraction. It does not replace discovery,
acquisition, source conversion, database loading, the trust gate or review
publishing, and nothing yet carries its JSON into the database.

The prepared queue is not ready to run. It holds 70.5% of the reference rows
for the four genes. A perfect reader over that queue could not exceed that
share of the lab's own annotations.

## What reproduces

| Check | Result |
|---|---:|
| Identities matched, unmatched and missed, rescored from raw responses | 1,182 / 199 / 87, identical to the saved score |
| Packets that render to the stored prompt hash with today's contract | 150 / 150 |
| Saved results bound to that prompt, Sol, max effort | 150 / 150 |
| Identity quotes found verbatim in the packet | 1,385 / 1,387 |
| Count-evidence quotes found verbatim in the packet | 1,926 / 1,932 |
| Papers with every reference identity recovered | 121 / 150 |
| Papers below half recall | 5 / 150 |

The local token estimate matched billed input tokens within 0.01% in each of
the four size bands (55, 84, 10 and 1 papers). The input side of the cost
projection is sound. Output cost for the 28 long-context jobs rests on one
benchmark paper.

Of the 1,182 matched pairs, 1,097 are the same string after converting
three-letter to one-letter residues. The other 85 are frameshift, indel,
splice and cDNA spellings of the reference identity. A handful map a splice
variant onto a reference stop-codon label, which is how the reference recorded
them.

## What the headline leaves out

The 132 of 139 exact carrier counts are one hand-located cell per paper.
Against every reference row in the same 150 papers the supply is lower.

| Field | Reference rows | Supplied | Exact | Supplied where the reference is above zero |
|---|---:|---:|---:|---:|
| Carriers | 1,269 | 906 | 865 | 903 / 1,263 |
| Affected | 1,268 | 687 | 624 | 645 / 1,188 |
| Unaffected | 1,267 | 60 | 38 | 40 / 117 |

One paper explains most of the missing carrier counts. RYR2 PMID 28404607
lists 269 reference rows from an exome referral table that prints zygosity
and no patient count. Sol returned 266 identities there and three carrier
counts. The reference records one carrier per row. The production reader's
table parser gave a carrier count on 235 of those rows, 229 matching the
reference. Whether a listed row is one carrier is a curation rule to settle.
Outside the two papers with the most missing carrier counts (that one and
KCNQ1 PMID 19841300), Sol supplied carriers on 835 of 910 reference rows and
affected counts on 619 of 910.

Unaffected carriers are the weak field. Sol supplied a value on 40 of the 117
reference rows that record an unaffected carrier, and the hand-verified set
holds 14 such cells. That is the count the penetrance estimate most depends
on.

The panels contain no paper that lacks a target-gene observation. Behaviour on
irrelevant, animal, functional and review papers is unmeasured. Of the 3,605
queued jobs, 2,731 have no reference rows for their gene.

## What the prepared queue can reach

The queue was built with the body-structure screen that chose benchmark
papers. Against all 6,971 reference rows in 1,501 papers:

| Local source, by screen outcome | Jobs | Reference papers | Reference rows | Share of rows |
|---|---:|---:|---:|---:|
| Structured article body (queued) | 3,586 | 855 | 4,829 | 69.3% |
| Unstructured text, index status ok (19 queued) | 949 | 262 | 1,055 | 15.1% |
| Abstract only, index status stub | 910 | 174 | 494 | 7.1% |
| Access or login page, index status ok | 324 | 107 | 223 | 3.2% |
| Empty or very short, index status stub | 85 | 75 | 208 | 3.0% |
| Abstract or short body, index status ok | 83 | 16 | 126 | 1.8% |
| Other and unindexed | 26 | 8 | 29 | 0.4% |

The 3,605 queued jobs include 19 verified papers from the other classes and
reach 4,915 rows (70.5%). Sending every packet the index marks ok raises the
reachable share to 89.4% for about 1,340 more jobs with a median size under
half that of the queued set. Abstract-only and empty records (10.1% of rows)
need the paper acquired.

## Independent reviews

Grok 4.7 at xhigh and Gemini 4 Neon at xhigh each read the evidence and reader
code in the repository with a read-only brief. Both reached the same three-part
answer: the reader is supported, bypassing everything around it is not, and the
3,605-job run should wait for tests on unselected and negative papers, a second
generation, and a path into the database and trust gate. Both pointed at the
catalog carrier counts and the 14 unaffected cells. Receipts are stored with
the run under `validation_runs/fulltext_effort150/reviews/` as
`scale-strategy-grok47-xhigh.json` and `scale-strategy-gemini-xhigh.json`.

One reviewer claim was checked and rejected: `tabulate` is a live dependency,
because `harvesting/format_converters.py` calls `DataFrame.to_markdown`.

The ordered gates and the build list are in [`TASKS.md`](../../../TASKS.md).
