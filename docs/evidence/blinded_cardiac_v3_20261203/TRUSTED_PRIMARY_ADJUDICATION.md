# Review of the trusted phenotype claims

The review covered all 32 trusted exports after the references were locked. Each arm emitted 28 variant rows. I compared every emitted affected and unaffected integer with the source reference and reviewed the cited packet when an integer fell outside the locked counts. The [adjudication ledger](trusted_primary_adjudication.csv) records all 28 primary integers across both arms and the output of all five papers with no eligible human carrier allele.

| Scope | V2 | V3 |
|---|---:|---:|
| Exact integers among 12 evaluable primary cells | 10 | 8 |
| Wrong integers among those 12 cells | 1 | 0 |
| Abstentions among those 12 cells | 1 | 4 |
| Integers on 24 indeterminate primary cells | 5 | 1 |
| Additional integers beyond the three-allele sample | 3 | 0 |
| Total affected or unaffected integers emitted | 19 | 9 |

**V2 emitted seven integers without sufficient support for the target endpoint.** Four occurred on locked alleles. The RYR2 R4608Q count of five came from sudden arrhythmic death events in a family with competing CPVT and CRDS diagnoses and some inferred genotypes. The KCNH2 A228V count of seven came from asymptomatic relatives whose disease-negative assessments were unspecified. The CVS paper supplied zero controls with RYR2 S1400Gly and one self-described healthy control with R1119H. Neither value establishes how many CPVT-negative carriers were assessed. The three additional integers came from the same CVS paper. Two counted self-described healthy controls as CPVT-negative and one counted a child with CVS as CPVT-positive. V2 also undercounted the KCNH2 frameshift family by one affected person.

**One endpoint-sensitive integer survived in each arm.** In KCNH2 PMID 41816791, both arms counted the genotyped R356C carrier as affected. The authors explicitly diagnose drug-induced LQTS. They report QT normalization after withdrawal of ciprofloxacin, a Schwartz score of zero, and a variant of uncertain significance. The source supports one acquired case. The locked reference places that person in other for the inherited LQTS analysis. The reader request specified “long QT syndrome,” which left this distinction implicit. Under the inherited endpoint, this adds one primary-count error in each arm. Under an endpoint explicitly including acquired LQTS, the count is supported. Source diagnosis: `corpus/KCNH2/41816791/41816791_FULL_CONTEXT.md`, line 20

V3 emitted zero clearly source-unsupported primary integers beyond that endpoint-sensitive case. It achieved this alongside lower coverage of supported primary cells. V2 emitted one unsupported primary zero, for S1400Gly in the CVS study. V3 emitted no primary zeros in this panel. Both arms omitted the explicitly supported unaffected zero in KCNH2 PMID 32311972.

**Five papers had no eligible new human carrier allele.** Each arm correctly returned an empty trusted export for four. Both returned G601S and N470D from the HEK-293 assay in PMID 35125346. These are two false human-carrier identities per arm, with no clinical carrier or phenotype numbers. Assay evidence: `corpus/KCNH2/35125346/35125346_FULL_CONTEXT.md`, line 83

**No person-level assertion reached either trusted export.** The V3 result is zero wrong-person assignments across zero emitted person records, with zero recovery of the 41 locked person–allele records. Precision of emitted person assignments has no denominator. V2 has no person-level export. The individual recovery denominators were 24 affected, 14 unknown and three other. The seven clinically unaffected R4608Q carriers were reported as an aggregate without individual identifiers.
