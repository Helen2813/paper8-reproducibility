Endometriosis microarray audit | Supplementary data
Auditing data leakage in endometriosis microarray classifiers
Supplementary data | File guide

Read the tab-separated tables as UTF-8. Original Tables S1 to S6 are comma-separated. Preserve GEO accessions as text. The units are records or measured arrays. Individual participant identity could not be verified across series.

data             254 GEO records, phases, links, digests, 48 scan pairs and 34 groups. GEO links lead to the original annotations. Title and source are included. Free-text clinical characteristics are omitted.
literature       Note 6. The file screen65.tsv holds 65 records, including 43 with at least two accessions. IDs 43 to 64 refer to 22 single hits. Each ID identifies one record. The 48-pair crosswalk includes decompressed CEL, ordered intensity and DAT hashes. Evidence about study eligibility differs from verified classifier membership.
mapping          Table S17. Gene and probe crosswalk, classification checks and fixed-weight bounds. No verified historical 258-gene model was recovered.
date             Tables 2 and S7 to S10, Notes 1 to 3. Paired estimates, composition, eligibility, calendar-date comparisons and exploratory tests. Table 2 keeps the original benchmark AUC intervals. The paired bootstrap in overview.tsv uses separate draws.
forest           Notes 4 and 11. intervals.tsv compares training sets of 59 and 33 using deposited matrices. Huang_verified.tsv summarizes simultaneous MAS5 exclusions. Target-specific omissions are separate.
supplementary_data   Original S1 to S6, S11 estimates, S21 values, Table 1 and paired contrasts, class checks, MAS5 isolation checks and the 999 test-label permutations.
checks           Numerical audits and recovered outputs. The 54 fitted configurations and the four single-label experiments are documented in the accompanying code package. Stored-output checks do not reproduce the historical 3,582 fits.

No raw arrays are included. Some tables contain sample-level analytic labels, scores and public accession numbers. Read the limitations in Supplementary Note 8 before interpreting the verification results.

R02 additions
forest/deposited_strict.csv — conditional AUCs and paired differences from the 59-array fit on fixed external subsets. Training sets of 32 and 30 use precautionary exclusions as defined in Table S16. These scores use deposited matrices.
forest/mas5_builds.csv — AUC comparisons for the MAS5 forest across six configurations and five seeds. Columns fast, off and here indicate the archive-matched build, the contraction-disabled control and a subsequent independent software run. The final column counts differences at a diagnostic threshold of 0.5.
