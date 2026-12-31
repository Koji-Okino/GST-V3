# GST v3.109 | Proof review and release notes

Koji Okino · SD Lab LLC · 22 December 2026 · DOI 10.5281/zenodo.25453845

## Scope of record 124

The record concerned research draft 01. It reported no finding requiring a change to either theorem. This work was part of manuscript preparation. It makes no claim of independent peer review. The record and its working files are separate from the distribution.

| Method used for the draft | Coverage |
| --- | --- |
| Separate derivations | The covering argument for the columns, the order comparisons, the use of common scale and cancellation, and the validity of simultaneous and repeated deletions |
| Exact recalculation | The inherited inputs, 332 incoming lists, 9,902 deletion witnesses, the two examples and the twelve-root counts. The 17 equations on both cones, the symbolic minor (23), the coefficient (24) and the numerical bounds were checked exactly. |
| Checks at selected points | Series at two points, and separation from earlier centers at sampled points |
| Reading or reliance on earlier results | The height identity, details of the base construction, both identities in (19), the input restriction [4, (5)], the scheme structure, generic length, proper cuts and order of imposing a fixed fiber |
| Outside the draft review | Execution of the packaged replay, new PDF builds and the subsequent release changes |

The input ZIP had SHA-256 cf3ea24003194d299130a1724f5fc1684eaf633443638d1dcabc05807faf4476. The input PDF had SHA-256 c0e0e8226ee01f9d47dfdee90560f8b4abc10781f9ea2317de23874fdc1c38aa. The original draft replay matched five logs and nine tables. Two fresh builds of that draft gave 6196c7ee7113f8de02f4c1cc631abea0a8c2a3678ab3a8f5e436f1d5fe7ecb91 and agreed with the draft distribution in text and RGB pixels on all pages.

## Revisions after record 124

1. Section 1 gives the monic-coefficient argument for strict positivity in (6). Section 2 specifies the common shift, the first eligible index and the first invertible minor, including the empty independent set. Section 3 makes explicit the contribution of stationary partners and the exceptional interval for F. Sections 3 and 4 distinguish the two compatibility rules and specify exactly which projections are scaled in the row argument.
2. Section 5 derives (19) from (3) and (4). The row (0, −1, 1, 1) kills both indicators, and the common factors are coprime to KN. This makes the cancellation proof self-contained given the stated normalization. The twelve-root calculation now gives the counts of partial sets by size and explains the conjugation argument. The five fixed words are in a single sentence.
3. Section 6 gives a single homogeneous separator for all earlier centers. There are 1 + 6 + 14 + 2 + 17 = 40 distinct earlier centers. In the comparison with 41 entries in the draft review, the reflection-invariant surface Sigma was listed in both orientations. The extra occurrence has no effect on the degree count. The release check uses the necessary relations from the indicated equations of the preceding papers, with each center counted once. On the two new parametrizations the separator takes opposite rational functions, both generically nonzero.
4. The four minimal primes on the boundary show that saturation by z leaves the ideal unchanged where lambda is nonzero. In the completed local ring the nonzero transverse determinant gives a single parameter p. The last equation has a unit times p squared as its leading term. This yields length two at the generic point on a nonempty open set of cuts. Reflection transports that condition, and irreducibility allows simultaneous choices.
5. Section 7 specifies the system of parameters and the regular sequence argument. The dimension count for general cuts treats each fixed hyperplane separately. The degree calculation uses the same successive inequalities and cycle multiplicities as [1, (53)] and [3, Section 6]. The reference list is limited to the five directly used papers. No new external reference is required for that substitution.
6. The eleven-root input and all route decisions, the nine generated TSVs, the 26 numbered displays and the registration text agree with the draft. The new verification scripts are counts.py, recheck.py, separate.py and grid.py. README.md explains their dependencies. The new computations remain conditional on the previous mathematical reductions. They do not certify the existence of any retained word.

## Checker history in record 124

The first symbolic determinant computation in cn124 was stopped after 309 seconds before it returned a value. A later fault test stopped at an assertion. Its reporting was corrected. An early dc124 run used a different convention for the file-list digest. In the first fa124 test, 28 of 30 intended changes were detected. One change was inactive on the selected word and one involved the assertion mentioned above. The revised tests reported 30 of 30 targeted cases, eight of eight controls and three of three additional cases. The later fr124 test reported three of three. The original history is retained separately.

## Drafting checks and development record

The first search used fast intersections and array arithmetic for ranking possible sequences. Its successful routes were run again with the original integer generators, set operations and exact rational ranks. Both computations gave the same before and after counts at all 332 stages. The checker trace.py uses a third implementation of the deletion tests, with explicit witnesses and integer minors. It checks all 9,902 deletions. It shares the column generators. The release adds a separate reconstruction in recheck.py.

- Early exploratory runs had missing names in the determinant and generator helpers and an ambiguous module named support in two search directories. The imports were corrected. The packaged replay uses neither search directory.
- An initial comparison also enforced the linear-residual compatibility restriction in test A. This gave 64 instead of 69 surviving columns at the FIJN stage for 011022212. Using only the split condition in A, as specified in Section 3, restored agreement. The more restrictive variant is unnecessary.
- For 111222200 the trial bound u_MI at most u_MB fails for the shorter two-plane list. With zero-based indexing, column 36 has values 2 and 1. Equation (18) uses the factor two. All 62 columns were checked. Longer lists and auxiliary derivative tests are unnecessary.
- Preliminary PDF layout was adjusted for line spacing. Both archived build logs in this package use the revised manuscript. Library storage changed PDF serialization. The archived PDF was read back, and its text and RGB pixels at 100 dpi were compared page by page with both clean builds.
- A provisional source list included pdf_check.py before its page count was updated. The corrected list counts only the 15 byte-identical files. A doubled backslash in the last inline formula of the Japanese proof was corrected separately from the comparison of numbered equations.

The proof uses the two new cones with general cubic cuts. No improvement from a special first cubic is claimed. Neither a twelve-root realization nor the general degree-nine inequality has been established.

## Release verification history

The first attempt to rebuild the draft stopped because the installed TeX distribution had no local pdfLaTeX format. Creating the format and font map in the work directory reproduced the original draft digest. Repeated map entries were removed before the final build. A preliminary document check stopped while the Japanese manuscript still carried the draft label. After both manuscripts were updated, the full document checks passed. No changes to the numerical certificates were needed.

The packaged PDF has SHA-256 b609cddd1d8196c1fcf64dc06ecccf8ce2a1afe4ca39f2be3ca14f1dd5f158f0. The two fresh source builds have SHA-256 a7b6c6072a0f38a929371b1bb8b172aee6d987f0b966f62aa7cff2ff49d9c83b. The comparison covers all 16 pages of extracted text and 100 dpi RGB pixels.
