# GST v3.125 · Verification notes

23 December 2026  
DOI 10.5281/zenodo.25530358

## Scope of record 140

Record 140 covers research draft 01. It reports no findings and four observations. The record and the checks described here belong to the drafting process. External peer review remains outstanding.

| Material | SHA-256 |
| --- | --- |
| Draft ZIP | `d4b707ced94b67b18fe5f1d5cc67863d532f6afc57da211c774250efbaee52b0` |
| Draft distribution PDF | `0543131c7a933e30130565c3fe7044def46b96634b70ac6602161813da7424d9` |
| Draft TeX output | `3a06cde942f0341fb666a8ff978c312f45d37c0104c0652b04f93e6c95e74b62` |
| Record 140, 37,253 bytes | `bee0e0fda76e5b572bc78c314324e793e73f164b22129bd891ba145e89fe111c` |

The release retains the three theorem conclusions, the 25 numbered displays, all four JSON files, the tree verifiers and the registration metadata. Theorem 1 lists the five possible pairs explicitly. The two unnumbered identities after (5) and (25) are included in both languages. The only Python files changed since the draft are documents.py, zero125.py, rebuild.py and pdf_check.py.

The titles and DOI values of the three cited preprints were checked against their archived metadata. The input table and nine other inherited files match the v3.124 distribution. The arguments use the split profile, the full multiplicity of the invisible factors, earlier exclusions and the earlier scale results as premises. No new proof of those results is claimed.

## Orders and integer certificates

The English text now states the consequence concerning the five other quadratic factors that appeared in the Japanese proof. Each surviving word contains the five linear letters and its two doubled letters once each. In particular F, H and J are absent. Of the 120 label permutations, only the identity and (12)(34) preserve the set of linear splits. Both preserve the isolated vertex 5 and the set of internal vertices {3,4}. The check in documents.py verifies these facts and the correspondence of the seven rows in the two languages.

The determinant identity after (5) permits the linear residual root to equal an invisible mark. The evaluation of the same residual at a real mark and a nonreal root uses one additive constant. Each invisible real root contributes its full multiplicity. A conjugate pair evaluated at a real lift already contributes a doubled logarithm. Only the real families use the arithmetic–geometric mean bounds. Both children in (6) admit equality. Rounding the logarithmic bound upwards enlarges the set admitted by a branch.

| Check | Result |
| --- | ---: |
| Direct exclusions | 18 |
| Further exclusions by reflection | 13 |
| Surviving orders | 7 |
| Reflection orbits among survivors | 4 |
| Internal nodes | 100,990 |
| Leaves | 101,008 |
| Nonzero multipliers | 6,420,785 |
| Largest absolute multiplier | 278,200,830,433,715,116,278,832 |
| Maximum branch weight | 1,048,576 |
| Maximum depth | 38 |

The internal nodes use 3,221 real quadruples, 8,420 real residual triples, 22,723 nonreal triangles and 66,626 mixed triangles. Inputs 35, 36 and 37 have 206, 693 and 11 leaves. All nine-mark orders are excluded. Reflection pairs 0 with 26, 1 with 19 and 22 with 29. It fixes 30 as a word. The existence of a realization of any of these orders is open.

The two distributed programs each reconstruct the rows and check every leaf using the same integer multipliers. On the 38 inputs, compare125.py checks the actual ordered lists of 14,224 strict rows, 2,321 equations and 20,045 weak rows. The available tests comprise 1,603 real, 2,406 linear, 21,399 nonreal and 14,829 mixed triangles. A test may be used repeatedly. The eleven deliberate corruptions of the first tree were rejected by both programs. Both accepted the original before and after these tests.

Record 140 reports a further construction of rows and an exact check of all supplied leaf sums, together with a comparison of the row counts. The multipliers were found once. No independent search for them was conducted.

## Endpoint equalities and the constant case

Divisibility by the monic cubic takes place with multiplicities. The determinant used in (16) is the determinant denoted by H₀′ in v3.120. Its vanishing in the fiber algebra follows by applying the adjugate to the column relation with final entry one. The zero polynomial is allowed. Both exceptional rows in (15) give resultant degrees 48, 54 and 47 and monic gcd (V − 1)².

The substitution in (20) uses multiplication by (2U)² and remains valid at U = 0. A common finite root implies vanishing of the resultant even if a leading coefficient vanishes. Only this implication is used. The two degrees in (22) are 56 and 50.

For (25), zero125.py verifies the bidegrees, the two cleared identities and the reflection identity after (25). At K Y² ≠ 0 the reflected equation D′ = 0 follows from C = D = 0. This gives the same factor test for v. The main outer resultants have degrees 476 and 472. Exact integer interpolation uses the Sylvester bound 576, checks the input degrees at all 577 evaluation points and checks two additional points. Record 140 reports a separate direct FLINT computation of the degrees and gcd.

A supplemental calculation in zero125.py keeps the original D and eliminates u instead of v at the outer step. The degrees are 476 and 504. This gives the monic gcd

$$
v^{40}(v^2-2v+2)^4(v^2-v-1)^3(v-1)^{22}(v+1)^{10}.
$$

The extra factors cause no ambiguity. Adjoining v − 1 or v + 1 to A, B, R, C, D gives the unit ideal in each case, even without adding a constraint on u. This extra calculation is separate from the four terminal bases used in the proof. Neither the general constant branch nor length three itself has been excluded.

## Development and reproduction

In the exploratory linear program a trial used the wrong sign for the normalization of log 2. The trial supports were discarded. The normalization was corrected to +1 before recovery of the accepted certificates. Other searches reached depth or visit limits or gave inconclusive numerical results. None of these outcomes supplies a proof. Preliminary symbolic checks required expansion before coefficient extraction. A line-width issue was corrected during typesetting. When the extra identities were added, the first document comparison misread a closing math delimiter as an opening one. The final check distinguishes the 25 numbered displays from the two extra identities and compares both sets separately.

Record 140 reports that pdfTeX 1.40.25 gave two identical draft builds but failed the strict comparison against the archived 1.40.26 binary. The visual comparison matched all eleven pages. The release host reproduced the draft TeX output exactly with pdfTeX 1.40.26. The first versions of three auxiliary checks in record 140 required fixes to line handling and exit-code selection, unequal page counts and fault detection. The corrected checks are described in that record. They are external to this archive.

For the release, two clean two-pass builds agree byte for byte. Storage reserialized the distribution PDF. The separate English file and the archived article use the same retrieved bytes. Text and RGB comparisons of the distribution against both builds pass on all eleven pages at 100 and 200 dpi. The separate digests are in results/pdf_check.json. See README.md for the strict and visual comparison commands.
