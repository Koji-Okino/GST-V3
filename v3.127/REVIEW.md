# GST v3.127 · Verification notes

24 December 2026  
DOI 10.5281/zenodo.25560016

## Record 142 and the release

Record 142 concerns research draft 01. It reports no findings and four observations. It is part of the drafting process. External peer review remains outstanding. The record and its working files are retained separately.

| Source | Bytes | SHA-256 |
| --- | ---: | --- |
| Draft ZIP | 451,737 | `6d724292048f88f27d1a7ad571fb152a2284c6904892614733707b5ba2551f0b` |
| Draft distribution PDF | 261,938 | `7272e940eb3db3d3e56d96877f0f1e3576d8d654affc4855f799d6e43c274e6b` |
| Draft TeX output | 219,402 | `68401685d9ea12037240c45efa65e2485abcec4a4a2adb5c5a54e0b5bf92d910` |
| Record 142 | 35,319 | `a481c7e4df6c27c8e1c048626de050d47e92317a2d793b9546cc38875ff26b80` |

The record reports a separate interval calculation with outward rounding, 145,400 leaves and no unresolved boxes. Its matrix construction and modular determinant tests agree with the draft. Its calculation modulo 2^31 − 1 agrees on the two resultant degrees and on the gcd of degree 478. The local degree checks in that field were consistency checks. The record did not separately compute the fourteen characteristic-zero lower bounds. The release adds a second rational calculation of those bounds.

The four observations concerned the count of inherited files, the TeX version, embedded PDF provenance and reused notation in Section 6. The draft builds using pdfTeX 1.40.25 matched in extracted text and pixels but had a different binary digest. Two fresh two-pass builds in the release environment using 1.40.26 reproduced the draft TeX digest in the table.

## Changes since draft 01

The four conclusions, 47 numbered displays, five data files, title, abstract, six keywords, three references and ZENODO.md are unchanged. All original mathematical programs are retained byte for byte. Four other programs handle the release filename, document comparisons, PDF checks and replay. The five new programs and logs are described below.

- Section 2 gives the original coordinate of the reflected mark. Section 3 spells out the degree argument for the vanishing of the quadratic in the scale.
- Section 4 describes the change of variable for nonmonic exceptional factors as an isomorphism over the rationals.
- Section 5 uses Theorem 2 directly, explains degree preservation for the primitive gcd and gives two additional checks in characteristic zero.
- Section 6 starts from the determinant equation, distinguishes the new ratio from the old variable and defines the proportionality constant and the affine polynomial e explicitly. The determinant restriction in Theorem 4 assumes length three and constant h.
- The Japanese proof follows these changes and identifies the linear factors by their smaller blocks. Both texts contain the same numbered formulas. The metadata and key numerical tables are checked by documents.py.

The v3.126 input ZIP has SHA-256 `afa2c9e1dad264c2adbc2c15376f5ce2a78f29971f4a116d17c3fc2fec813577`. The optional comparison in documents.py covers all twelve unchanged files, including results/cubics122.log and results/poles126.log. The titles and DOIs of the three references were checked against their respective distribution archives.

## Theorem 1

The input words have original indices 0, 1, 19, 22, 26, 29 and 30. The inherited reflection function yields (0,26), (1,19), (22,29), (30). Only the last orbit is excluded here. The two marks are evaluated in opposite charts, including when the distances are equal. The choice of the larger distance for the definition of z is made once. In the reflected evaluation z is unchanged and c is k. Symmetry of an individual realization is never used.

The proof uses the bounds of v3.126 Theorem 2 and identities at both marks. The two inequalities on conjugate sums in the two pole charts are unnecessary. The previous checker is included to verify the inherited bounds. The proof does not assume that a previous inequality in one chart has the same form in another. The formulas for F,H,J exploit both the common factor W and the coefficient in degree four. The positivity of the five quadratics applies to real arguments throughout this order. The third relation at a mark follows by cancelling L, which is positive there.

The symbolic program checks 22 substitutions. The first covering uses a grid with denominator 2^28 and all five discriminant conditions. It closes 111,662 leaves in 223,323 nodes at depth at most 27. It hashes each box's eight endpoint integers in coordinate order, then the rejection label, separated by spaces with a final LF. The second uses a denominator of 3 times 2^36 and cyclic cuts, and omits all five discriminants. It closes 161,862 leaves in 323,723 nodes at depth at most 28. The digest input is the depth, the path as an integer and the rejection label on one line. Consecutive dyadic path intervals and the exact total integer volume are checked in addition to recursive coverage by closed halves. These are distinct implementations of a common mathematical reduction. No probabilistic inference is made from the digests.

The supplementary program reflected127.py starts at t = −k/z in the original chart. With r = 1 − t it evaluates the original quadratics there and compares the five scaled values. It checks that the three residuals in (16) are the indicated multiples of LJ − (A+t)rF, rNH − WIL, and rN(n−r)F − W(r+B)L². This verifies the reflected substitution without imposing symmetry of the endpoint values.

## Theorem 2

The proof uses the length of the fiber algebra, including multiplicities. The determinant in the scale variable may vanish identically. The conditions are the twelve tests from v3.126, computed in the same order from unchanged source functions. The only divisions apart from constants in the opposite-parameter tests are by s, d and K0. The first six tests are even and the last six odd. There are 12 evaluations at the single point and 72 value or derivative tests at the other two. The existence of a fourth, admissible point would give rank at most 83.

The two 84 by 84 minors are recomputed from integer determinants at 792 and 853 points. The degree bounds come from their columns. Exact interpolation uses the product tree for the Lagrange formula with the common denominator L factorial. There are two checks outside each interpolation set. All 623 and 682 coefficients agree with the stored arrays. The primitive gcd has degree 229. The deferred factors 4d−1 and d²+4 are in the seven terminal tests. Neither derivatives nor generic rank assumptions are used in those tests. After expansion over the rationals, adding the row of the nonvanishing target leaves the ranks 84, 84, 158, 83, 156, 154 and 332 unchanged.

The supplementary program modminors127.py uses the matrix and coefficient files from anti127.py. It compares the stored polynomials with determinants evaluated directly modulo 1,000,000,007 and 998,244,353. Each field uses 792 and 853 points. All 3,290 evaluations agree. The exact integer interpolation remains the basis of the proof.

## Theorem 3

The variable s now denotes uv. The averaging parametrization needs no division by 1−2u or 1−2v. The exclusion of w=0 uses v3.125 Theorem 2. Each determinant is divided by the maximum power of w and by integer content. The computation of the two large resultants uses the following separate steps.

1. Interpolate over the field of 1,000,000,007 elements, with degree checks in w at every node and one extra node per resultant. Direct multivariate elimination checks every coefficient up to overall sign. Direct elimination over the field of 1,000,000,009 elements also gives degrees 5381 and 5679 and the indicated gcd of degree 478. These calculations share the determinants and FLINT arithmetic.
2. Prove lower bounds over the rationals at the six rational centers, at infinity and at the four nonlinear factors. The two bounds at infinity are 1145 and 1133. The resulting upper bounds for the degrees are attained in the first finite field. Degree preservation justifies the upper bound on the gcd. No factor in characteristic zero is inferred merely from its appearance modulo a prime.
3. For the rational terminals, compute gcds of resultants in s. For each nonlinear factor, use reduction at the indicated root modulo 109 for an upper bound on the gcd degree. Exact symbolic vanishing supplies the matching lower bound. The leading coefficient of a degree-preserving pivot is a unit in the localization. A point at infinity in the auxiliary projection contributes to the degree analysis but is never counted as an admissible finite solution.

The proof does not require reconstruction of the full integer arrays for the degree-5381 and degree-5679 resultants. These arrays were not reconstructed. The proof establishes the required gcd up to a rational unit by the two bounds. This is distinct from the computation of both integer minors in Theorem 2.

Two additional checks share the twelve tests, the three determinants and FLINT with equalx127.py.

- local127.py recomputes (37) over the rationals with the change w = j + 1/Y, choosing j away from both zero sets. It keeps every term of the transformed polynomials. The rule at nonlinear centers still counts one per distinct conjugate root. In the order of (37) the lower bounds are 47, 139, 273, 3, 1, 2, 1145 and 37, 149, 289, 3, 1, 2, 1133.
- norm127.py checks the initial forms at f1 and computes the gcds over the four number fields. The rational gcds of the three norms have degrees 4, 2, 2 and 7. The common gcds in w over the corresponding fields have degrees 2, 1, 1 and 1. At the last two w values the gcds in s have degree one with the roots in (40). This check of the nonlinear terminals uses no reduction modulo 109.

## Theorem 4

The constant condition concerns h from the endpoint quotients. It does not refer to the scaled pair h of the real proof. Nonvanishing of c, s and c−t follows from Theorems 2 and 3. The product KL is nonzero before normalization. The shortcut from P+Q to H uses D nonzero by v3.125. The two eliminations only impose necessary conditions. Specialization dropping a leading coefficient can add spurious roots. Every remaining factor is handled by using the original four polynomials. The SymPy check compares the three first-stage primitive polynomials with the FLINT outputs up to sign, recomputes the two final degrees and the gcd, and checks the input coefficients from the quotients. The three terminal bases use SymPy.

The supplementary program prop_rank127.py takes the same four compressed polynomials from prop127.py. Modulo each exceptional factor it expands powers of t below the factor degree. It takes monomial multiples of total degree at most six in d and c and clears rational denominators. Appending the respective coefficient vectors of KL, KL and (KL)² leaves the ranks unchanged at 46, 44 and 22, for matrices of sizes 50 by 56, 50 by 56 and 25 by 28. The row-span test gives a separate check of the three ideal memberships.

## Development and limits of the draft

- An exploratory C++ calculation initially had a name collision with a standard-library identifier. It was corrected. A trial omitting the third identity at the mark reached a precision limit with a box still open. Neither trial is used as evidence. Both published interval procedures retain all three identities.
- Some candidate row targets did not lie in the computed spans. The uniform target in (30) passes all seven tests. Exploratory smaller-prime rank searches served only to select the two minors.
- An exploratory direct integer elimination for the equal-value case was stopped. The proof uses the characteristic-zero bounds and finite-field checks described above. The finite tests do not prove the general elimination of p=q or of constant h.
- A preliminary TeX run lacked the local format path. The format and font maps were configured before the clean builds. A preview started before the PDF was ready was repeated after the build.
- The nine negative controls and 5,140 interval comparisons with exact rational endpoints supplement the interval inclusion argument.

## Release verification

The distributed English PDF contains embedded provenance information. The two clean TeX outputs are byte-identical to one another. The distribution PDF and both TeX outputs agree on all 17 pages in extracted text and RGB pixels at 100 and 200 dpi. The release archive includes the standalone PDF retrieved after saving. The file and page digests are in results/pdf_check.json.

| Output | Bytes | SHA-256 |
| --- | ---: | --- |
| TeX output, builds A and B | 221,930 | `aa6e6c697be27f9d1c321daca7b1daf57a97346787d3ec2aa8bb9a0a53f1a7cd` |
| Distributed English PDF | 264,525 | `23795d6daefd0e9bd35546fa9ed9b3fedfce086b9cdc03682467ade0671a271c` |

All 17 page headers now read PREPRINT. After excluding the header, pages 2, 3, 4, 6, 8, 9, 12, 13 and 17 agree with the draft in text and pixels at both resolutions. Fourteen of the fifteen standard logs are unchanged. The document check now compares the numerical rows of (18), (31) and (37) with the logs and checks all four rows of (39). In a separate test on temporary copies, the checker detected eleven simultaneous edits to both texts, one at a time. The edits changed counts, ranks, lower bounds, terminal entries, a letter sign or a gcd exponent. Both unchanged controls passed.

## Scope

The three cited preprints supply the split model, earlier restrictions and fiber-algebra results. We have not reproved each earlier theorem. The checks here do not constitute formal verification. Whether any of the six real orders can occur remains open. The same holds for the existence of a length-three fiber, the remaining case p = q and the general constant case.
