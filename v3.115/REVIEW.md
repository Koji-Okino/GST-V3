# GST v3.115 | Proof review and release notes

Koji Okino · SD Lab LLC · 22 December 2026 · DOI 10.5281/zenodo.25476455

## Scope of record 130

Record 130 concerns research draft 01. It reports no findings requiring correction. It is a check made during preparation of the manuscript. No external peer review is claimed. The record distinguishes fresh derivations and exact computations from checks at a rational sample, textual comparisons and arguments read with earlier results taken as premises. It did not execute the supplied programs or recompile the paper. The checks for this release include both operations.

The draft archive and its separate PDF match the recorded digests. The six inherited modules agree byte for byte with the v3.114 release archive. Proposition 2 in that release uses the corrected common neighborhood from the review of v3.114. The logs for all five original tasks and all 340 tuples were reproduced. Two clean builds of the draft produced its recorded native PDF digest. The rendered pages and text agreed with the distributed draft.

The statements of Theorem 1, Lemma 2 and Theorem 3, all 56 numbered displays, the 340 recorded assignments and the registration metadata are unchanged. The release adds details about (26)–(27), (29)–(32) and (48)–(51) to both manuscripts. Section 2 also makes explicit that the residual tracking rule already includes Z, S, W and V at both G and K.

## Derivative test at G

The rational solution space in (26) initially includes every tracked part. If its contact at G is zero, the corresponding logarithmic derivative is integral by (27). Its class modulo the valuation ring is therefore zero. Restrict to the subspace obtained by setting just these part coordinates to zero. Keep both row coordinates for the rows containing G. This restriction makes the empty-span case explicit.

On the full space, the enumerators include every zero-contact coordinate among the terms with strictly smaller bound than a positive target. On the restricted space, a dependence modulo those coordinates becomes an ordinary dependence among the remaining functionals. These tests agree because the annihilator of the restricted space is spanned by the coordinate functionals used to define it.

The program derivative115.py builds the coefficient matrix from the eleven displayed rows, without using the derivative basis in local.py. It uses the existing joint cone routines to compute the bounds. For each of the 153 recorded derivative decisions, it checks the target multiplicity, strict positivity and rational rank condition. The two row combinations in Section 4 give 2L_I = L_N + L_Z and 2L_H = L_L + L_Q. In the 68 cases with zero target on the restricted space, the other two members of the relevant triple have zero contact. The counts are as follows.

| Stationary factor | Derivative decisions | Zero target after restriction | Empty list of smaller bounds after restriction |
|---|---:|---:|---:|
| N | 94 | 52 (H 30, I 20, Z 2) | 16 |
| A | 59 | 16 (I 16) | 12 |
| Total | 153 | 68 | 28 |

All 28 cases in the last column have target I and first flat {2}. These are the cases singled out by the first supplementary observation in record 130. The empty set spans zero. None of these counts adds another exclusion to the totals in (38) and (40).

## Local exclusions

The two enumeration programs implement (21) in different ways. The simultaneous N calculation leaves 104 joint supports with 224 tuples after discarding three infeasible tuples. Its first tests remove 44, 62 and 94 tuples. The A calculation goes from 45,483 support triples with flags to 59 and then 113 tuples. The five groups there have sizes 5, 18, 28, 3 and 59. The rank audit checks a supplied table. Completeness also uses the covering argument in Section 3 and the enumeration from the two movement vectors.

All 42 applications of Lemma 2 use five simple contacts. The sign convention is ord(rho) = d and nu(rho) = −d. Before rescaling, rows 10 and 11 follow from rows 4 − 2 − 5 and 1 + 4 − 5. Their products give JT = ABKN + LOW and HT = INV − tABO. The ten normalization ratios, the nonzero quadratic coefficient and the unit ideal with residue parameter one are checked in scale115.py.

Theorem 1 requires transcendence degree one. Reflection removes the other two words and hence all 104 candidate pairs at fifteen moving roots. The single remaining movement vector has at most forty signed orders. Existence, finiteness and exclusion of that vector remain open.

## Boundary plane

For the choice of C given by homogenizing the coefficient of t² in E, and with n = 1, the minor in the row order (48) and the first nine columns of (47) is 9216 Y²(X − Y). The symbols X and Y appear as I0 and L0 in the calculation. At (2, 3) the value is −82,944. This polynomial formula concerns the indicated C. The sample establishes nonvanishing on an open set of general triples (X, Y, C).

The vanishing of the nineteen equations and the tangent identities are checked with X and Y free. At the sample the sextic in (51) takes the value −63 at both (1, 0) and (−2, 1). Coprimality gives the regular sequence of initial forms and the transverse length 12. The previous removal of three quadrics with total contribution 12 occurs at a different stage. Their generic points are distinct from that of the new plane. The resulting degree estimate is 3(3 × 1,800 − 12) = 16,164. The degree and fiber estimates retain the hypotheses and earlier results cited in Sections 7 and 8. The total of 72,738 requires finiteness of the normalized labelled real set.

## Computation and production

A preliminary draft calculation reversed the sign of a gap. Its results were discarded. The two enumerators use (16) and check the original differences on retained joint rays. The order of the W tests accounts for all three O exclusions in (40). The empty flat is omitted in the counts by proper positive rank. The empty flag is retained for N.

The review record documents revisions to its own checking programs, including a first derivative check that skipped the empty list. The revised checks reported success. The corrected elapsed time of the stopped initial enumeration trial is about twelve minutes. The original working records remain separate.

The release replay compares six logs and all tuples. Additional checks of the derivative relations and the determinant are included in the negative controls. The test run rejected all 17 altered copies and passed all five checks on restored inputs. The computation ceiling was 27,500,000,000 bytes, with a lower local process limit.

The first draft build attempt lacked the local pdfLaTeX format. The format and font maps were generated locally before the successful builds. Each clean release build ran pdfLaTeX twice. The two builds produced identical bytes. The archived English PDF is the retrieved copy of the standalone distribution. Its internal representation differs from that of the native TeX output. The extracted text and 100 dpi RGB pixels agree on all 26 pages. The per-page hashes appear in results/pdf_check.json.

## SHA-256

| Item | Digest |
|---|---|
| v3.114 release ZIP | 96a8268eabf2a76f2a6543ff4ef0c11d3cd945aab47f2728eff7a64ea21722a5 |
| Research draft 01 ZIP | 9ad03dfb98ebc96319a920a01eff7f281d01e3b3da79b9b057e9e2c3d3a36ba6 |
| Research draft 01 PDF | a8faf9a1b2f78b98f3e798f54ff7eac850d310d322256d6cf594a7e678bed028 |
| Record 130 | b23d1504a38a1bf287b66c0791ccafdd3ea09cee9446422ab4e3807467ae2295 |
| Release paper.tex | c577bd0b63277dded38ffebe5cf2fbcad70e36bcf7b6a41b6ccf64a7710a7fd6 |
| Release TeX PDF | e2838d859596f661f923f970ffc05d35452874c45d45481824413f74d7d874b0 |
| Release distributed PDF | dc0cfa96aec830435f2b2d51be348e71b0dd67ef08a51427461643a8e55bd81c |
