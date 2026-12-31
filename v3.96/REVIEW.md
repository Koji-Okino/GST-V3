# GST v3.96 · Proof and computation checklist

20 December 2026 · DOI 10.5281/zenodo.25416740

## Scope

Both theorems use GST v3.95, Theorems 1 and 2. In addition, the reconstruction uses (40)–(46) of that paper. The complete list of 114 input orders is needed for the sign argument in Section 1. The reconstruction and the five certificate sums are separate arguments. Neither decides whether an admissible tuple exists.

## Reproducing the two cancellation checks

The residual equations and the derivative inequalities remove different factors. The table counts terms, so a root may occur more than once.

| Input row | Residual equations (26) | Arc contains a mark of D | Derivative terms (33) | Mark belongs to a quadratic | Four-point assignments |
|---:|---:|---:|---:|---:|---:|
| 4 | 10 | 0 | 1 | 0 | 3,030 |
| 6 | 21 | 6 | 3 | 0 | 8,879 |
| 17 | 14 | 6 | 0 | 0 | 4,203 |
| 21 | 17 | 10 | 6 | 4 | 3,754 |
| 28 | 33 | 4 | 11 | 8 | 3,261 |
| **Total** | **95** | **26** | **21** | **12** | **23,127** |

For each residual equation, intersect the three sets of invisible split classes to obtain the factors of D. Count the equation once if any mark of one of those classes lies inside the open arc of the evaluation root. The 26 occurrences indicate where the arc alone permits coincidence with a mark of D. They do not assert that a coincidence occurs. Cancel D before evaluating, even if its factors have no marks.

For each derivative term, count the occurrences of its mark letter ignoring case. Two occurrences identify a quadratic with two simple real roots. The first verifier divides by the full split factor. The second drops the linear factor vanishing at the mark. In the 12 quadratic cases the other linear factor contributes the same nonzero multiplier to all three terms. Its logarithm cancels in each difference of (33).

In the example of (37), identify the equality by the contrast indices 0, 13, 14 and the evaluation index 20. The multiplier −14 alone does not identify it. The full row is checked in code/catalogue.py.

## Detailed checklist

### Reconstruction

1. Compare the two input files with the final v3.95 distribution. Recover the residual degrees 2202022000 from profile 110002122212122 and verify the 114 words, 31 classes and reversal convention.
2. Derive (2)–(4) using the cited classification and the full local multiplicities. Check the common scaling at M. Confirm the sign of each of F, H, J, N, O at all four test points for all 114 input words. Keep possible negative signs of I and L.
3. Recompute the coefficient of degree five in (6). Derive (7)–(9) independently from the signs of W(a), Z(b) and b−1. Verify that a zero sign and a zero radicand are impossible for a realization.
4. Derive (10) modulo the whole of each quadratic. Prove (11) by eliminating W and Z in the homogeneous kernel equations. Check that coprimality forces an invertible system even at double roots.
5. Prove that the two cubics in (12) are coprime and give a bijective linear map between two spaces of dimension six. Check the common leading coefficient, its possible vanishing and the monic interpolation in (13).
6. Check necessity and sufficiency of all six tests in (14). Recompute (15)–(17) and the endpoint equations. Verify all twelve splits including M, pairwise distinctness of the five forms, absence of a common zero, the lower bound 19 and the use of the v3.95 upper bound.
7. Reproduce (18)–(22) by direct polynomial division. Check the branch, both endpoint inequalities, all matrix entries, determinant 2880 and the nonzero remainder. This excludes only one tuple. Independently compare the rational and real quadratic field controls in the program.

### Residual roots and exact certificates

8. Recompute the forced arcs in (23)–(24), including the half-turn and unmarked double roots. Verify saturation, root numbering and the distinction between input rows and point indices.
9. In (25)–(26) divide by the common split factors before evaluation. Verify nonvanishing of both remaining terms even when the evaluation root is a zero of the removed product. Test empty triple intersections allowing ties at invisible marks.
10. Rederive the 17 strict comparisons (27)–(28) from both directions. Check every intervening gap, equality of the roots, possible repeated roots and wraparound.
11. Check the common lifts and scalar conventions in (29)–(30), the constants in (31)–(33), and the sign and multiplicity hypotheses on all 21 derivative terms.
12. Rebuild (34)–(37) for row 4. Check r8 < r14, the order 0,1,8,14 with weight 44 and the evaluation at r20 with weight −14 after cancelling FJ. Verify each contribution within its full weighted sum.
13. Recompute the five certificates in (38). Balance all 323 mark and 95 residual equations, the 590 quadruple and 21 derivative inequalities, including the constant terms. Check 562 strict and 49 weak inequalities and the 23,127 configurations tested by the second method.

### Catalogue and distribution

14. Verify the five orbits (39), their disjoint coverage of 18 rows, both chart histograms (40), the 26 representatives (41) and the partition of all 114 rows. Recreate all seven output files. Test the original records and the 1,046 specified changes, and rerun the optional search separately.
15. Compare all 41 English and Japanese displays, PDF numbering, bookmarks, URLs, fonts, title and registration fields. Check the manifest, the two clean builds, the page hashes and the byte identity of the separate and enclosed distribution PDFs.

## Five priorities for independent derivation

- The single branch in (9) across all six chart orders.
- The kernel argument for the four equations, followed by the two cubics and interpolation.
- The full converse in (14)–(17) including multiplicities and infinity.
- Residual evaluation and strict ordering in the presence of possible coincidences.
- Exact cancellation and strictness in all five records and coverage of the excluded orbits.

The finite checks reproduce the listed calculations. Completeness of the input classification is inherited from GST v3.95. The remaining orders are candidates, and the bound v ≤ 18 in degree nine remains open.
