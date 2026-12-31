# GST v3.90 · Proof and computation checklist

20 December 2026 · DOI 10.5281/zenodo.25361330

The conclusion is a necessary condition for a degree-nine exception to the twice-degree bound. The two tests of the exceptional parameter in Section 4 share a reduction to the same pair of matrices. The checks below cover both that reduction and the two subsequent contradictions.

## Remainder tests and signs

1. On pages 3 and 6, recover q34, q35, q45 from the split factors alone. The forced degrees are 7, 9 and 7. The correct residuals are 2, 0 and 2. Confirm that the three quotients F0, X0, Y0 have degrees 3, 2 and 0. Check that no coprimality between residuals and split factors was assumed.
2. On page 7, factor F over the reals for h greater than one. For each possible cubic F0, form one evaluation row, three rows for the remainder of P modulo F0 and two rows for the remainder of L modulo X. Check (11), the nonzero leading coefficients and the exceptional root 6 + sqrt(57). Independently justify the degree bound for the interpolation check on page 9.
3. For the second matrix, delete row 1 and columns 3 and 4 in turn, including the cofactor signs. Check the signs of I2 and M0 without assigning a sign to a kernel generator. From the 132 original words count H and K inside the written interval with endpoints C and D, ignoring case. The counts (inside, total) are (0,0) in 88 orders, (0,2) in 32 and (2,2) in 12. Verify that these counts force the two end coefficients of Q/x to have the same sign.
4. On page 8, independently derive the square H. Verify the fourth power under rescaling of I and M, the first adjugate column at h = 5 modulo 7 and the two evaluations. Use the actual adjugate column, since an arbitrary change of scale could make it vanish upon reduction. Check the recurrence after normalizing at 2. The evaluation at 4 uses no division by L. The two exclusions on pages 7 and 8 share the reduction to the exceptional parameter.
5. On page 9, verify (13) by putting five shifts of the degree-seven polynomial first. Swapping the two row blocks should reverse the sign. Confirm that [x^7]P is nonzero on this kernel.
6. On page 20, check the separate coefficient estimates for A at least zero and the substitution with positive r and n for A negative. On page 23, check the signed crossings at simple and double poles and the winding number by integration.
7. Recompute the partition into 894 excluded and 2,930 retained words. Check that the 132 cases enter exactly once. Compare the two manuscripts with the Section 2 table and (11) through (13). Check the input files against GST v3.89 and reproduce the six tables in results from the supplied data.

## Proof and data checks

1. Reconcile data/candidates.txt and data/survivors.txt with the final result tables of GST v3.89. Check split orders, visible signs, the closure convention and cancellation in (4).
2. Rebuild the products in (5) for each of the three profiles. Check real scales, divisibility modulo a, b and c to full order, and coefficient comparisons in (6) and (7).
3. Recheck the polynomial quotients in (8), including both singleton factors and all six cross factors. Recompute the order-one obstruction in the 558-word case.
4. Verify the rescaling, (9) and (10), the leading coefficients, both matrices and their exceptional case, the raw minor deleting the fourth column, the kernel vector and the resultant of (13).
5. For the twenty orders, check the possible double real root, the double complex root, the logarithmic derivative equation and the circle bound.
6. For the four orders, check the cut, degrees at infinity, the minor rescalings, Cramer's rule, the singleton derivatives, the pair evaluations and the four signs of the quadratic.
7. For the eight orders of 110002222223011, check the sign of the third product, distinct roots of the residual quadratic, normalization of the linear factor and cancellations at double roots.
8. Reconstruct the complex-root calculation for this profile. Check the two signed resultants, the shifted positive factor, the intervals and continuity on both reciprocal branches.
9. In (14) and (15), check that unrecorded pairs of orders cost four degrees in one column. Account for extra multiplicities at a mark, conjugate pairs, unknown signs and empty sample lists.
10. Verify the quotient identities at each a_i, including double orders. For the eight orders without a 23, check interlacing, both tangencies, reflection and positivity for both signs of A.
11. For the 112 remaining orders verify reversal, label exchanges, the fourteen lists cut at I and all letter positions used in the proof. Derive the vanishing quadratic coefficient in (18) and the bounds (19).
12. Check (20) to (22), winding numbers at simple and double poles, the orientation of the cubics, the opposite signs of the two linear coefficients and the exclusion for positive m.
13. Independently derive (23) to (25) for negative m. The last summand in (24) is 2h[U(1+gamma)-p gamma]. The proof uses the positions of K and the discriminant of P to establish p < 2U. Check the resulting r > p and both sides of (26).
14. Check all 720 rectangles with exact arithmetic. Verify the row touching a = 0, the upper endpoint for H, the negative term involving y to power -3, and the maximum at (27,21) in (27).
15. Verify all 894 removals, including sixteen with all ten pair factors, and the remaining 17 profiles with 2,930 orders. Reconcile both manuscripts, the PDF, the tables, the logs, the archive manifest and the Zenodo metadata.

The checks establish reproducibility of the finite computations and the listed identities. The proof of necessity is in the paper. Whether any of the 17 profiles is realizable remains open.
