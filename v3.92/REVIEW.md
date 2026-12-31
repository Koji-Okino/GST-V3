# GST v3.92 · Proof and computation checklist

20 December 2026 · DOI 10.5281/zenodo.25384283

The reference input is the GST v3.91 distribution, DOI 10.5281/zenodo.25384244. Theorem 1 uses Sections 1–3 and that input. The remaining sections give additional exclusions.

## Four derivations to check independently

1. Starting with a split root of order k, derive (8)–(9) including the exponent of the sign, the full pole cancellation at hidden classes and the treatment of infinity.
2. Substitute every vector in (12). Obtain the three relations in (13) and the strict chain (14)–(15) directly. Check that the two occurrences of the same quadric at O have different anchors.
3. Starting from the profile alone, derive (21)–(28). Track the sign of each term in the difference relations, normalization at K and N and the inequalities comparing M at f and g.
4. Reconstruct (29)–(31) without relying on the supplied phase routine. Explain why the necessary order survives passage back from small displacements, and why the common value at x implies an actual split root.

## Fifteen checks

1. Compare the input files with the two archived output tables of v3.91. Check the degree restriction, label order, signs, residual degrees and all 1,366 rows.
2. Check (1)–(6) and recover the four starting graphs from profiles. Determine which labels have singleton degree zero and which edge sets are equivalent under admissible permutations.
3. Verify the local congruence for Y when the small class contains label 5. Include repeated complex roots, even real roots and a cubic factor represented by a single odd mark.
4. Check the parity of the original indices after omitting marks, positivity of (7) and strictness of both inequalities in (10).
5. Normalize the four words of (6) to (11), including reversal about the starting A. Test all hidden vectors and all eight gradients in (12).
6. Check the signs in the linear combination for the last row of (13) and record the specific four indices used at every strict comparison.
7. Verify the closing signs and the derivative rule (16), especially when an eligible arc crosses the initial cut. Explain why saturation leaves no root in an unforced arc.
8. Recompute the line 184 example from its signed word. Check (17)–(18), the signs at marks 5 and 8 and every coefficient after expanding (20).
9. Expand all 36 sums independently, including every multiplier, orientation and strictness condition. Check the claimed counts of 504 Q, 96 D and 66 C terms.
10. Reconstruct the profile stabilizers and signed half-turn transformations. Verify the 21 linear and 15 quadratic representatives cover exactly 84 and 54 input lines. Check disjointness against the other three methods.
11. Check the degrees, coprimality and nonvanishing arguments leading to (23). Verify divisibility by KN in (24), the signs at both endpoints, and nonzero constants in (25)–(27).
12. Check all 322 positive arcs, then the two patterns with counts four and two and the six additional images under (2 3)(4 5). Check the argument when H has an even positive root.
13. For the two reversed words of Section 7, verify the two residual windows per edge, 14 placements per row, eight distinct lists, their branch counts and all passing gap pairs.
14. Allow coincident residual roots and coincidence with an invisible mark. Verify both strict orders involving x, the two weak signs, nonvanishing of R15 there and the final exclusion using the degree and position of class 34.
15. Reproduce (32), Theorem 1, the ten remaining profiles and all six result files. Compare the English and Japanese sources, PDF, metadata, fault tests, build logs and manifest. State which checks were actually performed.

## A sign check across the initial cut

Consider input line 5, `ABillMfOg`, and the edge 35. Its residual degree is zero. The sign at the final g (position 8) is negative. The cut precedes A, and both A and B are invisible to 35. Returning to the original affine chart gives one extra sign reversal in addition to those at A and B. The outgoing sign at B (position 1) is therefore positive. The next mark i is visible and has positive sign, which checks the result from the other end.

The quadric c² − bc has gradient −ℓ₃₅ at B. Since the original index is 1 and B is upper case, (16) gives a positive sign. For all 96 occurrences of D, use the preceding and following visible marks separately. In 34 cases the cut precedes the anchor on the arc, in 16 it follows the anchor and in 46 it is outside the arc. Omitting the extra reversal in the first group would leave only 62 positive terms. The regression script checks these counts and the two directions of propagation.

## Scope of the conclusion

A surviving order has passed only the stated exclusions. In particular the two words of profile 111001112212222 remain, and the threshold question in degree nine is open. No conclusion about novelty, publication status or peer review follows from the checks.
