# GST v3.95 · Proof and computation checklist

20 December 2026 · DOI 10.5281/zenodo.25384356

## Dependence of the two theorems

Theorem 1 uses the classification of GST v3.94 and the direct argument in Section 2. Theorem 2 also uses the two sets of certificates and the disjoint coverage calculation. Section 6 gives necessary conditions for the surviving profile. It removes no orders.

| Step | Classes removed | Orders removed | Orders left |
|---|---:|---:|---:|
| Input from GST v3.94 | 0 | 0 | 170 |
| Section 2 | 2 | 8 | 162 |
| Sections 3 and 4 | 9 | 36 | 126 |
| Section 5 | 3 | 12 | 114 |

## Reconstructing the intervals in (33)

The input row number is 19. The mark indices in the word start at 0.

| Index | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Mark | A | G | k | b | l | o | F | F | o | l | M |

For V7 the visible endpoints G and b have signs − and −. The intervening k is invisible. For V8 the visible endpoints b and F have signs − and +. Both intervening marks l and o are invisible. In each case (15) forces one residual root, exhausting the residual degree.

| Contrast | Residual root | Open arc | Sign just after mark 8 |
|---|---|---|---|
| V0 | None | — | + |
| V3 | None | — | − |
| V7 | 15 | (1,3) | − |
| V8 | 16 | (3,6) | − |

The derivative calculation uses the second O at index 8. For V8 the next visible mark is G on the next half-turn. Its positive sign changes three times on the way back, at A, M and the mark at index 9.

The document checker compares the displayed rows in (33) and (36) with the reconstructed data. For (37) it checks the relevant vectors, visible signs and possible zero factors. The proof on page 12 explains why division by I and FI preserves strictness even at a mark of I.

## Priority questions

1. Can the direct contradiction in (9)–(14) be derived for both representatives of (5) without using any new certificate? Check in particular the normalization at H, the sign of J at G and the two factors of t in the third equality of (10).
2. Do the weak comparisons remain valid if residual roots coincide with invisible marks or each other? Recover (19) directly from the eight rows of (17), including the sign of the factor through the outer interval.
3. Do the extra quadratic samples and the signs of the correction columns in (21)–(27) imply a contradiction for all nine records? Check that every strict contribution is warranted.
4. Can the three derivative inequalities at row 19 and both strict comparisons at row 44 be derived independently? The plus case of (38) must include the tie at A. Recheck both branches with that tie allowed.
5. Can (44), (46) and (48) be recovered at the two ends of the path? The last pair of inequalities applies to 80 of the surviving orders. No exclusion depends on it.

## Detailed checklist

1. Compare data/candidates.txt and data/survivors.txt with the final GST v3.94 output tables. Verify the two residual strings, 170 distinct words and the 2 + 43 signed orbits. Count input rows from 1 and mark indices from 0.
2. Check the use of the full gcd multiplicity in (3) over the complex projective line. Check subtraction of a common form after relabelling and the sign reversal on traversing a half-turn.
3. Recover the two groups of four words in (5). Put G, H and L at 0, infinity and −1. In the second group both N marks precede L. Check positivity at 0 and −1 for each unmarked monic quadratic, including double real roots.
4. Derive the five degree-nine products of (7) and the monic residual P of (8). Check the divisors I and tI of the two differences before cancelling their outside factors.
5. Recover the linear part of λR at zero and the identities at L. Check that P(0) forces ρ > 0 and that the second evaluation would force 1 + ρ ≤ 1/4. This is the only new exclusion needed for Theorem 1.
6. Check (15) with the closing sign negated. Test both affine tails when the pole is invisible. In (16) justify choosing a generic intervening point for the reverse strict order. Recover all 49 weak comparisons, allowing ties.
7. For row 9, AFFmBKg, the pole is the final g. Recompute the signs in (18) for 0 < t < t4. Check the ten positive differences and one nonnegative difference in (19). Count this class only once.
8. Check the sharing of both unmarked roots across contrasts in (20)–(22). Confirm the 99 visible, 28 ordinary invisible and 13 crossing cases. In (24) allow the coefficient of degree eight to vanish.
9. Derive (25) by division. For (26) verify the sign separately at each finite visible sample. Check the 19 samples, three nonzero weights and six squares. No global sign of the residual quadratic is assumed.
10. Expand (27) without floating point. The 1,161 products split as 1,018 + 129 + 14 by strictness. Six records retain a nonzero correction. The nine classes in (28) cover 36 words. The weight order is specified in README.md.
11. Derive (29)–(32) for arbitrary nonzero lifts. Account for the common quadratic evaluations and for log base two of the absolute visible coefficient. A determinant appearing with nonzero weight must use two distinct projective points.
12. At input row 19, AGkbloFFolM, derive (33)–(35) for the second O. Recompute the derivative with a common unit-determinant tangent. Reconstruct the sign of V8 using the next half-turn. Test the two strict comparisons and the weak product bound.
13. At input row 44, AGNffNkbMii, check the indices in (36) and the two comparisons in (37). Divide by I or FI before evaluating, to include coincidences at I. Confirm strictness at a possible even root of H or L. Test both cases of (38) and the absence of any simultaneous use of mark 0 and root 14 in a plus-case quadruple.
14. Reconstruct all four sums of (39), including the unbranched row 50, AGNNookbllM. Count 217 nonzero equality weights and 474 inequalities, of which 445 are strict. The four cases cover three classes, hence 12 orders. Verify the split products and leading terms of (40)–(43), the degree drop in (44), both endpoint evaluations and the 108 input orders for (48).
15. Rebuild the seven tables. Verify 8 + 36 + 12 = 56 exclusions, empty overlap and the full complement of 114 orders in 26 four-element and five two-element classes. Compare all 31 rows in (50), the two sources, the 16-page PDF, registration fields, checksums and negative controls. The deposited DOI status, novelty and realizability are separate questions.

## Rows of the determinant records

| Representative | Input rows | Branches |
|---|---|---|
| 19 | 19, 26, 82, 159 | One |
| 44 | 44, 54, 75, 153 | Minus and plus |
| 50 | 50, 52, 79, 155 | One |

The complete mapping, including the other methods, is in results/orbits.tsv. For a review that is independent of the supplied checkers, derive the conditions from the manuscript and reconstruct the weighted identities from the two JSONL files. The recorded calculations do not establish the completeness of the input classification.
