# Review 73 · GST v3.59 · Final preprint

DOI 10.5281/zenodo.25258665 · Koji Okino · SD Lab LLC · 17 December 2026

Please distinguish a reproduction of the supplied calculations from an alternative derivation. Record any inconclusive results, changes to the tools or additional assumptions.

1. **Normalization and scope.** Check the coefficient scale x = s²/8, the sign of D = F − S, nonnegative finite weights and exclusion of the zero vector. Verify that the final positive entry must be appended before counting sign changes and that the classification is over weight patterns.
2. **Slope comparison.** Derive (2) and the partial-sum identity. Check the convention at an exact full term and at n = 0. In differentiating, keep the comparison weights fixed. Verify the use of [2, Theorem 1].
3. **Weighted sum condition.** Check the bound z_n > n−1 in [3], the inequality for x^(k−1)/k! for every k and the strict contradiction when Q(1) = c₁. Check both best constants using Section 4.
4. **Global upper bound.** Recheck the convergent-series sign argument with missing powers, the junction at y = 1, the tail y ≥ 2, multiplicity under the Laplace transform, endpoint signs and parity.
5. **Prescribed roots.** Check the global bound 7 y^(l+1), differentiated scaling in (4), the alternating subsequence, invertibility of the confluent interpolation matrix and the signs forced by the limiting polynomial. Include r = 0, repeated nodes represented by multiplicities and the all-one vector.
6. **Restoring omitted signs.** Check that the first nonzero deficit stays separated from zero for fixed epsilon, the uniform exclusions near zero and infinity, the compact part and the preservation of exact multiplicities when the selected coefficients are solved again.
7. **Block threshold.** Check every endpoint case of Theorem 4 and persistence of the isolated quadratic maximum after perturbing later terms. Verify the no-root case, the double root for odd V, the range of distinct counts and the maximum in an arbitrarily slightly enlarged cube.
8. **Five matches.** Verify the coefficient ratio bound, (5), (6), the scale change, the signs at z₃ and z₅ and the five disjoint brackets. Recheck the nine rows of example.csv with both precisions. If possible use a different implementation of the integral or coefficient formulas. Avoid binary64 rounding of the weights.
9. **Peak asymptotics.** Check uniqueness for every G_n including n = 0, ordering of the maxima, use of [3, Lemma 1], the initial value at p, the uniform first derivative in (7), and the constants α²/3 and 2/3. Recheck the rational bracket for α.
10. **Borel sign changes.** Verify the lower bound at every odd m ≥ 3, the number of even indices, the tail beyond 2m, the divergent left derivative and the choice of arbitrarily small first weights. The claim is at least three changes.
11. **Files and reproducibility.** Reproduce the checks from README.md. Compare the two PDF copies, all manifest entries, the eight page digests, embedded fonts, three direct references and the fixed registration fields. Confirm that the numerical refinements are separated from the proof of the five-root count.
