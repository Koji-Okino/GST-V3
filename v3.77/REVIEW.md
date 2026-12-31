# GST v3.77 — Preprint

## Comparison with review record 91

Theorem 1, the bounds, Proposition 6 and the numbered equations (1)–(22) retain their mathematical content. Both manuscripts now state the weight hypothesis in Lemma 4. The proof explicitly concludes that there are no isolated vertices before using that fact in (16).

- R1. For the case ℓ = 2 the lemma assumes every αᵢ ≥ 2. This follows from positivity and the parity argument. It gives A ≥ 10, so 2h ≥ 6A/5 ≥ A + 2. The case ℓ = 0 still permits zero weights.
- R2. An isolated vertex rules out any vertex of valency at least two. A graph of disjoint edges cannot supply the required degree sum under (15). These two steps exclude all isolated vertices.

To check the need for the qualification in R1, take weights (0,2,2,0,2), A = 6, h = 4 and omitted edges 12, 23, 25, 34, 35. Their degrees are 4, 2, 2, 4, 2. Removing the contribution of edge 23 gives n = (4,8,8,4,4) and p = (4,6,6,4,4). These numbers satisfy (15) with ℓ = 2. This is a check on the inequalities alone. It makes no assertion about the existence of the forms.

The text also spells out the sum 6A − N ≤ deg G, separates gcd(D′,L′) = 1 from the preservation of multiplicities via gcd(D′,F) = 1, and displays the exceptional square in Lemma 5. The algorithms and four mathematical verification programs are unchanged. The build script uses the release filename. See results/pdf_check.json for the two build digests and the separate digest of the distributed PDF.

## Ten checks for the release

1. Check the degree conventions, zero weights and constant factors in (1)–(4), and the exact dependencies on v3.74–v3.76. Verify the rank-one implication and uniqueness.
2. Check parity in (5), including the use of real coefficients and the sign of each matching product. Verify (6) and the alternatives (7).
3. Check the row-dependent denominator in (8), orders at infinity and repeated roots in (9), the sign of the cofactor identity (10), and the passage to the plane.
4. Verify the equivalence using deg G = A−2, the lower bound 5A+2 on distinct projective roots and the missing order at infinity in (22).
5. Check (11)–(14), especially the degree of the contraction, simultaneous regularity of the second factor, its determinant, and the removal of F=gcd(D,L).
6. Verify the assignment at each retained root and the order of arguments in (15). The lower bound on h precedes the proof that every y_i is nonzero. Check the assumptions for deficit two.
7. Check all graph exclusions in (16), the path weights (17), both residual degree lists, and the five proportionalities in (18). Verify the cone calculation for both degree cases.
8. Verify the four-fiber argument including roots at infinity, the exceptional square in (19), signs in the plane cancellation (20), the strict degree comparison (21) and the final contradiction.
9. Verify both implications of each numerical criterion in Proposition 6, the examples with totals 48, 46 and 56, and the separate status of the six-congruence question for sextics.
10. Compare the English and Japanese manuscripts, metadata, programs, logs and PDF evidence. Check that local examples and degree patterns are not presented as global realizations. Assess related literature as appropriate. No priority or optimality claim is made.
