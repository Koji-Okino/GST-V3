# GST v3.53 · Preprint · Review 67

1. Compare the inverse equation and moment formula with GST v3.52. Check the Jacobian and the factor 4 times 2^k.
2. Verify the selected quadratic root, derivative in v, coefficient extraction and Catalan normalization, especially k=1.
3. Audit the fixed-M bound using absolute moments of the polynomial terms and the alternating remainder. Check both endpoints of the log-convex majorant.
4. Derive the finite polynomial for each H_m, its constant term and the leading odd power. Check the improvement from M+1 to M without uniformity in m.
5. Check the two leading modes, sign of the correction, half-integer gamma factor and zero convergence radius.
6. Audit all numeric constants from k=26, monotonicity from k=26 and strict log-convexity from k=27.
7. Recompute the finite rational comparisons through 27, including the overlap, the directions of the endpoint inequalities and the 12 previous coefficient rows.
8. Audit the Borel convention, disk of holomorphy of the remainder, continuation along paths and noncancellation on each sheet. No infinite mode sum is asserted.
9. Verify the ratio correction, ties, examples at s=2 and 8 and the Stirling prefactor. Separate the least term from the unknown true remainder.
10. Check the English and Japanese proofs, metadata, sole reference, archive, page comparison and both reproduction procedures. Record any limitations and distinguish manuscript checks from independent review.

## Review 67 follow-up

R1. Section 4 of PROOF_ja.md now explicitly invokes the sharper estimate at the end of Section 3. At M = 2 this gives O(3^(-k)). The initial bound alone gives O(k^2 3^(-k)). The English proof and theorem statements are unchanged.
