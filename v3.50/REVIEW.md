# GST v3.50 · Review 64 checklist

1. Check the exact path weights, step indices for E and square product against [1].
2. Check the trapezoidal remainder and both endpoint sums uniformly over all paths.
3. Verify the product split, the bounds with a=j-t including a=0, and equation (1).
4. Audit the small-gap construction, rounding at the center, clipping, reflections, merging and bounds for d=1 through O(n^(3/4)).
5. Check K, eta, discarded measure and control of (j-t)/d. The comparison must be relative to d/n.
6. Check the factor 24, p_c, z, density and the integral for kappa.
7. Verify interface margins, the order of limits and absolute constants in the two end estimates.
8. Check the maximum-weight split after removal of N. Verify the sharper equivalent even below the transition.
9. Check the subsequence arguments and Corollary 3 at r=0, r=1 and exact squares against [2].
10. Recompute the CSVs and integer checks. Compare the tables, PDF, Japanese proof, build records, hashes, DOI, metadata and direct references. Assess finite-size limitations separately.

## Changes after review

R1. Section 2 starts the narrow-strip construction at n ≥ 4, so L ≥ 1.
R2. The Japanese proof specifies m ≤ 2n for the horizontal sum and 0 < d = o(n) for the uniform estimate. Section 2 states the same near-square assumption in both languages.

The theorem statements, numerical results and references are unchanged.
