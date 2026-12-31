# GST v3.56 · Review 70 / Addendum 01

1. Check both floor and ceiling arguments, including integer x, and uniformity on 0 < x < B.
2. Verify that all fractions share one threshold and that the right endpoint is z_(N+1).
3. Check the choice epsilon = N^(-1/2), the log coefficients, the pole sign and the Gaussian denominator.
4. Check the degree 2M+2 cutoff, the integrated remainder after pole division and both tail bounds.
5. Recompute V_1 through V_4 and compare the ODE and the endpoint re-expansion. Check the uniform inverse error.
6. Extend the v3.55 normalized tail estimate through three x derivatives, including the coefficient ratio.
7. Verify the inverse derivatives, especially the exponentially small correction to X_N'(0) and the sign of H_N'''.
8. Audit the interior root bracket, the use of Rolle's theorem and the distinction between the fraction t and the argument x.
9. Recompute the full transition at selected points, preferably via the variational integral. Check the interior root without counting the endpoints.
10. Check the six pages, Japanese proof, metadata, manifest, CSVs and both PDF digests. No effective threshold or all-small-order classification is claimed.

11. F1. Check the signed decomposition in Section 5 against results/decomposition.csv, including the direction of S4-S2 at (16,0).
12. R1. Check the positivity statement before Section 1 of [1] and the use of (2), (4) and (5) of [1]. Theorems 1–3 and equations (1)–(7) retain their original statements.
