# GST v3.52 · Preprint

## Changes after review 66

- R1. Compare the stored numerical profile by relative tolerance in normal mode. Retain exact comparison for the rational coefficients.
- R2. Replace the three quadrature estimates with one high-precision estimate checked at two orders. Recompute the scaled remainder before rounding. At s = 64 it is approximately 25.0037696867. The displayed table in Section 6 is unchanged.
- R3. Give the numerator and denominator bounds for the admissible height in Section 1.

The four theorem statements are unchanged. The checks are part of manuscript preparation. They establish neither independent peer review nor novelty.

## Verification checklist

1. Compare the definition and grid limit with GST v3.51, including T=s²/2 and the two reflection factors.
2. Check the entropy identity, domain of p, quadratic minimum, admissible height and distinction at T=0.
3. Check V, its derivatives, the 2/e bound, uniqueness, the bisection interval and motion on both halves.
4. Audit uniform analytic continuation near each finite T, termwise integration and strict convexity in T. Check the I_j recurrence and both small-scale coefficients.
5. Check the single sign change, positive-part integral, inverse branch, saturation above 1/4 and uniform expansion near zero. Audit the exponential tail after changing variables.
6. Check a_1, a_2, the zeta integrals and all scaling factors. Audit the polynomial congruence modulo (1+r)^2 and the general multiplier. Recompute the order-three offset and the twelve rows.
7. Check the derivatives for the midpoint rule at T=1/2, including Q_pp, Q_xp, the envelope second derivative and the error from a trial point.
8. Recompute the 2048 rational certificates, entropy series tails, floor sum and final strict inequalities. Confirm that the floating-point proposal is never trusted without rational tests.
9. Compare the table, figure, code, CSVs and scope. Distinguish convexity in s² from convexity in s, and asymptotics of the limit from estimates on finite grids.
10. Run both the read-only and regeneration commands in separate extractions. Compare the English and Japanese proofs, PDF, metadata, DOI, sole reference and hashes. Record any limitations separately.
