# GST v3.74 — Verification checklist

1. Check normalization, constant-test dependencies and the equivalence used from v3.73. Check the paragraph before Lemma 1 of [2] for the choice of k and Lemma 1 itself for projection. Verify signs and powers in (2)–(4).
2. Check the Lagrange multiplier argument on the centered unit sphere, all multiplicity patterns and the strict inequality at distinct real values.
3. Verify the value and ambient gradient of the quartic at each split vector. Check the class means and cancellation of the linear term on the centered hyperplane.
4. Check the division by H, the reduced moduli, multiplicities at infinity and the implication from the stronger divisor to (5).
5. Verify that every nonzero solution in T_2 has no identically zero entry. Check how (6) rules out each type of overlap and hence gives a completion.
6. Verify that mu below two is impossible, that ranks below five are excluded and that all forty ranks in (7) are forced, conditional on global solvability.
7. Check (8) and the unequal-degree theorem, including constant moduli, a negative target degree, the row gcd and the exterior product proof of uniqueness.
8. Check the singleton coefficient 8 in (9), the projective evaluation and the common real quadratic field in the nonsquare case.
9. Verify the four-modulus equality example, the row and column order for the integer determinant and its value. Confirm that the example is used only for Lemma 2.
10. Compare rank74.py with the decision rule. Rerun the exact checks, compare both proofs and deposit fields, and trace each PDF digest through the two build logs and the comparison record. The synthetic tests do not establish realizability. No priority claim is made.
