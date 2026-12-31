# GST v3.73 — Verification checklist

1. Check the input assumptions, normalized constants and exact dependence on [1,2].
2. Verify the scaling in (2), all antisymmetric signs and the cancellation at pivot 12.
3. Check the permitted third labels in (4), independence of choice and the converse in Lemma 1.
4. Verify the rank identity in Section 2 for nonzero global kernel, minimality, absence of zero components and invariance under chart changes.
5. Check the exact multiplier product in Theorem 2, including constant and repeated factors.
6. Verify the local nullity formula, the inversion of (5) and homogeneous roots at infinity.
7. Check Lemma 3 and the use of truncated orders to prove (6) for triple classes.
8. Verify both displayed cycles and the coefficients 1 and 2 in (7) for every allowed permutation.
9. Check both directions of the criterion, including the global nonzero condition, and compare rank73.py with the proof.
10. Check metadata, both proofs, the coverage of the tests and relevant prior work. No claim of minimality or existence is made.
