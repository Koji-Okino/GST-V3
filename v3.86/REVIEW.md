# GST v3.86 · Preprint · Revision notes and proof checks

## Changes for this release

The two theorem statements, the 28 numbered displays, the six tables, the
enumeration rules and the deposit fields are unchanged. The abstract now
summarizes both degrees. The reference follows the author order used in
the deposit record.

- Section 3 explains why an even-order real root can be omitted from the sign record. Any excess vanishing there is still accounted for by the residual degree. The Japanese example refers to the first row of the last table in Section 7.
- Section 6 identifies the five factors for the representative difference T13 and explains why (22) has exact order 2r before the replacement in (23).
- Sections 7–9 give the two projections with their counts, the total number excluded in degree seven and the two possible triples (d,e,k) in degree eight.
- Item 3 below counts the nine rows of the Section 2 table, three for degree seven and six for degree eight. The document check verifies this split. The table entries are unchanged.

## A second count of the profiles

The last check in code/audit86.py enumerates residual degrees on the
ten diagonals. It uses no partial assignments of pair weights. For fixed
singletons write q_ij for the residual degree of T_ij. Each singleton
contributes to six forced products and each pair to four, so

    sum q_ij = 10n − 6d − 4e.

Set a_ij = n − d + d_i + d_j − q_ij. By (9), a_ij is the sum of m_ij
and the three weights disjoint from ij. Summing a_kl over the three
pairs kl disjoint from ij counts m_ij three times and every other
weight once. Consequently

    2m_ij = sum of a_kl over kl disjoint from ij, minus e.

Enumerate every nonnegative vector q of the specified sum. Retain the
integral nonnegative reconstructions and check their diagonal equations.
Apply the other 35 planes, then take the least representative under the
permutations preserving the singleton weights. This recovers the nine
census rows and all 40 representatives, including those with no words.

## Scope

The checklist below records the logical and computational questions.
The comparisons establish reproducibility of the finite tests. Their use
as necessary conditions relies on the arguments in the paper. No
realizability claim is made for the six profiles in degree eight.

## Logical inputs and the finite search

1. Check the two-class criterion, the least order of a within-class difference and the use of complex projective roots in (1)–(4). Check invariance under changing the label that is translated to zero.
2. Locate precisely the implication (5) in GST v3.85, equations (6)–(19). Check the hypotheses g > 0, 0 < d < n, e > 0 and the exclusion of planar images. Recover g = 1 and the five possible pairs (d,e) across the two degrees.
3. Recalculate the 45 plane supports in (7)–(9). Reproduce all nine census rows and the 15 and 25 orbits, preferably by an enumeration that does not use the four-incidence pruning rule.
4. Check that omitting real roots of even order and listing each real root of odd order once in (10) cannot lose a realizable tuple. Keep every multiplicity in the residual degree. Check the normalization to a positive start at the unique root of D1 and the freedom to choose the lift.
5. Derive (11)–(12) on the full circle, including the return factor for odd degree, invisible positions before the first observation, at most one visible position and extra vanishing at a forced zero. Verify the example with T45 on page 4.
6. Inspect the two recursions and their pruning conditions. Compare all 40 rows with an independent count. The reported counts fix the first singleton and its sign. Reversal and the remaining symmetries of a profile are retained.

## Algebraic restrictions

7. Check the stationary values and the quadratic term (13)–(15), then prove strict positivity of C in (16) at every real split, including higher orders and infinity.
8. Recompute the indicator values and first derivatives of (17). Verify (18) and the passage to all six crossing differences.
9. Check (19)–(21) at complex roots of the pair factor as well as at singletons. In the case k = 0, m = 1, rule out a zero linear factor or a common zero of the two linear factors.
10. For k = 1 and two singletons, check both m = 0 and m = 1. In (22) determine the sign of the constant. In (23) check the Taylor remainder at a real root of any order and the exclusion of all residual real zeros.
11. Recover the five rows in Section 7 and the decomposition 224 = 196 + 20 + 8. Verify that each of the twenty words incurs four charges across the six specified planes and that the last eight pass those planes.
12. Recompute all six saturated differences, the common factor in (24)–(25) and the three square coefficients in (26)–(27) up to scale. Check coprimality, the location of the lone sign and forced alternation. Project the final eight words directly onto indices 7, 15 and 8, 14.
13. Recover the eighteen degree-eight profiles with words after (12) and the decomposition (28). Confirm the six rows and 2,442 remaining words. Distinguish necessary conditions from realizability. No general improvement of 135/58 is claimed.
14. Compare the two texts, six tables, 28 numbered displays, program outputs, manifest, build logs, PDF renderings, metadata and the single direct reference. The DOI for this preprint is 10.5281/zenodo.25330052.
