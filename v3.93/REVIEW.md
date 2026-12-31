# GST v3.93 · Proof and computation checklist

20 December 2026 · DOI 10.5281/zenodo.25384311

The graph theorem uses the three profiles in (5) from GST v3.92 and the arguments in Sections 1–5. The proof for the two orders with triangle 124 is given in full in Section 3. The proof for triangle 123 uses the branch count from GST v3.91. Sections 6 and 7 reduce the number of orders further.

## Four derivations to check independently

1. **Root sums, (6)–(12).** Start with congruences at an arbitrary root of the gcd. Choose a marked pole, track the leading coefficient in that chart and derive the two finite endpoint bounds. Reconstruct all seven rows of (10) from the signed word without reading the certificate. Verify that the inequality for E is strict and that its gap expansion has the opposite sign.
2. **The shared quadratic, (13)–(22).** For the three quartets with 4 and 5, choose the six residual square roots once. Establish that the relative signs at the two targets in each quartet are coordinate independent. Bound the count for each branch after separating coincident endpoints, transport the multiplicities and compute the three boundary phases. Check the cyclic product with the ratio for 31 inverted from that for 13.
3. **Five zeros, (23)–(24).** Reconstruct the sign and order of contact at the extra real root. Check the cubic residual on 14 when only one interval is forced. Include coincidence with either target, even split roots and a positive arc crossing infinity. Derive the parity condition on the full positive arc.
4. **Path tangencies, (25)–(35).** From GST v3.92, (21)–(28), first normalize the affine coordinate and then the factors. Derive (27) including the minus sign and the same constants in both terms of D. Obtain (28) from regularity, compute the derivatives separately and eliminate the unknown slope. Check all three sign arguments without dividing by a quantity that could vanish.

## Detailed checks

1. Compare `data/candidates.txt` and `data/survivors.txt` byte for byte with the v3.92 distribution. Recompute the ten residual profiles, the three graphs for singleton degree three and the single orbit of size two under signed reversal in rows 987–988.
2. Check the full multiplicity in (4) and (6), including even real roots and conjugate roots. Verify nonvanishing when a pole is visible. At a cubic with one mark, account for all remaining multiplicity.
3. Check the closing sign, forced intervals, the use of one-sided bounds at infinity and degree-zero equalities. Do not assume residual roots are distinct from invisible marks.
4. Verify (9)–(12). In chart order the gap coefficients of E should be 2, 0, 0, 2, 4, 4, 3, 4, 0. All coefficient variables and all unmarked sums should disappear.
5. Re-expand the 66 integer witnesses in `data/vieta.jsonl`. Check positive multipliers, strictness, 290 gap terms, 634 contrast terms, cancellation, orbit equality and disjoint coverage of 256 rows. Numerical search success is never needed to prove an exclusion.
6. Derive the signed cancellation in (13) and check the factors in (17). Confirm that all four crossed edges see each target and that all required square roots exist in the upper half-plane.
7. Verify (14)–(15) against GST v3.91. Include endpoint indentations, possible coincident endpoints, target positions on the positive arc and conjugate pairs in the displaced disks. No exact split identity is assumed for the displaced system.
8. Rebuild the orbits and (20)–(21). Count the 8, 7 and 1 distinct event strings in the three groups. Track the signs of both components during even contacts. The branch bound is at most five, whereas a common sign at the two targets would cost at least six.
9. Check (22) using a single chart for the boundary phases. Include all 16 words and all 1,000 gap triples. A change of a single choice of square root must cancel from the product.
10. Check the assignment of the extra zero to the same branch in Section 6, including a root coincident with a T mark and endpoints on either side of an invisible mark. The limits at the two endpoints of the cut must be positive.
11. Recover 60 rows using the residual on 23 and 12 more using 14. Compare all 690 event lists by row and their 51 distinct strings. Check the example on line 173. Each selected family must be nonempty and every admissible list must pass.
12. Derive (25)–(28). Check simplicity at 1 and g, nonzero factors in the local divisions, the signs of H, I and M, and the dependence on the arc parity.
13. Recompute (29)–(34) independently of the grid checks. In Case 3 test both endpoints of the affine expression on the interval from −1 to 0. Verify the strict signs even for unmarked double roots.
14. Read the 222 path orders in both labellings. Verify the four parity exceptions, the 20, 36 and 16 disjoint exclusions and the 16 overlaps with V. Confirm the count of 134 on the path.
15. Check all eight output tables, especially the overlaps 4, 58 and 16. The final counts should be 738 and 134. Compare the 37 numbered displays and ten rows in the two manuscripts, the 13-page PDF, the metadata, the logs and the SHA-256 manifest.

## Counting the exclusions

The certificate in Section 3 is one of the 66 root-sum certificates. Its two orders are included in the 256. Four of the sixteen orders with triangle 123 are also among these 256. The five-zero test and the path test have 58 and 16 overlaps with the certificates, respectively. The final three tests act on distinct profiles.

| Test | Orders | Already counted | Additional | Remaining |
|---|---:|---:|---:|---:|
| Input | | | | 1,210 |
| Root sums | 256 | 0 | 256 | 954 |
| Triangle 123 | 16 | 4 | 12 | 942 |
| Five zeros | 72 | 58 | 14 | 928 |
| Path tangencies | 72 | 16 | 56 | 872 |

The path test alone leaves 150 of 222 orders. Of these, 16 more have root-sum certificates. Rows 1081, 1115, 1177 and 1178 fail the parity condition for Case 3 and receive no exclusion from that case.

## Scope

The archived logs document the finite checks. The arguments about multiplicity, analytic continuation, changes of argument and interpolation are in the paper. The calculation assumes the completeness of the earlier catalogue. It does not establish the existence of any of the remaining orders.
