# GST v3.102 · Verification guide

21 December 2026 · DOI 10.5281/zenodo.25450124

## Changes since the first manuscript

The statements of the four theorems, the corollary and all 59 numbered displays are unchanged. The release retains the two input lists, seven certificate trees, the original seven output tables and the original ten computational logs. It adds four checks and two output tables.

| Pages | Changes and checks |
|---|---|
| 3, 7 | Residue identities over local Artin algebras, a direct argument for RX = 0, the three triangular tests and the dependence of the remainder on the chosen scales. See local_check.py. |
| 8–10, 14, 24 | Independence in the projection argument, coefficient comparisons in (23), signs at zero and one, the local parameter in (38) and a guide to notation. |
| 15–19 | Local invertibility of each lift, additivity of lengths, distinct cuts, the row space at rank 11, the length calculation at a singular point, and the local quotient at infinity. The finite-real subunions are taken before lifting. |
| 22 | A count by slots and a count by side products. The two new tables record the counts per tree and the leaf ranges of every branch. |
| 23 | The leading column in (58) has nonzero third and fourth entries. Its pairing with R is 1 + 3t². Interpolation gives (59) and the augmented system has rank 52. |

The second computation of the 48-symbol expansion starts with (4) in jet_direct.py. It gives 327, 739 and 1,343 nonzero monomials summed over the 18 rows at orders zero, one and two. The sign recount starts at the left end of each chart and samples the additional root at a fifth position. Of 39,366 assignments, 224 satisfy the affine tests. The 15 tests for I and the 15 for L all occur in AGKB. None survives.

The verification record for the first manuscript and any later addendum are separate from this archive. The supplied checks are reproducible calculations. They do not constitute external validation.

## Scope and dependencies

The 16-variable Jacobian is always J_mod. The reduced Jacobian is 15 by 13 and has rank three less. The incidence matrix has 54 rows and 52 columns. The split matrices have 38 rows and 28 or 36 columns. A double split contributing to the sextic gcd means that its linear factor occurs in that gcd. At an algebraic realization a double split need not contribute. The transfer from gcd support to all doubles uses transcendence degree one.

Check the conventions for signed contrasts against [1, Section 6] and [3, Section 7], the monic cofactor identities against [2, (6)–(10)] and the three endpoint injections against [2, Theorem 2]. From [3], check the split model, determinant row, ramification classification, generic curve rank and the derivative conditions at the three fixed marks. For [4] use Chapter I, Theorem 7.7 with multiplicities when the proof calls for lengths. Numbers in square brackets follow ZENODO.md.

## Eighteen checks

| Item | Equations | Suggested independent derivation |
|---|---|---|
| 1 | (1)–(7) | Recover the saturated products from the incidence conditions over local rings. Check cancellation of units, normalization at infinity and the two endpoints. |
| 2 | (8)–(10) | Count the unknowns and equations. Prove that the top coefficient pairing is perfect on the full residue algebra at repeated roots. |
| 3 | (11)–(12) | Extend a functional by the pivot projections. Recover the three fixed square conditions, including the chain rule at infinity. |
| 4 | (13)–(16) | Recompute the sign of the right-hand side and the factor one half in the Hessian convention. Verify that each order uses the same matrix. |
| 5 | (17)–(19) | Prove that RX is divisible by P and has degree below 18. Check all three remainder tests and distinguish a moving square from a splitting double root. |
| 6 | (20) | Derive the lower bound on the coefficient span and the degree of the projection modulo a split direction. Recompute the 21 signed-minor relations. |
| 7 | (21)–(24) | Check the two moment orders, all six degree-eleven products, their nonzero cofactors and the ties forced by a common root. |
| 8 | (25)–(29) | Regenerate the signs in argument order a,0,1,b. Cancel before substituting the double root of I or L. Check nonzero signs and both charts for each. |
| 9 | (30)–(31) | Verify the four elementary pair exclusions, the NO identity and the three HJ charts, especially 2D=p−q* and lambda=3(q*−p)/2−1. |
| 10 | (32)–(35) | Reconstruct the same local equations by monic division. Recompute the determinant −6, the rank shift and all weighted degrees. |
| 11 | (36)–(39) | Derive both slopes and the weight-five replacements of the squared denominators. Verify the nonvanishing needed for both cuts. |
| 12 | (40)–(41) | Separate local invertibility of the four lifts from global branching. Check mixed dimensional path products and the linear cut first at infinity. |
| 13 | (42)–(43) | Verify local length in all charts. Use the same twelve equations and one residual at all four lifts. Check inclusion of order 2,799,360 and the algebraic witness. |
| 14 | (44)–(48) | Derive rank 11 at the relevant reduced points, the double vanishing of the augmented determinant and a total local cost of at least four at each lift. Check the adjugate modulo the ideal of T, including multiplicities. |
| 15 | (49)–(51) | Count exceptional bases. Separate proper and contained curves for a finite level. Check costs 8 and 10 for the double-root locus and the finite-real-curve contribution. |
| 16 | (52)–(56) | Check all root arcs, visible pairs, simultaneous zeros, comparisons, derivative signs, ties, integer-power bounds and both triangle alternatives. |
| 17 | (57) | Rebuild the integer balances at 583 leaves with path-specific premises. Recompute all seven orbits, the 48 survivors, 14 classes and 1,344 endpoint signs. |
| 18 | (58)–(59) | Normalize the first coordinate of the tangent as in the paper and recompute the leading rational coefficient. Confirm the independent augmented-rank failure. |

## Seven input classes

| First row | Representative | All input rows | Leaves |
|---:|---|---|---:|
| 1 | AGkbHHM | 1,5,31,62 | 107 |
| 6 | AGkIIbllM | 6,26,39,68 | 11 |
| 12 | AGNNkbMii | 12,15,28,70 | 28 |
| 13 | AGNNkIIbM | 13,44,50,58 | 63 |
| 14 | AGNNkImBi | 14,23,36,67 | 39 |
| 18 | AGookImBi | 18,24,35,66 | 43 |
| 21 | AIbMiKgLL | 21,32,41,64 | 292 |

Rows refer to data/survivors.txt. For row 18 check both bounds on 256 log₂ 3 by direct integer comparison. The seven trees use 462 four-point, 19 derivative and 95 triangle branches. Both programs must reject the twelve test modifications of row 6. The surviving signed orders are necessary candidates only. Compare each row in placements.tsv with trees.tsv. In branch_ranges.tsv the leaf ranges are inclusive within each tree. The two child ranges must form a partition of the parent range.

## Delivery checks

Check all 24 pages, seven section bookmarks, six URI targets, 59 numbered displays and the hashes in README.md. Confirm that the standalone PDF agrees with the copy in the archive and distinguish the clean builds from the stored distribution. Recompute the mathematical logs, export all nine tables and rebuild twice in a fresh directory. Record problems separately from test design changes and distinguish reproduction from a new mathematical argument.
