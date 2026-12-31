# GST v3.85 · Preprint · Revision notes and proof checks

## Changes for this release

The hypotheses and conclusions of Theorem 1 are unchanged. The English
and Japanese proofs retain all 53 numbered displays. The deposit metadata
and the single reference are unchanged.

- Section 2 specifies which parts of GST v3.84 apply. Condition (6) gives the determinant identity. We use the local expansions and the definition of the quartic in the previous paper, without its degree comparison (24).
- Section 4 distinguishes the polynomial condition for a nonzero residue parameter from the lower bound, which also holds at zero.
- Section 9 states both cases for the inherited residue bound. In the constant-ratio case the calculation for three distinct values requires T identically zero. The proof gives the two elimination polynomials for (41) and compares the two orders in the quartic.
- Section 10 derives the parity of the positive order from the polynomial Y and the equality m_p = 0. The vanishing of the first derivative then gives order at least four for j.
- Section 12 explains why (48) applies to each of the three balanced planes in the sextic case.
- Sections 13 and 14 record the number of independent nine-point sets, specify the weight sum for the tangent argument and isolate v = 15 as the only possibility above 2n at n = 7.

## Integer upper bounds

The first column of bounds uses floor((142n − 1)/61). The next uses
floor((135n − 32)/58) together with v ≤ 2n through degree six.
The separate result lowers the latter formula by one at n = 5 and n = 6.
The entries are bounds. Attainment is known for the even degrees through six.

| n | v3.84 | v3.85 | Decrease |
|---:|---:|---:|---:|
| 1 | 2 | 1 | 1 |
| 4 | 9 | 8 | 1 |
| 5 | 11 | 10 | 1 |
| 6 | 13 | 12 | 1 |
| 7 | 16 | 15 | 1 |
| 10 | 23 | 22 | 1 |
| 16 | 37 | 36 | 1 |
| 30 | 69 | 69 | 0 |
| 36 | 83 | 83 | 0 |
| 61 | 141 | 141 | 0 |
| 300 | 698 | 697 | 1 |
| 3000 | 6983 | 6982 | 1 |

## Finite checks

For n = 6, d = 1 and e = 12, fix the singleton label. Among the 293,930
nonnegative integer weight vectors of sum 12 on ten pairs, 93 meet all ten
diagonal bounds. None of these satisfies the three balanced bounds
simultaneously. Section 12 gives a direct proof without enumeration.

Of 5,005 nine-point subsets, 4,630 are independent on quadrics. Their
865 distinct closures consist of 680 sets of size nine, 110 of size ten
and 75 of size eleven. The four successive tests give 775, 20, 10 and 60.
They concern the assertion on quadrics only. The 37 example families
are separate checks on the gcd calculation.

## Proof checklist

Read the arguments in the order below. Report any missing hypothesis, exceptional case or mismatch with a precise equation or section number. Check the uniform bound and the two statements at the threshold separately. The two results through Section 12 are independent of the enumeration in Section 13.

1. **Reduction, (1)–(6).** Verify the split order over the complex numbers, the real leading coefficient argument for the quartic, and the identities for g and δ. Check n = 1, g ≤ 0 and d < δ − 1 separately. For the remaining cases verify e > 0 and H > 0.
2. **Use of GST v3.84, (7)–(11).** Derive the determinant vanishing even at d = δ − 1. Confirm that the cubic exists, that A is nonzero, and that the local lemmas used here survive without the old numerical assumption on δ. Check both orders of A in the cancellation at infinity.
3. **Excess divisor, (12)–(14).** Classify the roots for which the pole bound alone is insufficient. Recompute the leading coefficients in the pair case r = c = 1 and the off-split case c = 2. Check the simple pole of the chosen difference of the K values.
4. **Small defects, (15)–(19).** Check the implication from δ ≤ 5 even for U = 0. At a singleton, compare the derivative term with order 3ν. Account for y = 0 and y = −1 without dividing by either y or y + 1. Recompute the three-value residues and the coefficient 19 of s in (19).
5. **Coordinates, (20)–(24).** Verify the scaling of the quintic and its cancellation at zeros of A. Check the exact degree of C and the use of local square roots at finite points and at infinity. Distinguish the polynomial T from its evaluation.
6. **Differential form, (25)–(28).** Reconstruct the third coefficient by division by Z. Check the radial identity and substitute the corrected tangent vector with independent derivatives. Verify the identity on both axes by its polynomial extension.
7. **Jets, (29)–(32).** Check the expansion from GST v3.84 (22) at every singleton, including extra vanishing. Differentiate before reduction. Test h = 1, zeros of A and the divisor of the scaling factor after dividing by R cubed.
8. **Polynomial degree, (33)–(38).** Check the simultaneous sign change, the complete lowest terms, and the disappearance of the derivative of R in (36). Confirm the two orders saved at infinity in (37), and the conversion from the degree of Ψ to the bound for n.
9. **Zeros, (39)–(41).** Check the local normalization with half-integral orders. Rule out a zero in the chart with Z vanishing after normalization. Recompute all four irrational ratios and check both possible strict order inequalities and constant w.
10. **Quartic count, (42)–(45).** Treat T identically zero and the separate cases U = 0 and Y = 0. Check the exact hypotheses for GST v3.84 (39)–(41). When F vanishes at the limiting value, justify the stronger local term 3u/4, in particular u ≥ 4 in the exceptional singleton case. Include infinity and the empty sum in the fibre count.
11. **Conclusion and low degrees, (46)–(49).** Recompute all numerical differences. Verify the planar classification, the two covers and the reduction to a single degree-six profile. Reconstruct the three balanced plane inequalities and both final parity obstructions.
12. **Rank, (50).** Reproduce the 5,005 choices of nine rows without numerical rank tolerances. Verify that every lower rank set can be extended. Check the 45 spanned planes and the four mutually exclusive counts 775, 20, 10 and 60 in the stated order.
13. **Tangent plane, (51)–(53).** Recompute the quadric, the orbit and the four linear forms. Verify the doubled order at point 34, and that no chosen plane contains the nonplanar image. Check the conclusion after deleting points of total weight less than g and the lower bound from the even-degree family.
14. **Files and scope.** Compare both texts, the 53 displays, both tables, the reference, deposit fields and PDF targets. Check the programs against their logs and rerun the manifest, PDF and archive comparisons in README.md. Distinguish the finite classification from the 37 sample families. Neither settles the existence of a family above 2n.

## Open question

A useful test beyond the included examples is a nonplanar curve of degree at least seven whose occupied points impose ten independent quadratic conditions. Check repeated contacts as well as simple ones. For each candidate, compute the ten triple products and the homogeneous gcd directly. Verify coprimality of the five forms and record any order at infinity. Report the sample range and any exclusions used.
