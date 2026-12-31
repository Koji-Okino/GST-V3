# GST v3.104 · Proof review and release notes

Review record 119 covered the first research draft. It reported no findings and made three observations about the exposition and transfer of the text. The record documents checks during the preparation of the manuscript. It does not constitute external peer review or certify the complete proofs in earlier papers.

## Input to record 119

| First research draft | Bytes | SHA-256 |
|---|---:|---|
| ZIP | 402689 | 558652d014bc37b2fa73e5cc312b86fe229243edd8e654fa79b15394380ee253 |
| Distribution PDF | 310008 | b257621a47073e9035c75f0f922e1a249766ee9c706a188658f252042f2e1690 |
| Typeset PDF | 261728 | 851f8645d135a72754904bd34eb70bcb24b266196cd02f41b970de688d480c5f |

Two clean builds reproduced the original typeset digest. The distributed draft and both builds agree in extracted text and RGB pixels at 100 dpi on all 28 pages. The release digests are in README.md.

## Revisions after record 119

- Section 6 explains both terms in the pole estimate after (45). In the coordinates (32), the degrees of I₀ and C are at most one and two. The first term is bounded by 13E. The second is bounded by 14E via (39), giving the factor 14/4.
- Section 1 lists the local uses of E and D. Sections 2 and 4 distinguish the divided sign, the homogeneous gcd in (25) and the count of quadratic splits in a pencil.
- The registration file is unchanged. The text check rejects the invisible characters U+2060 and U+FFFC in the sources and metadata. Copy registration text from ZENODO.md.

## Further clarifications in both languages

- After (11) the order table gives the location and simplicity of the root. The proof after (14) uses the primality of seven to identify the degree of the projected image.
- After (21), the moving root is recovered as −f/2. Substitution of a transcendental real value preserves all nonzero denominators and resultants. The open equations impose no choice of order. At (23), the common divisor is read off in a basis adapted to the projected direction.
- Section 4 spells out the degree-five obstruction from [1], the coefficient 1/12 in (26) and the vanishing outside the pencil before (28).
- Section 7 explains why the fourth coefficient in (50) remains nonzero generically. It also bounds the terms in the limit after (57) and explains the sign obstruction on a real conic.

The three theorems, two propositions, 57 numbered displays, numerical bounds, certificate, tables and computation programs retain the content of the first draft. The build, replay and document utilities use the release names and checks. No claim is made that a realization exists, that the full set is finite, or that every double root has been excluded.

## Checklist for reproducing the arguments

The reference numbers below follow the paper. The v3.103 release is identified by data/source_sha256.txt. The checks distinguish computations that can be replayed from arguments that require mathematical review.

## Normalization and signs · (1)–(11)

1. Recover the indicator directions, internal orders and exact quotient gcds. Confirm from [1] and [2] the hypotheses for the sextic row, its common factor, the two monic moments and their orders at the double root.
2. Derive all twelve cofactor products in (7) from the nonzero blocks before reading the programs. Include M in the homogeneous count. Determine the six prescribed slopes at infinity.
3. Check the nonzero-block signs, the equality at the root of F and the six divided signs in (9). Allow all zero signs. Confirm the breakpoints in the singleton tests.
4. Enumerate the 48 words with both exterior gaps. Compare the 384 placements, 36 survivors and 212 records, including the signs of T at the three specified points. Verify that 30 rows form eight complete classes. Check the need for the transcendence and double-root assumptions.

## Moving roots · (12)–(24)

5. Verify the constant field after extending the derivation and the effect of conjugation. Check the marked sets and the minimum span of the moving directions. In (12) count a moving double root only once in m.
6. Reconstruct the one-center projection and the order bound on the primitive normal row. Check proportionality after differentiation when its degree is at most three, including normalization by one scalar coefficient.
7. For m equal to nine, check that the stationary divisor and the possible moving double root exhaust the determinant of degree ten. Check every type of potential common zero of U, including roots of the projected factors and infinity.
8. Derive the dimension bounds for the pairs of quintics. Reconstruct both septics from the projective pair. Verify that the second proposed solution forces a normal of degree at most four while the pullback of the primitive quintic row has degree five.
9. For a moving double root check the image dimension and the Wronskian test at the transcendental parameter. Confirm descent to the real algebraic numbers and preservation of the open real equations under the change of parameter into the unit interval.
10. With no moving double root check the exact stationary divisor, equality of the parameter fields and fractional linear changes. Compute the common factor in (23) with multiplicities, including a stationary double root and infinity.
11. Generate all movement vectors without using the list of witnesses. Check the 120 collinearity obstructions and 170 unequal degrees. Review the example in Section 3 and compare the independently computed set with results/motion.tsv.

## The conditional conic · (25)–(28)

12. Check the use of the degree-five obstruction in [1] and the projected sextic when the coefficient span has dimension three. Verify birationality and the independent interpolation conditions at overlapping supports.
13. Recalculate the diagonal coefficient 1/12. Check descent of the bidegree (2,2) form to a conic. Test the involution argument for five collinear coefficient points, the double fiber case, the six pairs in (28) and uniqueness even for a reducible conic.

## Coordinates and pole orders · (29)–(45)

14. Recover the model and compare all seventeen tests with [1]. Confirm that reflection interchanges the tangent data on the model. Before restriction the formula for the denominator includes the correction (1-a)u.
15. Derive (40)–(44) and their reflected versions. Check all 46 initial inequalities and the 113 maximum rules from the polynomial equations, including identically zero slopes, the affine boundary and the signs of the order convention.
16. Recompute the certificate by integer arithmetic. Check each branch assumption, all 1,563 leaves and 1,655 splits, and the empty final context. Check the fourth power, the divisor of the third power in the denominator and the separate level-one estimate.

## Proper cuts and bounds · (46)–(57)

17. Check dimension and degree of the product closure and the nine-plane on its diagonal. Derive the complete intersection near the generic point of the four-plane. Verify the tangent direction, the minor -12320, the two quadratic coefficients and the nonzero fourth coefficient. Check that the special cubic certifies the generic length.
18. Check properness when keeping the open model and the generic point of the four-plane. For the infinity fiber check the order of the hyperplane and cubic cuts. Rebuild the rank matrix of [1]. Track multiplicities and isolated points through (51)–(55), the inclusive Taylor cutoff and the conditional nature of the total.
19. Verify the odd covering argument on the real line and the sign limits in (57). For a degree-two curve check common factors in its real conic parametrization, the exclusion of a nonconstant fractional linear ratio and the Vandermonde argument bounding exceptional bases.
20. Compare both language sources, numbered displays, metadata, references and the archived PDF. Rebuild and replay the archive. Record any dependency used from earlier papers that was not independently rederived.
