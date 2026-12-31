# GST v3.84 · Preprint · Revision notes and proof checks

## Changes for this release

The hypotheses, conclusion and all 44 numbered displays are unchanged.
The English and Japanese sources retain the same equation numbers. The
deposit fields and the sole reference are unchanged.

- Page 1 gives the numerical bound in the abstract and adds degree 61 to the comparison. The old integer bound is 142 and the new one is 141. Both bounds agree for degrees 1 through 60.
- Section 1 explains why the unit at a split forces the full power into exactly one of the two factors. Taking a third label in the other class recovers the least order.
- Sections 2 and 3 explain why the common translation is real and why the three orders in the triple agree.
- Section 7 separates excess multiplicity from the number of distinct roots. When 108w + 21 vanishes, the parameter is counted without choosing a sign. Otherwise the inverse conic map identifies the parameter at the root. At most six values with at most m preimages each give the term 6m in (27).
- Section 10 states the kernel argument for a repeated eigenvalue. Section 11 displays the quartic on the scaled residue tuple and treats zero defect separately.
- The header now identifies the work as a preprint. The source omits an unused graphics package. The build and document checks use the release filename and header.

## Additional examples

The last three tests in examples84.py use the chart Y = 1. For ten nonzero
triple products of homogeneous degree 3n, the order of their gcd at infinity is
3n minus the largest affine degree. Each row uses all ten products.

| n | Finite gcd degree | Order at infinity | v | Previous integer bound | New integer bound |
|---:|---:|---:|---:|---:|---:|
| 61 | 30 | 31 | 61 | 142 | 141 |
| 122 | 183 | 61 | 244 | 284 | 283 |
| 183 | 244 | 61 | 305 | 426 | 425 |

These examples test the degree calculation at three degrees where the integer
bound improves. They do not sample the excluded range or establish optimality.

## Proof checklist

The following questions cover the arguments for arbitrary multiplicities.
A successful replay alone does not settle the theorem.

1. **Splits and degree loss (1)–(5).** Check both directions of the local order argument, the real leading coefficients, the stationary values, and the equality δ = k + s/2. Include the case δ = 0.
2. **Determinant (6)–(8).** Check the polar Hermite correction, row divisibilities in both split types, the saving at infinity and the common translation by the Chinese remainder theorem.
3. **Transformation (9)–(15).** Check the equality of the three orders on the triple, the two residues, the decay of W and the use of the outside difference of order r − 1. W may be nonzero.
4. **Extra collisions in Section 4.** Check that an unclean singleton leaves three equal regular values and one other value. Test every collision away from the split divisor. Check the asserted orders of R at these points.
5. **Clearing poles (16)–(20).** Check the directional orders, the cancellation of two powers of τ even at its zeros, the poles of S and τ at unclean singletons, and each degree at infinity.
6. **Local conic (21)–(24).** Derive the averaged derivative term, including the derivative of the rescaling at a multiple root. Verify the error modulo t to power 2h. Check divisibility by the full D when the leading singleton expression or the square root vanishes.
7. **Nonconstant case (25)–(27).** Check the choice of sign as a local function, all exceptional parameters, poles of the parameter and the inverse conic map. Separate excess multiplicity from the count of distinct roots. Verify that P + 6M is nonzero here.
8. **Singleton estimates (28)–(30).** Include the case U identically zero. Check all possibilities for the order of Af and the normalized residue before dividing by the outside mean.
9. **Moment equations (31)–(35).** Check the rescaled derivation, the four coordinates and the two cases for its leading term. Keep w and j fixed when differentiating. Check that the first nonzero vector still forces a leading determinant to vanish for repeated eigenvalues.
10. **Factorization (36)–(37).** Recompute the four determinants independently, the limit at r = 4 and the estimates at and outside radius 14. Check every denominator against the hypotheses of each obstruction.
11. **Global residues (38)–(41).** Test the sign in the 2 + 2 + 1 pattern and the cubic cancellation in the 3 + 1 + 1 pattern. Inspect zero leading invariants, exceptional denominators, the radius-45 estimate and the contribution at infinity. Check the final sum, including s = 0.
12. **Lower family and files (42)–(44).** Verify the two signed products for arbitrary coprime forms and the distinction between a strict bound and the supremum. Compare the English and Japanese arguments, the reference, the deposit fields, all logs, archive entries and SHA-256 digests.
