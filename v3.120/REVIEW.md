# GST v3.120 | Proof review and release notes

Koji Okino · SD Lab LLC · 23 December 2026 · DOI 10.5281/zenodo.25507327

## Changes following record 135

Preparation record 135 identified one missing explanation in Section 3. The proof now states explicitly which entries in (25) contribute directions. This clarification leaves the four theorems, all 55 numbered displays, the certificate data and the registration text unchanged. The record documents checks during preparation. No external peer review or reproof of all inherited results is claimed.

### Observation 135-1

The triples in (25) distinguish failed unit tests, fixed lifts and admissible lifts with nonzero residual resultant. Summing all entries would give 91 complex candidates and 25 real candidates after reflection and (23). Both counts include the same rejected real point.

In case DD the eliminant contains a factor v² before unit removal. Removing it excludes v = 0. After this removal the factors v − 1 and v + 1 have multiplicities two and one. Lifting v = 1 gives h(u) = u(u − 1)²(u + 1). The monic gcd of h and the specialized product of required units is u. Thus the only failed lift still listed in (25) is (u,v) = (0,1). Its reflection was lost at the earlier removal of v.

From (22), K_D(0) = −1 and K_D(1) = 1. The representative is [−1:0:−1:−1] in the order [x:p:y:q]. It fails u ≠ 0 and p ≠ 0. The repeated root u = 1 contributes one geometric point.

Count only the second and third entries. The DD contributions are 7 + 20 = 27 over the complex numbers and 3 + 6 = 9 over the reals. Counting CD and DC separately and adding the common-value-zero direction once gives

| Field | BB | CC, nonzero | CD | DC | DD | (23) | Directions | Orbits |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Complex | 16 | 8 | 19 | 19 | 27 | 1 | 90 | 53 |
| Real | 2 | 6 | 3 | 3 | 9 | 1 | 24 | 16 |

For the complex count there are 15 fixed lifts, one direction fixed with scale reversal and 37 two-point orbits. For real directions the corresponding numbers are 7, 1 and 8. The ninety directions describe simultaneous double vanishing at the origin. None gives a solution.

The updated doubleorigin120.py checks the multiplicities, the specialization at v = 1, its gcd with the unit product, the two failed coordinates, the subtotals and the orbits. The extra negative controls swap the rejected point and its reflection in the check, then separately feed the first entries into the count. Both changes must be detected.

## Scope of the arguments

### Scale fibers

The calculation starts with the two reflected systems of remainders. Under reflection the endpoint parameters of (7) become (−τ,−s). In (8) the factor K becomes −G and the two monic linear factors A and B together supply a positive sign. Substituting n − o into the intercept of W gives (9). The divisions, degree cancellations, reflection modulo (4), determinant normalization and weights are polynomial identities. The residue 89 in (14) is one witness that the degree-25 determinant is nonzero.

In a geometric fiber of positive matrix rank a nonzero polynomial relation of degree at most four gives a finite univariate quotient. Passing to a quotient or localizing preserves the spanning property of the first five powers. The space of their linear relations has dimension at least the rank of the matrix. This gives (16), including for nonreduced fibers. At rank four the cofactor w₀ is nonzero in the residue field and hence invertible in the local ring. Equation (17) still requires the full reconstruction, equations and open conditions of v3.119. The rank of every solution direction remains undetermined.

### Boundary and length

The closure uses the order of the nineteen rows in (28). The cone derivatives in (32) verify rank seven including λ on the indicated open charts. Transverse differentiation keeps the columns of (29), even when the resulting functions on a center are expressed in the coordinates of (36). Omitting rows 8, 10 and 9 on the three centers and leaving f free gives orders 3, 2 and 2. The remaining nine rows cut out a smooth fourfold. The omitted equation is a nonzero divisor there, which gives the regular sequence used in the actual cutting order.

At a simple resultant root the cokernel of multiplication has length one over a discrete valuation ring. In (40) apply this first to d and R, then on the resulting smooth curve to A and C. The unit tests prevent a loss of degree and exclude the other centers. On the incoming germ in (41) the current cubic cuts out s² times a unit at the counted points. Keeping the divided equations for later steps separates the contributions. Persistence of transverse points and the common irreducible space of choices allow the different witnesses to give simultaneous lower bounds for general cuts.

The four intersections on V₆ replace the previous three. The additional subtractions at successive cubic cuts are 2, 154 and 112. Their effects on the final bound are 18, 462 and 112. The last cut changes the intermediate value 46,374 to 46,262. For (46) the two cubics can also cut properly inside any specified pencil hyperplane, since its open dimension is at most two after the quadrics and the full cubic base locus there is finite. Taking the hyperplane last gives 15,458, including common zeros.

### Double roots

The enumeration uses all fourteen classes of the 48 inherited signed words. It checks the closing gap with opposite sign and counts an invisible double twice in a root sum. Omitting a visible double merges adjacent intervals and cannot increase the forced count. Hence pruning and applying a certificate to a retained subword preserve the necessary conditions.

The map Y = −1/X preserves orientation. In (52) the lower inequality is strict for a nonreal conjugate pair. For a row visible at both poles the parity of the negative real roots is fixed by the discrepancies between the poles, even when some roots remain unforced. The two degree-two product signs agree under inversion. The strict, weak and equality rows have separate multiplier rules in (54). The 211 linear certificates leave thirteen words. All thirteen bilinear identities are checked by coefficient addition and by 1,736 evaluations on pairs of basis vectors. The separate example on page 20 uses row 8.

## Reproducing the distribution

README.md gives the exact commands and coefficient order. The reference archive GST_v3.119_distribution.zip has SHA-256 6d58e503ab689aab181d8c42a62869d48547d7e5dc0fef899ed239b5f6d201a3. Ten inherited members agree byte for byte. The standard replay compares thirteen complete logs. Separate checks cover the 704 five-double cases and the row 8 example. The control suite uses temporary copies for 27 deliberate changes followed by all thirteen restored checks.

The paper has 22 pages, seven sections and three direct references. Both two-pass builds use pdfTeX 1.40.26. The distribution uses the retrieved PDF, which has a different internal representation from the TeX output. The extracted text and rendered RGB pixels at 100 dpi agree on every page. The archive records both build logs and the per-page comparisons.

| File | SHA-256 |
| --- | --- |
| Rebuilt TeX output | e4480f26b7d9008c4c7d8b5b9b28130c885335351da786ddfbd26228929c5ff2 |
| Distributed English PDF | 2649cd658962dc17aecf2fb70b0694bb63eceb519aeea1f6952a3f7d9d74d0cc |

On a different TeX installation use the visual comparison mode described in README.md to distinguish a change of TeX bytes from a change of text or rendering. Whether a normalized real solution exists remains open.
