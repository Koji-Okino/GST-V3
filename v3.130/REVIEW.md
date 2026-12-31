# Verification notes · GST v3.130 preprint

These checks were performed during preparation. They do not constitute independent scientific review. The programs certify finite computations. The mathematical implications are given in the paper and in the Japanese proof. Reference numbers follow the paper.

## 1. Real gaps

The leading coefficient in a chart at a doubled split fixes the scale of each contrast. In row 17 the block sums at N and K are −1 and 1 and the cases of the letters compensate. The monic residual is positive at both marks. The products in (5) allow conjugate pairs. Strict concavity in (8) still applies when the product of the two numerators in (7) is nonpositive.

In order 22 the first product is evaluated at K after normalization at L. Rows 11 and 13 agree at B and G before monic normalization. After cancellation the two multipliers are the same at both evaluation points. The factor 1+et includes e=0. The lower bound Y₀ is used before monotonicity of (14). The example (1,1,1,1,2) passes the tests in all three orders. The tests alone cannot decide existence.

### Supplementary enclosure for Theorem 1

The proof of the open neighborhood in the paper uses continuity. The separate program `box130.py` gives one explicit closed box inside the excluded region. Each gap independently lies in [999/1000,1001/1000]. The endpoints are included. This box need not be maximal.

Every interval is stored with rational endpoints. Multiplication uses the minimum and maximum of four endpoint products. A reciprocal reverses the endpoints and requires a strict common sign. Minima and maxima act on corresponding endpoints. A distance spanning j successive gaps lies between j times the two bounds. This encloses all choices, including dependent expressions in the same gaps.

All seven linear tests of [2, (3)] and the six tests of [1, (4)] hold throughout the box. For orders 0 and 1 the denominator 2k−g is positive. Thus ℓ = g max(k−g,0)/(2k−g) covers both cases in (6). The bounds give f(ℓ) > 23 and f(m) > 17, contradicting (8). For order 22, (11) holds, C > 2k²a, m < 0 and M′+φ(Y₀) < 0. Both Y₀ and Y are strictly between G and B. The left side of the second inequality of (16) minus its right side is less than −1/250. This contradicts (16). Simultaneous positive scaling carries the exclusion to every scaled copy of the box.

## 2. General length three

The numerator of the affine row in (24) has zero constant row for a general direction. Division by r preserves the annihilation relation in the entire cubic algebra. The dimension in [1, Lemma 1] and (26) therefore apply also to nonreduced fibers. The first calculation strips the units listed in (29) and integer contents, then reconstructs eight resultants. The leading coefficients of the residual polynomials B survive modulo 1,000,003. Full rank there implies full rank over the rationals.

The supplement `rescheck130.py` reconstructs all four cases through (30) over the integers. It reduces powers of ξ by Horner evaluation in both quadratic quotients, expands the second numerator of (26) about ξ=1 and extracts coefficients directly. Fraction-free elimination gives the minors and the coefficient determinants. Repeated gcds with products of units remove the allowed factors. For every case H, D, E and W agree with the main calculation up to sign.

The second calculation then takes three direct resultants of H with D, E and W in v modulo 65,537. In each case the first two degrees and their gcd degree match (31). The gcd left after division by the unit of (32) is coprime to the third resultant. This is a cross-check. The characteristic-zero conclusion uses the exact integer computations and the rank argument in the paper.

## 3. Fixed ratios

The two negative terms in (35) are −PS and −QS. A common root supplies the kernel vector (1,z,z²). Lemma 1 then forces rank two and (42) recovers the unique root. Exclusion of tw=2 precedes Lemma 2. Formula (48) gives the remaining open conditions and recovery of u and v.

## 4. Finiteness of the four quadratic equations

For (49) the full w-degree of B₀ at t=7 forces every factor of positive w-degree to retain its degree. The gcd with B₁ is constant there. On the exceptional curve Φ=0 the known root R₀ has D=0. A second, permitted root forces the minor B₂ to vanish. The degree of Φ is preserved at the specialization and its gcd with B₂ is constant. The exceptional value t=2 is retained separately. Reflection uses z nonzero.

The supplement `sections130.py` starts from the same four quadratics. It uses the two-by-two Bézout determinant for the quadratic resultant, explicit integer Sylvester determinants and Newton forward differences. At t = −3, 11 and 17 the w-degrees of E, B₀, B₁, Φ and B₂ are 183, 105, 365, 4 and 180. Both pairs have gcd of degree zero at each specialization. The proof in the paper requires only t=7.

## 5. Isolated zeros and the subtraction of 98

The hypothesis Δ≠0 comes from [3, Theorem 3]. The identity DX=−PQΔ and (56) recover (55) on the specified open set. Lemma 3 and (48) give finiteness there before imposing any further scale equations. Isolation in this open set implies isolation in the torus.

Reference [4], Theorems A and B, bounds the total multiplicity of isolated torus zeros by the mixed volume even when other components occur. The five equations from (58) may have dependent coefficients. Their bound is 860. The projected system on Δ=0 uses Theorem A for general coefficients. The projection onto its four coefficient spaces is surjective because the input parameters for distinct output coefficients are disjoint.

The changes (61) preserve the projected equations. After arranging AB≠0 at all projected zeros, changing the constant of d makes (60) invertible in each local ring. Eliminating z by Δ preserves the local multiplicities. The 98 solutions counted with multiplicity belong to the perturbed system. In that same system the balls around the original isolated zeros off Δ=0 retain their positive local counts and avoid the hypersurface. This gives 860−98=762. The upper bound 2286 concerns the sum of the lengths of the indicated scale fibers. Transverse multiplicities are outside this assertion.

## 6. Volume certificates and files

The primary certificate verifies all 46 nonempty Minkowski sums by face recursion and integer determinants. The omission test runs the face checks with each of the 167 normals separately removed, bypassing the count of normals. Both complete lists also pass in reverse order.

The supplement `faces130.py` shares the supports and proposed normals. It starts from a bounding box, intersects it with the supporting half-spaces in homogeneous integer coordinates and checks that each final vertex is a sum of input points. Taking all intersections of the facet vertex sets and computing exact affine ranks recovers every entry of (64), including the intermediate dimensions.

The optional archive comparison verifies all three cited GST releases. Only `code/limit.py` and `code/manifest.py` have the same path and identical bytes in v3.129 and v3.130. See the README for the distinction between the raw TeX digest and the distributed PDF digest.
