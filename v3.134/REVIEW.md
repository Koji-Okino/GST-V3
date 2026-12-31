# GST v3.134 · Review guide

## 1. Real split roots

Read (2) together with the 14 representatives in data/orbits119.tsv. Check that the simple real quadratic letters are confined to I,L,N,O and that a profile symmetry fixes label 5. The double case starts separately from the 52 words in v3.133. Removing the doubled slot recovers the stated seed in each case.

Inspect the leading sign at positive infinity and the multiplicity of each slot of the monic invisible product. For an invisible quadratic at a simple pole, the other root is finite. A residual root may coincide with an invisible mark. In (11), check both choices of anchor and the sign of every displacement.

In (13) only the first inequality applies when e = 0. For (15), cover a lost degree and both possible exterior roots. The inequalities with the two thresholds remain strict even if the thresholds coincide. No test should force a nonzero eighth coefficient when the row has only e minus one changes.

Check (16) in the formal monomials, the nineteen additional squares and the presence of a positive strict weight in each identity. Reconstruct the four ten-mark exclusions and the thirteen eight-mark exclusions. The six reflection pairs give an upper bound without assuming closure. With a double root, six marks and eight marks have different implications for H and J. Distinguish distinct marks from roots counted with multiplicity.

## 2. Fixed ratios

For a fixed nonempty pair fiber, check the column operation in the quotient algebra, including the Sylvester determinant. Pay attention to nilpotents. The rank contradiction uses independence of 1 and R as elements of this algebra. Inversion preserves this independence because R is a unit. Inspect the shift counts, deleted column, bidegree bounds and all seven division exponents in (29)–(30).

Check the symmetry conversion, the 7686 interpolation nodes and the extra node, and all degrees in (35). In the integer division D1 occurs twice. The reduced common divisor has one copy. The optional integer calculation in audit/integer134.py also finds one copy in the primitive gcd before reduction. Verify the degree of the integer quotient survives the reduction. Check each forbidden value of 3s, division by the linear factor in the monic quotient ring, and the four resultant tests (38).

Use the nonzero minor in v3.130 (42) to fix z once R is scalar. The length-one assertion applies to the necessary scheme at fixed ratios. The scale fiber of length three may still be nonreduced.

## 3. Counting multiplicities

The four equations for the auxiliary system use the determinant in (45) in place of T'. Differentiate with the left kernel fixed. Compare the Hessian test with the independent cleared Taylor calculation and check why the local lengths are initially auxiliary lengths.

At the new boundary use g and j as given in (54). Check the triangular pivots, the simple quartic and the subtraction in (58). Its restriction to the entire boundary is zero locally, so the partial derivative gives the derivative along the implicit curve. The first small perturbation produces four simple points with w unbounded in the limit. In the reflected chart it vanishes to order at least two. A second small perturbation produces the other four.

The initial balls avoid both Δ = 0 and t = w. The three stages must be ordered. Fix the first perturbation before varying the second. Fix both before choosing general coefficients. Check separation of balls, including all 156 previously counted units. On the projected locus require the auxiliary determinant to be nonzero at every solution. The eight auxiliary units still satisfy Q = 0. They move off the excluded locus, where (44) identifies the two local ideals. The final count uses only isolated zeros of one system.

## 4. Files

Compare the ZIP contents, standalone PDF, both-language formulas, DOI and bibliographic record. Keep the strict TeX comparison and visual comparison separate. The README distinguishes the ten replay tests from the three optional arithmetic checks. The latter include all 2,184 individual weight changes and a direct integer check for each of the four exceptional groups.
