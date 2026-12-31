# GST v3.131 · Verification notes

These checks were run during preparation of the preprint. They do not constitute independent scientific review. The proof uses the earlier theorems listed below. A successful replay tests the stated computations and file consistency. It does not independently establish the earlier theorems or every logical implication in the text.

## 1. Input and real signs

- Check the split degrees, coprimality, block multiplicities and the bound of two double roots against [1, Section 1 and Theorem 1, p. 2]. For the signs in (15), see the rule in [1, p. 3] and its application in [1, p. 4].
- Match the first three rows of [2, (2)] and the finite orders of [3, (1)]. Reflection must account for all six words. The order labels differ from the contrast indices.
- Regenerate (5) from the primitive vectors. Only rows visible at the chosen pole can use (6) in that coordinate. Include the change of sign across the seam for degree nine.

## 2. Both orders with doubles I and N

- Verify the three quotients of (7) as identities before evaluation. Factor multiplicities at the two double marks matter. The change Y = −1/X replaces both residual roots of row 17 by their negative reciprocals.
- Derive (9) from the common sums. Confirm the evaluation points, signs and nonzero denominators of (8). The sign comparison between A and G uses adjacency in both words.
- Inspect the leading coefficient and discriminant in (13). The alternative calculation eliminates the three residual sums and two products by a linear system and checks the signs of all seventeen nonzero coefficients after shifting k by one.

## 3. The order with doubles L and N

- Reconstruct the residual signs and intervals in (15). Keep the term K = −k in (26).
- In (18)–(21) all rows use the same divisor c9. Row 2 is invisible at L. Its nonzero scalar is retained during the polynomial cancellation. Verify the coefficient identities before evaluating or differentiating.
- Check the denominator at M when using row 13. In (27) the monic normalization is restored. The positive square root is justified by the ordering and the absence of real roots of H.
- Establish h > −1 and then s > 0 before comparing squares. For h ≤ 0, compare the product directly, including h = 0. Only for h > 0 does the proof use H(M) < M². The alternative calculation uses (X−G)/(M−G) and tests the two coefficient identities at the new origin.

## 4. The four complex equations

- Compare (34)–(40) with [3, (33)–(37), (43), (49)–(50)]. The hypothesis Dz ≠ 0 is required. The sign of each of the terms −PS and −QS is essential.
- Check the w = 2 specialization before removing the factors t−2 and w−2. Use reflection only where z ≠ 0.
- On the exceptional curve verify the two distinct power columns in the kernel and the 11 by 11 minor after deleting the constant column. Check both input degrees for every interpolated univariate resultant. The degree-ten case requires divisibility of D² by the common gcd. Divisibility of D itself is not assumed.
- In (46), w = 1/2 means the constant ratio one half. Check all seven rows, the cleared denominators and the degree-74 divisor in (47). Conjugation fixes the indeterminate t. Its later complex specialization need not be real.
- For the three octics, check the column order and all divisions in (50). Verify the squarefree polynomial of degree 28, its six irreducible factors, and the terminal gcds. The supplementary calculation uses 25 and 36 ordered pairs of irreducible factors for the two terminal tests.
- The rank argument cancels two leading coefficients in a three-dimensional span. Equation (53) recovers at most one direction. Whether such a direction supports the required fiber remains unresolved. The unrestricted bound 762 and the fixed-triple bound one are inherited from [3].

## 5. Direct elimination check

The supplementary program `elimination131.py` starts from (35)–(38). It constructs the determinants in (40) by cross products. For the two quadratic coefficient rows of H and L, write their cross product as (u,v,s). Expanding the Sylvester determinant gives v²−us. This supplies the numerator of h*.

For (44), encode t as X and w as X¹⁶². The sum of the t-degrees of the eleven rows is at most 161. Hence distinct monomials in the determinant have distinct exponents after substitution. Fraction-free Bareiss elimination computes the univariate determinant with an exact division at each step. Recover the exponent of t as the remainder upon division by 162 and the exponent of w as the quotient. The result has bidegree (138,143) and 13,028 terms.

The program computes the two resultants in (44) and the three in (51) directly in the multivariate polynomial ring. It constructs both squarefree parts from the computed gcds and works over the number field of each irreducible factor. It checks all eleven degree pairs in (45) and (52). In the degree-ten field it tests both square divisibilities.

For (46), the program clears denominators and strips the unit factors by repeated gcds. For (47)–(48), it divides in the polynomial ring over the Gaussian rationals and checks that the three norms have integer coefficients. Their gcd has degree zero. These calculations use the same versions of FLINT and SymPy as the other checks.

## 6. File checks

Run all eleven checks and the archive manifest as described in README.md. Compare the English and Japanese arguments as well as the displayed formulas. For a fresh build distinguish agreement of the raw TeX output from agreement of the distributed page images and text.
