# GST v3.137 · Guide to the proofs

This guide follows the equation numbers in the English preprint and the Japanese proof. The six references are numbered as in the paper. The checks use the cited results as hypotheses. The optional predecessor check locates specific statements and compares the input files and inherited formulas.

## 1. Covering the double-root cases

Theorem 1 starts with the split degrees in (2) and the twelve signed orders of [6, Section 1]. A real binary quadratic with a repeated projective root has a real root. This includes the point at infinity. By [6], any such configuration has exactly six real marks and exactly one repeated split root.

Read (3) in pairs. Reversing the order, applying the label permutation and choosing the initial sign gives an involution on the twelve words. The six representatives have different pole choices. When reading past the old seam, reverse the case because the form degree is odd. The four simple poles leave a finite double mark. If its block sum vanishes, it contributes twice to the divisor in (5) and twice to the count in (7).

For each of the 165 contrasts, a hidden monic quadratic is positive on the real axis. Only finite invisible real roots affect the sign of the divisor. When the pole is invisible, the degree may drop. In (12) the case of zero leading coefficient gives the sign directly from the next coefficient. For the word AGkNbM at K, row 61 has two sign changes and degree bound two, so (11) applies.

## 2. The six integer identities

| Certificate | Strict weights | Equation weights | Square weights | Coefficients |
| --- | ---: | ---: | ---: | ---: |
| Five cubics, (15) | 897 | 2,255 | 58 | 3,216 |
| One quartic, (18) | 322 | 1,421 | 0 | 1,764 |
| Total | 1,219 | 3,676 | 58 | 4,980 |

Each identity contains a positive sum of strict terms. Equation multipliers can have either sign. A square term is nonnegative and can vanish without affecting the contradiction. The standard checks sum the original columns with the recorded integer weights. The dense check regenerates the polynomials from the signs and series. The separate FLINT calculation in `audit/weights137.py` reuses the basic tests, forms the products and squares again, and evaluates the six sums.

For AGkbMi place I at infinity and A at zero. Form the quotient by long division through the coefficient of degree five in the original form. The second calculation uses (6). Division by a factor with coefficients 1, s, p updates entry j by subtracting both s times the updated entry j − 1 and p times the updated entry j − 2. This checks all 84 strict tests and 20 equations at weight four.

The only selected strict tests at weight four have indices 32 and 33, counting from zero. Both are in (17). For row 61, F, I, K and O are invisible. The finite divisor FKO has degree five. The two leading quotient entries vanish at the invisible double pole. The remaining polynomial has degree at most two. With T and E the first two elementary sums of FKO, its constant coefficient is

$$
a_4=Y_{61}-T V_{61}+(T^2-E)U_{61}.
$$

The two tests are this coefficient at A and the value at G after adding the linear and quadratic terms. The audit reconstructs both directly. There are 19 selected weight-four equations in (18), out of 20 available. Their multipliers and the lower-weight multipliers are checked in the original variables.

Pairwise coprimality now gives nineteen distinct projective roots. The real count is odd. Reference [3] rules out real roots of F, and the last part of the proof of [4, Theorem 1] would force an even count of six if H or J had a real root. The lower bound of five nonreal pairs in [4] leaves the possible real counts 5, 7 and 9. Existence remains open.

## 3. Necessary equations at length three

The complex argument uses the split degrees and the scale algebra in [1]. All computations in that algebra hold for a cubic with multiple roots. Its nonzero constant term makes the scale invertible. Normalize the common endpoint value to 5. The coefficients of X in p and Y in q are nonzero by (22), so (23) works even at a fixed parameter of 1/2.

Take the monic remainders in (25) before evaluating at 0 and 1. In (27) the constant row cancels. The affine annihilators have dimension three by [1, Lemma 1], giving the rank bound (28). Equations (30) and (31) use proportional cubic coefficient vectors and allow zero vectors. The ten quotients in (32) divide only by factors invertible at a solution. Their reflections and the six scalar equations give the 26 input polynomials.

In the direct check the evaluation in the form variable precedes interpolation in the scale after taking each required remainder. Six input tuples give 156 comparisons. This is a check at specific values. The symbolic computation supplies the polynomials used throughout the elimination.

## 4. Why the degree decreases

Write the new X as $(X+w)/u^3$ with $w=-2u^2-u$. When expanding a term $u^{e_0}X^m$, select $u^{-3}X$ exactly $h$ times and $-u^{-2}$ exactly $t$ times. The other $m-h-t$ choices are $-2u^{-1}$. The result has X exponent $h$, u exponent $e_0-m-2h-t$ and coefficient

$$
\binom{m}{h}\binom{m-h}{t}(-2)^{m-h-t}(-1)^t.
$$

Combine like terms before taking maxima. The main program expands the base polynomials. The calculation in `audit/shift137.py` transforms each full row, including its multiplier, with a common clearing factor of $u^{27}$. For multiplier $X^aY^b$, each lower exponent $c<a$ with the same b is already present. Subtract the reduced row for c times

$$
\binom{a}{c}w^{a-c}u^{-3(a-c)}.
$$

Each division after clearing is exact. The resulting row is the transformed base row times $u^{-3a}X^aY^b$. The audit checks that equality for all 55 rows in each variable. It then removes the contribution of the clearing factor and applies the column exponents in (35). The row maxima sum to −63, and the column correction is 495 − 16 = 479. This gives 416 in each variable.

Return to the original matrix before dividing columns in (38). Each variable contributes four copies of the degree-eleven factor. At its zeros, moving the factors to the evaluation vector preserves the entry 1. The bound 372 and the necessary determinant equation therefore apply even where column factors vanish.

## 5. Slices and the exceptional parameter

The main computation interpolates each slice on 417 integer nodes and checks one extra value. The separate calculation in `audit/grid137.py` reads the same 26 polynomials and builds the matrix by shifting monomial indices. It uses 417 distinct reduced nonintegral fractions $a/b$ in $(-1,1)$ for each slice. If the original row degree bound in v is d, multiplying that row by $b^d$ clears its denominator. The sum of the row bounds is 852. The integer determinant must therefore equal

$$
\sum_j c_j a^j b^{852-j},
$$

where the $c_j$ are the stored coefficients of the slice. Since each side before clearing represents a polynomial in v of degree at most 416, equality at all 417 nodes proves the entire slice identity.

Divide both slices exactly by the primitive polynomial on the right of (40). The two cofactors have degree 330. Both degrees are preserved modulo 1,000,000,007. A polynomial Bézout identity for their reductions gives 1. A common nonconstant primitive divisor over the integers would retain its degree and divide both reductions. This proves that (40) gives the full primitive gcd.

At $u=2$ and $v=1/2$, delete the three zero columns and rows 46, 47 and 50 in zero-based order. The remaining row bounds sum to 793. The integer determinant after clearing is nonzero. Undoing the factor $2^{793}$ gives residues 894471 modulo 1,000,003 and 614447 modulo 1,000,033. The removed rows have maximum exponent zero and only the removed column $XY^8$ changes the u correction. This gives 413 before division and 369 afterwards.

## 6. Counting directions over one pair

Corollary 1 counts directions supporting a length-three fiber. Nullity k at a root forces multiplicity at least k by constant row operations. Both reduced matrices keep the unscaled monomials of degree at most seven. Evaluations at up to eight distinct points are independent on that space by products of separating linear forms.

Thus a simple root permits at most one direction. Each endpoint value admitting eight or more directions uses at least eight units of determinant degree. There are at most 46 such values with the other parameter fixed. The bound 372 counts possible endpoint values. Realizability and the exclusion of length three on the nonconstant branch remain open.
