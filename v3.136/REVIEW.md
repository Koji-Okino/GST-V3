# GST v3.136 · Guide to the proofs

## 1. Six real marks

Start with (2) and the 24 orders of [4, (16)]. The input list records each distinct real split point once. Multiplicity matters when forming the divisor of a contrast. Each of the twelve orders with eight real marks must be excluded. The twelve with six marks are candidates. Their existence remains open.

For the first eleven orders, check (3) in three parts. The strict weights are nonnegative with at least one positive weight. The equation weights have no sign restriction. Each additional term is a positive linear test times a square with a nonnegative weight. The first sum remains strictly positive if the squares vanish. Counting the coefficients gives 476 per identity.

The last order has G at infinity and K at zero. Crossing the seam changes case and gives kImBiaL. Include both copies of L in the finite invisible divisor whenever its block sum is zero. At the invisible simple pole the finite divisor has degree 8 − e. Multiplication of the two reversed series gives (5), including the possibility of a vanishing leading coefficient. There are four free degree-eight coefficients. The three weights have 15, 9 and 4 variables, respectively.

| Pole | Words | Strict tests | Equations | Squares | Coefficients | Nonzero weights |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Double | 11 | 12,336 | 3,840 | 365 | 5,236 | 5,173 |
| Simple | 1 | 1,932 | 683 | 0 | 819 | 819 |
| Total | 12 | 14,268 | 4,523 | 365 | 6,055 | 5,992 |

Compare the sparse and dense columns before summing. The supplementary weight test changes one nonzero weight at a time. The six reflection pairs use representative 2. Five pairwise coprime linear splits and the double split account for all six marks.

## 2. Conditional reconstruction

All row indices in Section 2 start at zero. In (7) cancel BFIJKLNO before comparing coefficients. Positivity of d and the disjoint intervals for m and n determine the ordered roots. The two new rows have indices 59 and 91. Check the signs at the five finite marks and the three forced intervals in (9).

After cancelling the common factors from the second product identity, (10) gives the line through the two values of f at g and b. Its positive intercept and its value at a give (11). At the two roots of N, the four block sums in rows 13, 61, 12 and 59 give the divisibility by N. Coprimality justifies the cancellation there.

Use (12) and (13) to reconstruct I and J. In (14), the coefficient of c at g is nonzero, and the sole nonreal conjugate pair determines L. Check the column order and the sign of S in the seven root sum equations. The determinant is one. The four contrasts for the differences have determinant one as well. This gives uniqueness conditional on existence for the H order and its reflection.

## 3. The two determinant identities

The algebra in (19) retains the full ideal. The open factors and the factors in (20) are units. The entries in the first column after the column operation vanish in this algebra, so both determinants vanish there before reducedness has been established.

The ninth row in (22) counts from one. Its replacement uses the divisor RK. The main computation interpolates each determinant on an integer rectangle, divides exactly and checks the inverse substitution in (25). The additional calculation uses the coefficients at z = −1, 0 and 1 to build the rows, then applies Bareiss elimination in the polynomial ring in w.

For the first determinant the check compares twice the determinant with the factor in (24) times E + (t − w)C, using the tables for the three symmetric polynomials. The second uses Y directly. The degree bounds in t are 158 and 154, including the right sides. Equality in the polynomial ring in w at 159 and 155 distinct t values therefore proves both identities over the integers.

## 4. Eliminating the sum

The Sylvester adjugate puts each resultant in the ideal of the input polynomials. The row shifts give the degree bounds 3,035 and 2,950. The main calculation interpolates at consecutive positive integers and computes the gcd directly.

For the second calculation let D denote the proposed primitive product in (29) of degree 730. At each negative node divide the integer resultant by D evaluated there. Check that the denominator is nonzero and the division exact. For degree bound N, use Newton differences on N − 730 + 1 values to construct an integral cofactor of degree at most N − 730. The product agrees at all N + 1 nodes, including the 730 not used to interpolate the cofactor. This proves each product identity. The two cofactors have degrees 2,061 and 2,084. Both degrees survive reduction modulo 1,000,000,007, where the gcd is one. A common nonconstant primitive factor over the integers would retain its degree too. Thus D is the full primitive gcd. Four direct integer Sylvester determinants check two additional nodes for each resultant.

For (31), exact division over each number field gives one inequality on gcd degree. The modular computation gives the reverse inequality by Sylvester rank. Check all leading coefficients used as divisors, including those in a split quotient. In the three nonempty cases (33) leaves only the forbidden factors P, Q, Q. Absence of a complex point above the exceptional product makes that product a unit. Thus (34) holds in the algebra itself.

## 5. A single field of degree 262

Use (35) to bound the gcd degree in characteristic zero. Squarefreeness of Psi separates the product values, and the linear gcd fixes the sum in each nonzero component. The two roots of the ordered quadratic are distinct. The fixed-pair length theorem [3, Theorem 2] then bounds the dimension by 262, counting nilpotents.

At (38) the Jacobian determinant has coefficient 1,176 on the basis element 1. Correct all four coordinates in (40), including t. The computations through the seventh power of 2,287 illustrate the induction. The proof uses compatible lifts of every order. If an integral expression vanishes after tensoring with the rationals, a fixed nonzero integer kills its class before tensoring. Freeness of the lifted modules forces the original residue to vanish.

A primitive relation in t therefore has degree at least 262. Equality with the upper bound gives a basis of powers. The minimal relation retains its degree and has irreducible reduction, so the algebra is a field. Reflection exchanges t and w. Each generates the full field. The sum and the product separately distinguish the 131 reflection pairs.

## 6. Excluding constant auxiliary polynomials at length three

The 262 points parametrized by (19) still have to satisfy (49). The length bound is from [1, Theorem 4], and [2, (25) and (48)] supplies the rank test and recovery. In (45) the degree-three terms in r give no quadratic coefficient in the form variable after division. The symbolic calculation verifies this and checks that the recovered point has vanishing linear coefficient.

Take the monic remainders before evaluating at either endpoint. Check the constant row cancellation before dividing by r in (48). Columns in (50) start at zero. Arithmetic takes place in the field before extraction of the coefficient of 1. The symbolic construction and evaluation at six scales both give 852 for the minor. The lifting argument forces the minor to be nonzero in the rational algebra. Since this algebra is a field, the minor is nonzero under all 262 complex embeddings. This excludes length three on the constant branch, including nonreduced scale fibers. The nonconstant branch remains open.
