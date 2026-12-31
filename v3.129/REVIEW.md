# Verification notes · GST v3.129 preprint

These checks were performed during preparation. They do not constitute independent scientific review. The five cited papers supply the geometric hypotheses and earlier theorems. Reference numbers follow the paper.

## 1. The real charts

The reciprocal identity (5) is also in [2, (52)] and [5, (28)]. Here it yields the order-specific conditions (4) through the row combinations (8)–(12). Both ends of the line enter the sign test. Invisible quadratic factors contribute even multiplicity. The linear residual of row 13 is visible at both poles in orders 0 and 1. Its second coordinate is the negative reciprocal of the first.

For positive C and D the bound in (10) uses the same positive u in both factors. In (13) the exact test for a nonnegative product t is 19−t > 0 and (19−t)² > 192. In particular 36/7 < 19−8√3 < 17/3 separates the two order-0 witnesses. Each witness meets [1, (3)] and the companion test for that order. These examples establish irredundancy within the stated tests. All three orders up to reflection pass at equal gaps. Realizability remains open.

## 2. The scale algebra

Lemma 1 uses the cubic fiber algebra and [2, Theorem 2], which guarantees that at least one quartic is a nonzero polynomial. The adjugate argument for H works over the entire algebra. The degree bound and divisibility of Θ imply the polynomial identity Θ = 0 even for repeated roots.

The main construction in construct129.py uses monic remainders and determinants. The second calculation in general129.py reduces powers by the two quadratic recurrences, evaluates (17) at 0, 1 and −1, and takes derivatives at removable zeros. The resulting polynomials are checked against both original numerators. Evaluation at r = 0, 1, −1, 2 recovers the coefficients of the cubics. All twelve tests agree over the integer polynomial ring modulo the endpoint relation, before any special ratios are imposed. Interchange fixes the first six and negates the last six.

## 3. The two constant terms

The factors B, C and D of [2, (18)] acquire a factor p in (20), and their reflections acquire q. In (21) the extra row after division by r is polynomial on the corresponding exceptional locus. The unit r acts invertibly even on a nonreduced fiber. Lemma 1 bounds the rank in (22). The first case and its reflection justify the use of z+1 and v+1 in the other three cases. The factorizations of K in (28) justify the remaining extra units. In (30)–(31) the symbols A, B, U, V and H are local. The nine final resultants in v are interpolated over the rationals with a degree check at every node.

## 4. The order-four ratio

The seven independent conditions of (36) are established over the rational function field. The augmented minors of size 85 vanish identically. This extends the rank bound to specializations where a displayed denominator is zero. At a solution the target T would raise rank by one.

The two reconstructions share the polynomial matrix, minor selection and stored integer arrays. The following checks use distinct evaluation and interpolation procedures.

* full129.py and full129.cpp use respectively 87 and 93 primes below 2²⁸. For each prime two extra evaluations check the interpolant. The evaluation at −11 uses python-flint.
* exact129.py uses 1,661 and 1,655 direct integer determinant evaluations, centered at zero. Each forward difference of order k at the initial node is divided exactly by k! before conversion to the power basis. All coefficients agree with the stored arrays.
* extra129.py compares direct modular determinants with the two arrays at all nodes from 0 to L for each of the primes 1,000,000,007 and 1,000,000,009. Both exceed 2²⁸. All 6,632 comparisons agree.

The primitive gcd has degree 502. In terminal129.py the ten identities are checked over the integers after changing variables and clearing denominators. In quotient129.py the gcd is factored and the identities are solved again over the rationals using the original variable. Modular pivots only select the square systems. Both calculations check every column, including 455 columns in the degree-five case with 415 selected rows.

## 5. Constant h

In (43), D = PQδ is nonzero. The terms −PS and −QS in (45) follow from A = −PS/D and B = −QS/(Dz). The check in constant129.py keeps R variable. The derivative identity U′ = C′ − P² rules out an identically zero F. In (48), tw differs from one by [4, (17)]. The terminal basis for R = −1 forces P = Q = 0.

Theorem 4 counts directions for a fixed triple of ratios. The general length bound remains three. The existence of a length-three fiber, including the general constant case, remains open. The paper gives no new global length or orbit bound.
