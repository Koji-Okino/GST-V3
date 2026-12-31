# Verification notes · GST v3.128 preprint

These notes record checks during preparation. The earlier theorems cited in the paper are inputs. The calculations and document checks do not constitute independent scientific review.

## 1. Gap inequalities

For each double pole use only contrasts visible there. Vanishing forms prescribe all invisible factors, with multiplicities. The sign test records the range of each residual sum while keeping the same five absent conjugate sums and one common sum for all contrasts in this chart. The admissible residual sums are otherwise independent. This distinction matters for the sufficiency statement.

The 90 oriented rays generate 1,472 nonzero patterns. The direct integer enumeration in controls128.py returns the same set of 736 representatives up to sign. Completeness follows from the cone argument in the paper. A finite search box by itself gives only a lower bound.

The second calculation in strict128.py uses cofactors to find 45 intersection lines. Every primitive generator has coordinates of absolute value at most two. In a closed sign cone choose a basis of its span from its extreme rays, oriented into the cone. The sum of these at most four primitive vectors represents the original pattern. Any required strict sign occurs on at least one basis vector, since otherwise the form would vanish on the span. Thus a box of radius eight suffices. The program enumerates this box and recovers 736 patterns up to overall sign.

Check both ends of the real line and the case change across the seam. A residual root may equal an invisible mark. The two unrestricted tails can absorb any required total. At the first pole of each pair there are eight effective equations and six common unknowns. Only nonconstant intervals contribute normals. In both IN cases the normal (1,1) gives the same geometric bound in different gap coordinates. At N there are six effective equations of rank six. The omission witnesses in (9) prove irredundancy separately within each order. No simultaneous realization in the two charts is claimed.

In the second calculation, signs are read from right to left. Exact substitution and strict Fourier–Motzkin elimination remove the six common unknowns. For orders 0, 1 and 22 the resulting systems contain 62, 69 and 100 strict inequalities at the first pole and 2, 2 and 3 at N. Each required row of (3) occurs directly. Every output row is a nonzero nonnegative rational combination of those rows and positive coordinate gaps. This proves equivalence on the open positive orthant in each chart.

## 2. The twelve tests

The inputs include the fiber-algebra statements of v3.126, Section 3. In tests128.py the two quotients are constructed over the integer polynomial ring. Reduce their difference by the endpoint relation. Apply the evaluations at 0 and 1 divided by r, followed by coefficient extraction in degrees two and three, to the three columns D, Q and tD. The three minors give the polynomials in (12). The linear identity among them bounds the degree of the auxiliary combination by two.

The same program reconstructs the determinant H by forming the remainders of v3.120 (7)–(10) before evaluation. It forms all twelve conditions without calling the main matrix builders. The final comparisons undo the factors removed in Sections 4 and 5 and check every coefficient, including the signs under interchange of the endpoints. This verifies the polynomial constructions. The earlier theorems about the scheme and fiber length are cited inputs.

## 3. Equal third coordinates

The normalization uses x ≠ y and u² ≠ v² from v3.127. Neither 1+u² nor 1+v² is used as a divisor. After constructing the tests, d is half the difference of u and v and P is the common value of p and q. These symbols are local to Section 4. The second generator in pq128.py changes from d to P after parity compression.

The rank argument uses the support of all 26 columns, including six columns retained in the determinants. Removing the six exceptional rows leaves 164 columns outside that set. Their evaluations include the constant 1. This proves the rank bound at every admissible point before either minor is chosen.

Exact integer interpolation used 1,104 and 1,108 evaluations and 17 and 13 additional checks. For consecutive nodes starting at a and ending at a+n, the Lagrange denominator at a+j is (-1)^(n-j) j! (n-j)!. The product tree evaluates the numerator with common denominator n!. The full coefficient arrays were regenerated with pq_full128.py. Both match the original calculation. The primitive gcd has degree 320.

For the ten terminal factors, reduction modulo 1,000,003 selects square systems. The proof uses the resulting rational combinations checked on every column after clearing denominators. In particular the degree-eight case uses a selected system of size 1,352 and checks all 1,520 columns. No equality of modular and rational ranks is assumed. The polynomial target in (15) must be nonzero by the open conditions.

## 4. Vanishing coefficients of the endpoint relation

The interchange of the endpoints is checked directly in the twelve tests. The extra evaluation used to bound rank requires D ≠ 0. The D = 0 branch is included explicitly among the eight terminal factors. Both conjugates of the square root of minus one are included. A norm can introduce extra roots. The final rank tests apply to the full system over each quotient and require no division by a possibly zero residue.

The coefficient bounds for the two minors use a unit-circle estimate and Hadamard's inequality. The two CRT products have 1,652 and 1,792 bits and exceed twice their respective bounds. Both signs of the square root are evaluated for each prime. There are 360,972 determinant evaluations for interpolation and 492 further evaluations. The C++ helper checks coefficient sizes and evaluates at the extra positive node. A separate determinant routine checks the negative node. Four additional integer block determinants of size 168 check the two norms at -2 and 4.

The supplementary program modular128.py takes the same input matrices and evaluates them with a modular matrix determinant routine over the primes 10009 and 65537. For each polynomial of degree bound n it uses the n+1 distinct nodes from −1 through −(n+1). For Gaussian entries it uses both roots of minus one. The 16,140 evaluations check the stored polynomials in those two fields. The integer reconstruction and the coefficient bounds above give the exact results.

## 5. Constant h

The letter t in Section 6 denotes p/x after coefficient extraction. The h here is the auxiliary polynomial of (11). The identities in (34) come from v3.125. In particular the nonvanishing of D is needed in (36). The proof does not divide by M or N. The three determinants lose only powers of z and nonzero constant factors. Their bidegrees give bounds 741 and 722 on the two resultants. Exact interpolation gives degrees 691 and 668 with gcd of degree 29. Each final basis is computed from all six original compressed equations. Both terminal cases contradict the hypotheses. The argument leaves the general constant branch open.

The second calculation in negative_check128.py starts from (11) and recovers the six polynomials by exact division. It expands the three determinants by subsets of columns and evaluates the 38 by 38 Sylvester determinants on negative integer nodes. Newton interpolation gives the same 692 and 669 coefficients, including any zeros, as the primary method. The two terminal bases are also computed with the F5B algorithm in SymPy. The two calculations share arithmetic libraries.

## 6. Documents and reproducibility

All 42 numbered displays are compared exactly between paper.tex and PROOF_ja.md and checked against a fixed digest of their contents. The metadata checks include the title, abstract, keywords, four references, dates and DOI. A separate check computes the three reflections from the signed words and compares the previous two tables. The optional preceding-package comparison checks all eight unchanged files, including five code files, two data files and cubics122.log.

The TeX builds and the PDF distributed through the file service have separate digests. The distributed copy contains provenance metadata. Page checks cover extracted text and the RGB renderings at 100 and 200 dpi. A successful visual comparison alone establishes no byte match to the archived TeX build. See README.md for both modes.
