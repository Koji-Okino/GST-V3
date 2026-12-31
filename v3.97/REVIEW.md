# GST v3.97 · Proof and computation checklist

20 December 2026 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25416757

## Scope

Assume the classification and recovery theorem of the only cited source, GST v3.96. Verify separately the finite fibers of (4), the impossibility of reflected I and L, and the eight word exclusions. In particular, a nonzero resultant at one point by itself would give no uniform finite-fiber statement. Sections 4–6 address that issue.

## Additional reproducibility checks

- In (9), centers.py computes the maximum entry degree of each row. Their sum is 53. The Sylvester determinants still use the original bound 61. Changing the padding can change the resultants by powers of the first leading coefficient.
- For (12), centers.py works first in the integer polynomial ring with D and Y independent. It replaces V by its cubic remainder modulo t²(t−1)² to preserve both endpoint values and derivatives. The discarded coefficient vanishes identically under (3). Membership in the required ideal powers can then be checked monomial by monomial. At q = Y = 0 the basis in powers of K leaves at most one minor with a linear part. These tests complement the local quotient and specialization arguments of Section 4.
- For the determinant in (20), projection.py and check_alt.py give 7588 in the actual degrees and 12151 in the padded degrees at τ = 0 modulo 65537. Equation (17) bounds total degree, so the coefficient of s^399 is independent of the base point. Substitution at τ = 0 precedes reduction. No reduction of an arbitrary real direction is needed.
- For (29), symmetry.py computes the monic gcd directly over Q. In symmetry_alt.py, integer interpolation uses an upper bound m₁n₂ + m₂n₁ for a resultant eliminating the second variable of inputs with bidegrees (m₁,n₁) and (m₂,n₂). After exact division by the claimed common factor, the cofactor degrees 170 and 266 are unchanged modulo 65537. Coprimality there rules out a further factor over Q.

The checklist below distinguishes mathematical arguments from the computations that support them.

## Priority derivations

1. Derive the two identities in (6) from v3.96, including the signs of both endpoint conditions. Explain why a common factor of degree less than two still suffices for the rank bound.
2. Verify the powers 2, 2, 2, 25 in (11) by local calculations. Recheck (13) when the final line contains a spurious intersection at a different z. Division only at the final point would be insufficient.
3. Derive the degree drop of 14 before using the modular data. Recalculate the degrees and constants in (18) and the gcd in (19). Verify why a nonzero constant at τ = 0 controls every projective direction in (20).
4. Starting only from L(t) = I(1 − t), derive reflection of the full realization and all four equations (26). Check that no positive specialization is lost in the eliminations. Verify the final contradiction in the real quadratic field.
5. Derive (34) at a conjugate pair and at a double real root, and reconstruct (35). Verify both integer sums and the strict order tests without using the numerical search.

## Detailed checklist

### Projection

1. Confirm the profile 110002122212122, the normalization in (2), the coefficient equation for Y in (3) and the determinant −19. Check the treatment of the point at infinity and the fact that x p q D Y is nonzero on actual realizations. Here v′ is a coordinate, distinct from the degree v.
2. Check the endpoint factors G and K in (5), the leading coefficients of P and R, and the cancellation of terms of degrees five and four required by (7). Verify f = m023, g = m012 and h = m123 using low degrees first.
3. Construct (9) in column order n1, n0, o1, o0, constant. Verify extension through D = 0 by the four remainder reductions and derive the degree bound 61. The first two rows scale by D, the next two by D⁵ and the last by D on an actual input. Check the example against v3.96 (18)–(22).
4. Check the resultant convention, the total-degree bound mn, and the local length bound for the determinant of multiplication. In particular, distinct points above one value of the parameter give additive contributions.
5. At x = p = 0 and x = D = 0 check that the three columns vanish to order at least two in t and that their constant row is in the square of the local maximal ideal. At q = Y = 0 verify both linear relations in (9), and that the first variations of the minors lie on a single line. At D = Y = 0 check all entries of the polynomial extension in (9) and the count 45 − 2 × 10 = 25.
6. Verify that the leading coefficient of the divisor in (11) permits specialization to every base point with direction d. Check the rational parametrizations of the four centers and the avoidance argument varying the direction first. Translation then gives (13), even at a zero of the divisor.
7. Check the full integer supports of sizes 3800, 5483, 4876 and all eight minimum deficits in (14). Verify that the two points on λ = 0 are distinct for generic r. At the first point compute the dimensions modulo the ideal in (16) and its product with the maximal ideal. At the second point count the eight surviving monomials. Verify 575 − 14 − 162 = 399.
8. Over the field of 65537 elements check the full leading z-coefficient 51760 and the squarefree product of degrees 1, 2, 3, 6. Verify the leading coefficient 27520 and constant 13055 for the powered product. Reproduce (18)–(19) with degree padding, in particular when the actual z-degree of E is smaller than 61. The samples run from 0 through 1403 inclusive.
9. Verify that the coefficient of s^399 in Q_g is independent of the base point over the rationals. Check lifting of the padded determinant and the degree 495159 in (20). Count distinct s above a repeated τ by the local bound. Verify the upper bound 11388657 before final testing and the branch check by recomputing the five coordinates. No realization is inferred from the quotient equations alone.

### Reflection

10. Use results/endpoints.tsv for the sign comparison. In AGKB both pairs are positive at 0,1. In BGKA both are negative. In the four other charts they have opposite signs. Check (21), the excluded second factor and the normalization after the permutation and reflection.
11. Check the centered rescaling, including the factor 2 in W(−1). Verify p q m ≠ 0, W(r) ≠ 0, ξ > 0 and η > 0 with η ≠ 1. Check the even polynomial C and the common linear quotient in (25). Re-derive M2 by evaluation at zero and M3 by reduction modulo I with KN a unit.
12. Verify exact division and nonzero divisors in (27)–(28), including S > 0. Confirm the two degrees 276 and 372, exponent 41 in (29), both positive η values in (30) and both monic gcds in (31). Check c = r at the last value of τ. The label symmetry of a word does not imply equality of its normalized factors.

### Integer certificates and archive

13. Check saturation, the half-turn convention and multiplicities in (32). For (33)–(35) use finite monic quadratics, the same lift at each shared index and the symmetry of the resultant magnitude. At input row 3 the coefficient vector of contrast 3 is (0,1,−1,0,0). Its invisible factors are A,H,I,J,O. Confirm all coefficients of the term with weight 234.
14. Reconstruct both sums including powers of two, any other primes, signs of inequality weights and the presence of strict terms. Counts are 144 + 71 + 48 = 263 equalities and 356 + 8 = 364 inequalities, of which 337 are strict. Verify the 25 comparisons and 23646 order assignments. Check the 627 weight changes and 25 reversals on both verifiers. Verify disjoint coverage of rows 3,9,44,78 and 16,22,68,71 of the v3.96 output, including order counts and the 24 representatives in (39).
15. Compare both inputs with regenerated GST v3.96 tables and reproduce all seven output tables. Verify the two source languages, 39 displays, 16 PDF pages, nine bookmarks, three links and embedded fonts. Compare the separate PDF with the archived PDF, check the two build logs and the page hashes, and check SHA256SUMS.txt and ZENODO.md. Check the build digest and the distributed digest separately. Compare the extracted text and the 100 dpi RGB pixels of all pages.

## Boundaries of the results

The programs verify the computational parts and can test a given rational vector. They do not establish completeness of the predecessor catalogue, solve the global existence problem, or enumerate every fiber. No claim of novelty or of a published DOI is needed for these proofs. See README.md for commands, dependencies and the record schema.
