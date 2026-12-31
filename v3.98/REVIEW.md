# GST v3.98 · Proof and computation checklist

20 December 2026 · Koji Okino · SD Lab LLC  
DOI 10.5281/zenodo.25416775

## Results and dependencies

- Theorem 1. Under the degree-nine hypotheses of v3.96 and v3.97, the normalized coefficient field has transcendence degree at most one. Formula (23) defines a finite-to-one map to the real projective line. There is a separate finite rule for choosing an integer linear form.
- Theorem 2. Four integer certificates contradict two triangle inequalities and exclude two classes. The list decreases from 88 words in 24 classes to 80 in 22 classes.

The two proofs use the same 88-word input. Theorem 1 does not rely on the new exclusions. Neither proof establishes existence. The numbers 120 and 5 attached to the example on page 12 do not bound the fibers of the GST projection.

## Reproducing the two finite computations

Run each command from the extracted directory with assertions enabled. The first pair checks (22) on the same example by different constructions.

    python3 -B code/projection.py
    python3 -B code/trace_check.py

For f₁ = (t − 1)²(t + 2), f₂ = t² + 1 and f₃ = t − 1, differentiate P = f₁f₂f₃. After removing (t − 1)² from P′, the cubic 6t³ + 7t² + 5 has derivative 2t(9t + 7). Its two critical values are positive. Its only real zero lies between −2 and 1. The seven distinct roots of PP′ therefore give three real samples. Each of (0,+,−), (+,+,−), (0,+,0) occurs once, and the other 24 root counts vanish. The two unbounded intervals add (−,+,−) and (+,+,+).

The second program uses weighted power sums, sign variations of real-rooted characteristic polynomials and Sturm counts on gaps. Check the cases of a degree drop, coincident roots, a zero polynomial, no real roots of P and a linear P. There are 153 sign counts across seven nonconstant examples and a separate constant case. These checks illustrate the general argument on page 10. The four equations H_j for the GST set have not been computed.

For a standalone integer verification of (33)–(36), run

    python3 -B code/second.py

This verifier reads the input words and four records. It reconstructs incidences, strict comparisons, permitted placements and exponent balances without the first verifier or a numerical optimizer. The two programs can also be compared on all 954 changed records using the command below.

    python3 -B code/weight_tests.py

## Five arguments to derive separately

1. Starting from (4), derive injectivity of the derivation map. Check that the argument about orders applies even when the image of the parametrization is singular. Explain why the moving local coordinate τ = t − ξ contributes a regular term −δξ.
2. Derive (9) for all factors including multiple roots. Recover (13) directly from the split table, including which block has zero value. Recompute (14)–(17) and the sign counts without using the archived product lists.
3. Derive the simple-pole statements at the two singleton roots, then bound the sum of all possible negative residues outside the splits. Check the sign of the extra term at infinity and compare 18 with 9.
4. Starting from the transcendence degree bound, give a complete proof of finite fibers for the single constant θ in (23). The constant need not be transcendental over every coefficient field. Check the exceptional dependence argument and the integer construction separately.
5. Derive (30)–(31) for both ranks of the quadratic. Reconstruct all four integer cancellations and the coverage from the signed input. Check strictness for the two bounds of one half.

## Detailed checks

1. Compare the two input files with the v3.97 final output. Rebuild the split and residual degrees from (2). Check [1, (4), (6)] and the signs in the 88 words, particularly I and L in the 58 orders of type AGKB.
2. For (5)–(7), change local representatives at infinity and expand the determinant modulo the full factor h. Verify divisibility by h and h³, respectively. Check that the two-derivation determinant of homogeneous degree 34 is divisible by a form of degree 38.
3. Check (8) by computing the degrees 5 and 6 after cancellation. Verify the fraction field of every local ratio ring and its stability under ∇. If ∇τ has a pole of order ν, iterate the order drop ν + 1 and use a quotient of order one.
4. Confirm the three simple zeros and the polynomial bound on σ. The coordinate s = 1/t at infinity is distinct from this coefficient. Confirm that a common multiplier of the forms is killed by the monic normalization. Remove the gcd of the homogeneous entries and take the gcd of the two multipliers. Verify square divisibility in (9) after this reduction.
5. Check both moment degrees, the extra singleton factors and the cancellation modulo h squared in (11). In (13), account for the factor M on the middle line. If d = 0, use x distinct from y.
6. If d is nonzero, confirm the two negative endpoint values in (15). Check that the first two equations of (14) force AGKB. Confirm that N − O is a nonzero constant, and compare the signs in (17) at a and b.
7. For zero moments check (18) by Vandermonde independence, derive (19) and handle simple poles at all split types. At A and B take the other three indices to be 5, 3, 4 and check the cancellation 0 + 1 − 0 − 1.
8. Verify (20)–(21) over the algebraic closure. Check that the only negative contribution can come from simultaneous pairs 13 and 24. Each residual degree is two. Compare the local residue sum, at least 19 − 1, with the change of frame at infinity.
9. Verify the sign elimination in (22) and the determinant −4|c|² of the complex block, including branches of zero polynomials, real multiple roots, complex conjugate pairs and intervals reaching infinity. Confirm countable semialgebraic sets are finite by coordinate projection.
10. Prove transcendence by truncations and follow the field tower in (24). Check the five good rational specializations in (25), the finite fibers and the algebraicity of the remaining coefficients over the five coordinates.
11. For (26)–(27) check empty sets, existence of a vanishing polynomial on every successive plane image, the nonzero top coefficient for every q and the backward product bound. The actual four plane equations for the GST set have not been computed.
12. In (28)–(32), verify independence of lifts for the length ratios, nonvanishing at distinct marks, the real double-root case, the swapped indices and the shared evaluation variables of [2, (34)].
13. Reconstruct the saturated contrasts, all order comparisons including ties and all four-point placements. Check 282 mark, 103 residual and 94 two-root terms, 444 four-point and 5 derivative terms, 316 strict and 133 weak ordinary inequalities plus four extra weak hypotheses. Verify 22 comparisons and 39,842 assignments. Check 932 weight changes and 22 comparison reversals.
14. For (33)–(38), verify the multipliers 24635203, 1188966, 1063339464, 181479168 and the two pairs of strict bounds. Regenerate all seven tables. Check the disjoint sets {11,37,72,88} and {14,21,34,79}, the counts 54,10,10,2,2,2 and the 18 classes of four and four of two.
15. Check the eight core logs, the optional search and the second verification of the new records. Check the two language versions, 38 displays, 16 PDF pages, six bookmarks, four destinations, embedded fonts, metadata, two references, build digests and manifest. The standalone PDF should equal the copy in the ZIP.

## Comparing the release files

The 38 numbered displays, the inputs, the four integer certificates and all seven tables are unchanged from research draft 01. The preprint specifies the chart in (4), separates local notation in Section 2 and details the multiplicity argument for (9). Section 4 gives the full transformation of the three differential coefficients. Section 5 expands the sign and field arguments and includes the trace example. Section 6 states the sign convention and the cancellation test for overlapping arcs.

For a fresh check, use the two build commands in README.md. Compare the build digest with the two build rows in results/pdf_check.json and compare the standalone PDF with the distributed row. The manifest records the distributed file. The checks in documents.py include the counts for the original trace example and the four leading coefficients for the test curve.

## Scope of the evidence

README.md gives commands and the certificate format. Symbolic identities and finite checks support the arguments. The derivation, residue and projection proofs require mathematical review. A successful calculation alone does not validate them. Public DOI resolution, novelty, classification beyond the stated exclusions and the next reduction to finitely many realizations are outside these checks.
