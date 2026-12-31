# GST v3.123 · Verification notes and review checklist

23 December 2026  
DOI 10.5281/zenodo.25530280

These notes record checks by the drafting side. The previous input is the v3.122 distribution with SHA-256 7d50f4d6f340fef4e79e2f10c3842ac6f25f61045236529c2862fe2ba3a2b43e. No earlier review is superseded.

## Revision history

Review 138 identified a counting error in display (19) of draft 01. The seed length stays n. Fixing the first position leaves n+1 slots for one label and n for the other. Equivalently, choose two different gaps in either order or a single gap with either ordering. The count is 48,120. The old expression gives 60,328. Both proofs now agree with the original enumerator. The new mutation restores the wrong expression in both proofs simultaneously. The two final formulas in (40) are explicitly conditional on the exceptional case. No certificate, seed, survivor list or theorem bound changed.

The two optional checks in README.md reproduce the projected deletions and the full sequences in (53), respectively. They share input data and parts of the original implementation. Neither rederives the starting cycle from v3.118. Review 138 concerns draft 01. Addendum 01 to review 138 confirmed the correction in draft 02. It reproduced the three projected deletions and the full sequences modulo 101 and reconstructed the nineteen equations from [2]. The starting cycle, simultaneous choice of general cuts and the general length argument were read without independent rederivation. The checklist below identifies the arguments and computations to examine. It does not certify independent verification.

The addendum found different line breaks on pages 10 and 15 across TeX environments. The final source specifies the break within “equalities” and keeps “quadratic” together in the corollary. With the running header excluded, the final PDF agrees with draft 01 at 100 and 200 dpi on all pages except 7 and 13, where the enumeration and the exceptional-case explanation changed. All 65 displays agree with draft 02. See README.md for the format setup.

## 1. Six exclusions, equations (1)–(18)

Derive the invisible divisor and both root identities from the block conditions at full multiplicity. Check the continuous lift, the sign at the seam, the reversal at old B and the order of the positive arc in x. Verify the contrast table and every gap directly. The sixth word puts H before B and uses BG for the U gap. No common ordering of B and H is assumed. Distinguish an invisible mark inside a forced interval from an endpoint of that interval.

Check the fourth power of j/h in (9). For HNO, j is a squared modulus. Reconstruct the seven equal products before dividing, the bound on n, both bounds in (16), and cancellation of F and N at each pole. At O the contribution from K is zero. Check strictness of both sides of the final contradiction. The conclusion concerns distinct complex projective roots of the real problem. It gives no assertion of seventeen real roots.

## 2. Two doubles, equations (19)–(30)

Rebuild the fourteen seed representatives, count the full 48,120 insertions and check 891, 807, 644 and 450. Check why deleting a visible double cannot increase the mismatch count. In the linear tests a forgotten double can contribute through a hidden sum. The new logarithmic tests use the full words with exactly two doubles.

Reconstruct the 250 one-pair certificates, including the 44 same-letter slot pairs, and the page 8 example. Verify the upper and lower comparisons on the two directed arcs, including unbounded endpoints. Check that the lift of each mark stays fixed across all pairs. Rebuild the 49 shared identities and the 43 weighted arithmetic-geometric mean identities. The 136 occurrences of the latter weak rows cannot replace the strict-weight condition. Then reconstruct the 25 bilinear identities, including the weak side when a root sum vanishes. Compare the coefficient vectors to the supplied weights, independently of the two archived reconstructions.

The total is 367 identities, 10,155 nonzero weights, maximum magnitude 1,520,858,592,354,339. Check the remaining 83 records in six rows and sixteen double pairs. Row 2 is closed under reflection and has three invariant signed orders. Invariance of an order is compatible with freeness on normalized points. There is no claim that these tests are exhaustive over all possible inequalities.

## 3. Length-three fibers, equations (31)–(47)

Distinguish a polynomial identity from equality in the cubic algebra. Check the endpoint involution, (37), the simultaneous vanishing argument including constant polynomials, and why no unit assumption on h occurs before its proof. Rebuild the four rational equations in each of the ten cases. Check all numerator and denominator removals and the residual symmetric direction. In particular, exclude (1,1) by I=L and verify that the remaining degree-two obstruction in (45) forces B=A in the last case. Verify the localization argument, the two exact cubics, the unit denominators in (46), the degree-two representatives of alpha and beta, (47), and the rank consequence on the specified open set. The existence of length three remains undecided.

## 4. Affine points and local lengths, equations (48)–(63)

Check the starting cycle of v3.118 Section 4. It retains the closure before coprimality and uses the two special cuts. Do not replace those cuts at the five points by equations equivalent only on the coprime open set. Derive all nineteen equations in the specified order. Check lambda, H(0)J(1), the rational ranks in (51), the linear slice, the recurrence for truncated algebras and both lists in (53). Characteristic 101 gives a bound on the dimensions in characteristic zero. Equality of local lengths across characteristics is not assumed.

Check openness and simultaneous compatibility of the three general cuts. Verify that prefixes are proper locally and the removals at infinity are disjoint. Verify the two integer arrays in jets123.py, the order-seven containment, the ranks 8, 18, 29, 40 and the Smith orders. Check all three inequalities on every generator of (57). Check the positive parts of the successive differences, the normalized volumes 32, 8, 6 and the length inequality (60). The improvement uses lower bounds for the selected intersection. It does not assert that the nineteen-equation quotient at either point has length 46.

Check the affine subtraction 97, then evenness. The improvement in the normalized bound is 98. B remains 15,287.

## 5. Separation and distribution

For arbitrary complex normals, pass to the rational span of the integer points before taking a primitive normal. Check nonvanishing modulo the chosen prime, coverage by at most 518,563,984 kernels, and the quotient of size p to the fifth power. Verify trial division and both strictness conventions in (65). This is a point-separation statement.

Check 22 inherited files, 20 recorded replay outputs, 37 rejected mutations, 15 checks after restoration, 65 matched displays, 22 pages, six sections, five theorems and one corollary. The TeX runs used pdfTeX 1.40.26. See README.md for strict and visual reproduction. The two clean builds agree byte for byte. The distributed file was reserialized on storage. Each of the 22 pages agrees in extracted text and in RGB pixels at both 100 and 200 dpi with both builds.

* TeX PDF SHA-256 eca58eb41a7f451ad407c7c5e5192941168015c7ab20c66f90246a739750896e
* Distributed PDF SHA-256 2693ea81e7b4e07702574209806237b65281289b3f4ddd4c547a1a49cdc289d8

## Development and limits

The first gap checker imposed the wrong B,H ordering on the last HJO word. Its replacement checks only the two common subsequences and the actual gaps. An early exploratory script used an obsolete module reference. A floating-point support search also produced an inaccurate rational reconstruction, which was discarded. Exact nullspace recovery and integer recombination were used for accepted identities. An exploratory bilinear search encountered an unexpected solver status. The archived bilinear certificates use the established two-pole row system with weak rows. The first sparse reconstruction traversed one equality block in the opposite order. Aligning the loop order fixed the check without changing the weights.

An initial two-equation endpoint elimination was interrupted. The completed calculation uses all four equations, handles zero numerators and checks denominator support. The TeX source needed a larger matrix column limit, a font substitution for the maximal ideal and line-breaking adjustments to the references. The clean builds follow those corrections.

Numerical searches have no logical role once the integer sums are verified. The package includes the certificates and deterministic checks. The argument relies on the earlier split classification, equations, finiteness and cycle deductions cited in the paper. A full reproof of all earlier results, an independent external review and a decision on the real existence problem are outstanding. Please distinguish fresh derivation, exact recomputation, replay, sampling and reading in the review and record failed or omitted checks separately.
