# GST v3.133 · Verification notes

These notes identify the inputs and checks for the three theorems. The checks were performed during preparation of the preprint. They share some inputs and software. Independent mathematical review remains outstanding.

## 1. The split F and the real orders

* Check the profile and full within-block multiplicities in [2, Section 1]. The 48 odd orders reduced to 14 representatives in [1, Section 7] cover real roots of odd multiplicity. F is absent from all 14. The singleton labels form an invariant pair. In particular the exclusion of a simple root of F applies even when there is no double.
* Check the use of [4, Theorem 1] and the 73 words of [5, (28)]. The prior pair of double poles in [2, (28)] motivates the new treatment of simple poles. A simple pole admits four shared degree-eight variables. Only a double pole gives a common sum.
* Recompute the signs at the cut, including the reversal at positive infinity, the second root of a quadratic with a simple pole, and any invisible double. In (7) the finite invisible product has degree 8-e, and saturation forces the leading coefficient to be nonzero.
* For (9) use only finite endpoints on the side being tested. For (10)–(12) both poles must be visible when comparing residual roots. In (12) distinguish the strict same-side case, opposite sides and the case with no forced gaps. A root may coincide with an invisible mark.
* Verify the 21 integer identities, including positive weight on a strict test in every identity. Compare the sparse and dense reconstructions. There are 2039 strict, 2474 equality and five weak multipliers. The maximum absolute value is 19412516628927963471592663029767492.
* Reconstruct the 52 orders and the six remaining pairs under reversal and (12)(34). The four words with ten marks have doubled L or N in the chosen representatives. The invariant conclusion is membership of label 5 in the doubled block. No construction of a realization is claimed.

## 2. The fixed pair of ratios

* Check the open locus, the reconstruction and uniqueness in [3, Theorem 3], [4, Theorem 2 and (53)] and [5, (29)–(35)]. At no stage is an octic assumed to keep its degree after specialization.
* Check that the involution reverses all eleven columns, that (25) lists omitted columns, and that every removed factor is a unit. Reconstruct the symmetric forms and verify the interpolation bounds 5184 and 5264 by the Sylvester row shifts.
* Verify the integer projections of degrees 4965 and 5096, and the full degree-1116 product in (31). In particular do not discard the remaining exceptional factor of degree 44 counted with multiplicity.
* In (33)–(34) check the two forbidden values of s, exact divisibilities and the use of the third minor for the degree-nine factor. The finite-field test at 1000003 enters the proof through preservation of both input s-degrees and of the degree of the exceptional polynomial. The degree of the final resultant can fall. The two-prime reconstruction in (37) serves as a separate check.
* Verify that eight coefficient conditions on nine independent rows give a nonzero polynomial of degree at most two. The bound counts directions, even for nonreduced scale fibers.

## 3. The 128 further units of multiplicity

* The torus system, isolation of required directions, mixed volume 860 and contribution 98 are from [3, Section 6]. The first perturbation and 28 units are from [5, Section 5]. Check that all 16 earlier points have M=0.
* Verify (42)–(45) with the derivatives taken before substitution. The old curves may meet the new curve at zero perturbation. At the fixed nonzero perturbation the four moving points have nonzero M. Test the rank-three minor and the weighted second derivative with the weights held constant. These four points have length two.
* In (46)–(49) eliminate the two new variables only at nonzero z. At the boundary use the lifted equations directly. Verify the reduced system, the relation to L, the two norm formulas, the gcd degrees and the simple roots used in (55). In particular check coprimality after extracting the bad factor from the sextic. Include the extra solution with v=-u for each root of the middle quadratic.
* Check (56) separately by the rational quotient. The two determinants (58) imply order two in (59) for each of the two additional points. The perturbation has a unit coefficient there. Each side contributes 56+4.
* Reflection does not preserve the perturbing term. In the reflected chart the new coefficient is z squared plus u squared times t squared. It is a unit at every selected boundary point. Inspect the annulus and the uniqueness of the auxiliary variables to rule out overlaps. Only isolated zeros in the torus at nonzero perturbation are counted.
* Verify that the two perturbations keep all the contributions in a single system. The 156 units off the excluded hypersurface are separate from the original balls and from the 98 on that hypersurface. The orbit and length bounds use the fixed-point exclusion of [3].

## 4. Integrity and reproduction

Compare the archive with the standalone English PDF, then use README.md to replay all ten logs and check the cited archives. Report text, pixel and raw binary comparisons separately. Confirm that the 64 numbered displays and all inventory entries agree in the English and Japanese documents, and that the six references and the metadata in ZENODO.md agree with the paper.

## 5. Additional checks

* Applying the reflection twice to a signed word returns that word. Among the 73 input words there are 13 pairs with both members in the list. The other 47 have partners outside that list. For the 52 survivors there are six such pairs. The partners of the other 40 survivors lie outside the selected list. The bound of 46 uses the six disjoint pairs.
* The two order verifiers use different coordinate indexing. After aligning these indices, the corresponding lists have 8,383 strict tests, 3,210 equalities and 155 weak tests across the 21 certificates. The counts 2,039, 2,474 and five in the paper refer to tests with nonzero multipliers. Increasing the first strict multiplier by one leaves its sign and the gcd of the weights unchanged in each case.
* For each of (28), compare interpolation on the two sets of consecutive integers from 7 to 7+N and from −7 down to −7−N. The second calculation uses divided differences in the variable −7−d. Its coefficient of the j-th falling factorial is the j-th forward difference at zero divided by j factorial. Both input degrees are checked at every node. Evaluations at 7 and 6421 check the second reconstruction. Direct Sylvester determinants give a further check at −7 and 7.
* In (56), splitting by the three factors of (50) gives dimensions 22, 24 and 24. Quotienting further by the multiplier or its square gives dimensions 6, 8 and 0 in both cases. Subtraction gives ranks 16, 16 and 24. Each group in local133.log lists the full calculation followed by the M and B cases, retaining the original Jacobian in all three. The 56 simple points consist of 30 on M=0 and 26 on B=0.
* In (59), write elements of the quadratic field as rational pairs in the basis 1, ξ. Differentiating the first six equations gives twelve rational linear equations. They give λ′(0) = 64ξ + 32 with norm −1024, in agreement with the ratio of the two determinants.
