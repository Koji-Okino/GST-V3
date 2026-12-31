# GST v3.103 · Proof review and release notes

Review record 118 concerns the first research draft. It reported no findings and included two mathematical clarifications. The release incorporates them in the English and Japanese texts. The registration text is unchanged. The record is internal to the preparation of the manuscript and does not constitute external peer review.

## Revisions after record 118

- At (15) the second-order calculation gives the positive sign directly. At (21) the degree argument for module-valued rows includes the two fixed affine marks and infinity. The completed ring at (23) is taken at the rational point after base change.
- Theorem 2 states the nonzero-pair hypothesis and the bound when one split is double. The explanation of (27) now identifies the primitive tensor product.
- Section 4 spells out the endpoint signs and the normalization under reflection. The additional enumeration in sign_check.py uses the words without importing h_support.py, n_support.py or assignments.py. The H and N records agree with the archived tables, including the row labels. This comparison checks the enumeration, while the deductions for each surviving branch are in the proof.
- Theorem 4 makes the two interchangeable pairs of tests explicit. In the open model one can retain either pair and omit the other. This gives a 15-equation presentation. No minimality is claimed. The degree estimates and the count of five residuals in (79) use all 17 equations.
- In (69) write iota for the coordinate involution. The identity in the polynomial ring is iota(d_g) + d_q = (1-a)u. The extra term vanishes on the model. The proof and poles.py both distinguish the polynomial identity from its restriction.
- At (74), full column rank modulo 101 gives an integer maximal minor not divisible by 101. This certifies full rank in characteristic zero. No reconstruction by the Chinese remainder theorem is needed. The check at 107 gives a second certificate. The rank 1,285 at 103 concerns that reduction alone.
- The curve count follows from (77). The proof also treats the common zero of the two pencil coordinates and the conjugation invariance needed in (83).

The five theorems retain the original numbering. The 83 numbered displays, both sign tables, the 48 words and the 14 classes are unchanged. The numerical tests check selected identities, examples, enumerations and the rank certificate. They cannot decide the mathematical arguments in their entirety.

## Input identification

| First research draft | Bytes | SHA-256 |
|---|---:|---|
| ZIP | 388003 | ef146e7dfba78cfb4ea20d841a734c04e4f649b54eff5a51ac105bf1b138867e |
| Distribution PDF | 337914 | 240062ecb106106c53270e72f66af9c97dfc64cc69ff275d1688c7c3469f3cda |
| Typeset PDF | 285689 | 60c4ff2d40cfbd4dcf002ced38467b3d33009a8377c56422eff36b5898a213e0 |

The first draft was rebuilt in two clean directories. Both outputs matched the typeset digest above. All 36 pages matched the draft distribution in extracted text and RGB rendering at 100 dpi. README.md records the corresponding **release** digests.

## Lifting and local rings

1. For (1)–(9), compare the normalizations with v3.101 and v3.102. Keep the fifth entry fixed at zero and distinguish the degree-19 binary product from its degree-18 affine representative.
2. For (10)–(12), differentiate a lift only to the known order. Check that the initial tangent is nonzero and spans the kernel at rank 15. Test both implications, including the left-kernel argument in characteristic zero.
3. Check the three factors of each split in the augmented determinant before division, the reciprocal chart, and the extra hypothesis for the sextic criterion. For (13)–(16) check ordinary coefficients, both signs and the order loss when the determinant row starts late.
4. Reconstruct both examples (17)–(20) from their directions and fixed leading columns. Direct division and the incidence recurrence should give failures at orders three and four. Only the second example has a discrepancy between the sextic and octic tests. The extra condition on W is essential to this argument for general incidence systems. Both have a sextic at the base point.
5. For (21)–(25) compare tangent functors for arbitrary finite modules over the Artin base. Check the transpose in each represented module, the four redundant columns and the completed local normal forms. The identity blocks have sizes 36 and 18.

## Root motion

6. For (26)–(27) check the two bounds on the pole divisor of the projective derivation, including infinity. The common factor degree at most 16 contradicts at least 17 zeros. Verify the count when a whole split direction is annihilated.
7. For (28)–(29) derive the mixed equality, the division at double roots, the discriminant up to constant and the genus bounds after removal of squares.
8. For (30)–(32) check the base directions and the minor order used in minors.py. Prove that the two polynomial rows of least total degree are independent everywhere, including infinity. Count matched roots only once each.
9. For (33)–(34) check the degree-11-plus-c form at the matched double root. The span-four case uses the Wronskian of four quintics. In the span-three case verify the primitive projection degree, the prime-degree argument and the seven independent restrictions on quartics.

## Double-root tests

10. For (35)–(38) check the common endpoint conditions and signs with possible cofactor zeros. The 48 words come from the final v3.102 table without any change of order. Insert the trial double root in every gap of the affine chart. Do not put a double root at a marked simple root.
11. For (39)–(42) verify all four H branches. In the last branch keep weak inequalities when an unmarked quadratic may be a square. Check the lower bound on L at zero in both cases and the sign of the affine polynomial F minus H at the three comparison points.
12. For (43)–(46) verify the N branches. The final two assignments are rows 11 and 26. Check that the sign of s at the trial root forces the strict inequality of the two ratios. Prove the opposite inequality by the three positive increasing factors. Reflect both H and N exclusions.

The assignment tables list the branches before the analytic contradictions. Columns of signs within each cofactor use the fixed order A, G, K, B, q. The final column uses 0, 1, q. The star in the c field for H means that some affine extension exists at q, with no sign specified there. The counts are 70 for H and 80 for N. The trial q in Section 4 is local to that section.

## Model and geometric counts

13. For (47)–(53) verify invertibility of the endpoint ratios and the substitutions for all five omitted coefficients. Derive the two quadratic conditions from the differentiated identities over the full open ring.
14. For (54)–(58) verify all four divisibility identities. Either residual alone suffices when both its coefficients are tested. Both fifth-degree coefficients are retained for the degree argument. Check separately that dropping w and the fourth coefficient of R_H, or v and the fourth coefficient of R_J, preserves the open scheme. Here the fourth coefficient means the coefficient of t^4.
15. For (59)–(69) check the normalization of pole orders by the local hyperplane multiplicity. Verify every leading-term cancellation, especially the limits of a and of the ratio of the endpoint values of J. At (69) check the correction (1-a)u before setting u equal to zero. The pole bound gives four times the degree on each curve despite polynomial representatives of degree five.
16. For (70)–(74) separate the two coordinate blocks before identifying the two copies of lambda. Verify that each discarded plane has codimension two. Check both the elimination and the six-dimensional restriction independently. The two modular programs share the input model. The ordinary array calculation also gives full rank at 107 and a drop of two at 103. Full rank at 101 suffices.
17. For (75)–(79) check properness after deleting irrelevant components, the multiplicity of components with deficient quadratic rank and the one-dimensional filtration calculation. Check that the upper bound on local length applies to the full ideal by a surjection. The Taylor cutoff is inclusive.
18. For (80)–(83) check the determinant at infinity modulo the hyperplane ideal and the charge of four at a real point on a finite-real union. Check the Vandermonde argument and the double length at real zeros of the H and J discriminants. The count for all points assumes finiteness. The exceptional count has no such assumption.

## Limits of the evidence

The example matrices use prescribed directions outside the GST label problem. The degree and multiplicity arguments yield upper bounds, with no claim of sharpness. No particular integer projection base is certified to have finite fibers here. The two support tests leave the full signed list unchanged. No assertion of novelty, public registration or independent review is made.
