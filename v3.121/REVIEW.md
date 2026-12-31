# GST v3.121 | Proof review and release notes

Koji Okino · SD Lab LLC · 23 December 2026 · DOI 10.5281/zenodo.25507522

## Changes following preparation record 136

The supplied summary of preparation record 136 reported no findings requiring a change of result. The final text explains two points raised in that summary, the fifth power in (40) and the coefficient ring after (46). All seven theorem statements, the 66 numbered displays in both languages, the integer certificates, the list in (66) and the registration fields retain their mathematical content. The English paper has 27 pages. The Japanese proof is in PROOF_ja.md.

These are checks during preparation. No independent peer review is claimed. The proofs use the earlier results explicitly cited in the paper. They do not settle the existence of a real realization or the general degree bound for the Vandermonde gcd.

## Direction equations and rank

The argument after (12) extracts a factor from one transformed column. The kernel vector still has the unit entry r³. This proves vanishing in the coordinate ring even on a zero of the extracted factor. At rank eight of T₂ the three indicated cofactors differ from 1, r, r² by the same unit. The scale reconstructed in (16) must still pass all recovery and resultant tests.

In (19) negative coefficient indices give zero. In the proof of (21), primitivity means that the gcd of all entries of the exterior product is a unit. The degree sum follows by choosing infinity off a nonzero maximal minor. For (23) the nonsingular pencil yields an ideal modulo the cubic, including in the presence of multiplicities. In the singular case the primitive left kernel components span the full space of their degree. The argument in the paper proves the general formulas. The separate sixteen-direction calculation is a sample check.

After (31) reflection sends the scale to qr. Upon the indicated column operation the transformed rows are S/q, R/q, E/q, D/q and C. This verifies the exchange of independent pairs on the normalized chart. The rank calculation checks that exchange modulo (4).

For the fifth row of (40), put P = 7u² + 2u − 1. Modulo P the basis yields (X − 7u − 2)⁵ = 0. Evaluation gives N∗(u, 7u + 2) = (7u² + 5)P, so X − 7u − 2 divides N∗ modulo P. The fifth power of N∗ must vanish. The checker verifies the evaluation, the fifth power from the basis and the reduction of N∗⁵. This contradicts the nonvanishing of Y and D∗. The surviving cubic forces a reflected fixed representative, excluded by the preceding version. The bound for nonreduced fibers now follows directly from (18) and γ ≤ δ ≤ 3.

The three final eliminants have degrees 656, 740 and 788. The gcd degrees are 509 for the first two and 413 for the full triple. The distribution uses bounded exact interpolation. The prior report describes a separate direct resultant calculation. The inherited exclusion at the origin was rerun with the v3.120 checker and reproduced its archived output for all 90 directions.

## Boundary and length

On V₃ the closure test retains both λ and Q as local parameters. It allows Q = 0. On the other two centers Q is a unit. Differentiation precedes restriction. The residual quotients in (46) have integer contents 64, 4 and 64. Their coefficients in X have gcd one in the polynomial ring over the rationals in the other two parameters. The primitive polynomials on the test line in (47) have positive leading coefficient.

The multiplication map by x before (49) is injective because x is regular modulo D∗. Its cokernel gives the previously removed cycle of multiplicity two on each center. Cutting the residual cycle with the first cubic gives the new contribution 2(5 + 6 + 4) = 30. The subsequent two cubics multiply this improvement by nine. The intermediate bounds are 1,772, 5,174 and 15,368. The final subtraction of 112 gives 45,992. Reflection divides this bound by two. The tangent space comparison explains the lower bound for each local contribution in (50). For a fixed pencil hyperplane the first two cubics also cut properly on the open set inside that hyperplane.

## Three double roots

The additional implementation in crosscheck121.py uses the same data and row conventions. It reconstructs the constraints, enumerates every completed signed word and checks the supplied integer coefficients. It performs no numerical search. The 1,859 triples passing the initial test were also compared as a set with the output of the recursive enumeration.

| Stage | Identities | Surviving words |
| --- | ---: | ---: |
| Signed insertions | | 1,095,600 |
| Discrepancy test | | 1,859 |
| First inherited linear list | 49 | 1,368 |
| Second inherited linear list | 162 | 716 |
| New linear list | 291 | 178 |
| Reciprocal coordinates | 132 | 46 |
| Joint cyclic coordinates | 1 | 45 |
| Sign cover | 73 | 26 |
| Interval cover | 80 | 18 |

The last five stages use 577 new certificates. For the joint identity the translations are 1 for a mark, 2 for a conjugate sum and 9 for the total. The sign cover has 272 discrete assignments for 19 words. The interval cover has 1,232 assignments for eight words. Each discrete assignment matches a single mask. The corresponding closed regions may meet at their endpoints. The 18 surviving words on rows 2, 4, 7 and 23 are necessary candidates. Their realizability remains open.

## Reproduction and scope

The 16 inherited files agree with GST_v3.120_distribution.zip, SHA-256 4dfe3fdf2c45a088a98e8b7859ac21cbd59806270cae38da3e769eb50d5248f9. The replay includes the thirteen original tasks with updated release checks and a fourteenth task for the second certificate implementation. The negative controls use 30 data mutations and three changed logs, with six checks before and after restoration. README.md gives the commands and the certificate order.

During preparation, preliminary auxiliary tests required three corrections. A modular check needed reduction of each monic quadratic modulo the other before multiplication. A separate boundary reconstruction needed the positive sign on BFG in the relevant sum. The secondary enumeration now compares the two sorted survivor lists, retaining duplicates in the comparison. These corrections affected the auxiliary checks only. The recorded tests use the corrected calculations. The local TeX format and font map were rebuilt before the clean builds. In this environment the draft TeX hash was reproduced exactly.

Two clean builds of the final source with pdfTeX 1.40.26 give identical files. The stored PDF uses a different internal representation. The extracted text and the rendered RGB pixels at 100 dpi agree on all 27 pages. The distribution contains this stored PDF. The comparison record in results/pdf_check.json includes per-page hashes.

| PDF | SHA-256 |
| --- | --- |
| TeX output | ca94bc1d053927c22481a33852ee16fdf6abe42a281e6c407b8fcf0f9b769f6e |
| Distributed English paper | 10bf0f2ff0e4a438cf5b008d49a97ca0312b3cae765e957f15b68b46f807f2d0 |
