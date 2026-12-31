# GST v3.114 | Proof review and release notes

Koji Okino · SD Lab LLC · 22 December 2026 · DOI 10.5281/zenodo.25476445

## Scope of record 129

Record 129 covers the first research draft. It forms part of manuscript preparation. It reports separate derivations, exact recomputations, rational samples and textual checks. Some inherited arguments were read only. The record did not rerun the distributed programs or rebuild the PDF. The release checks below were carried out after that record. No external peer review is claimed.

The two theorems, the statements of the two propositions, the count of 104 candidate pairs, the degree bound of 16,200 and the registration metadata are unchanged. Of the 59 numbered displays, only (43) changed. The Japanese proof and English source agree on all 59 displays.

## Correction to Proposition 2

In the graph for (40), let E = {47, 49, 50, 51, 52}. For each of the three indices j = 47, 49, 50 the common neighborhood of 36 and j is E ∪ {36}. The draft included 18 in this intersection. Column 18 is adjacent to 36 but to none of the three choices of j. The graph computation already gave the correct intersection.

If the support meets E and omits 51 and 52, a positive MN contact requires column 36. The support is then contained in {36, 47, 49, 50}. These are the column values printed by Npole.py.

| Column | x_N | x_A | x_L | x_J | x_F | x_O | x_P |
|---|---:|---:|---:|---:|---:|---:|---:|
| 36 | 1 | 2 | 2 | 1 | 1 | 0 | 3 |
| 47 | 0 | 0 | 0 | 0 | 0 | 0 | 1 |
| 49 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 50 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

Taking a positive sum, d = x_N is the weight of 36. Thus x_P ≥ 3d. The formula for P in (4) gives x_P ≤ 2d. This is the contradiction in the corrected (43). The weight of 18 in the draft argument is zero here. Column 18 still occurs among the possible contributors to the seven E₀ tuples later in the proof.

## Ray numbering and reflected reductions

The seven primitive rays in Proposition 3 are numbered 0 through 6 in increasing lexicographic order of their tracked contacts at M, with coordinates BFHIJLNOQPWV. Rays 0 and 1 have supports FHJQP and FHJNO. Ray 2 has four positive entries, all one, on BIQW. The log of uniform114.py prints all seven vectors. In (48) the quadratic coefficient is −(i+1)/a, giving the forbidden zero I(1) = 0.

The release replaces the initial review request with these notes. The earlier review records are separate working documents.

The program templates114.py translates the polynomial forms in [1, (24)–(26)] into degree bounds. The programs for Propositions 2 and 3 check them on all 55 and 18 applicable tuples respectively. In case 40R reflection exchanges A with B, H with J, I with L, N with O, Q with P, Z with S and W with V. The degree loss on S becomes the degree loss on Z. The forbidden zero I(1) = 0 in reflected coordinates gives L(0) = 0 in the original reduction. In case 43 the degree of O is exactly one. Cases 52 and 47 require N of degree one, and case 47 also needs F of degree two. The five identities in reductions.py expand exactly with 274 integer coefficients. The five Gröbner remainders vanish.

## Additional proof checks

- The graph arguments in [3, Sections 2–5] use the capacities of individual moving parts. Nonnegative summands add no new contact. Until a first deletion affecting an actual representation, all its summands remain common neighbors. The supplied graph modules agree byte for byte with those of v3.111. The program supplement.py reconstructs the 45 planes by null spaces, checks all eleven incidences in (3) and compares all 2,048 spans of subsets of the rows with the span routine used in (13).
- The graph for stationary L gives 2,180, 218 and 122 columns. The ordinary calculation gives 186,624, 101, 41 and 33 assignments. The ideal basis sizes are 7, 34 and 4. In the exceptional neighborhood the first-order calculation uses R = cU/2 and the contribution −b₁(2−U) from tBF. The two cubics differ by −2U(U−4) in the order printed. The first is nonzero at 0 and 4. The four cleared equations also generate the unit ideal.
- For the endpoint comparison, the second unsigned word in (26) is invariant under reflection. The first word and its reflection remove four signed rows. The second removes two. The direct sign test uses four affine cofactors. A separate calculation checks all 83 integer certificates. It detects each of the 880 specified changes of a single weight and all 83 deletions of the strict group. The candidate pair count falls from 160 to 116 on removing two vectors, then to 104 on removing six signed rows.
- The program supplement.py also reconstructs the ten homogeneous equations directly from the earlier model. All four boundary gcds are one. Substitution in the equations and the differential dependence is symbolic on the three charts. The rational samples establish nonvanishing of the minors and the quadratic coefficients. At each sample a left null vector kills the linear contribution of any second-order correction to the arc along the right null vector. This recovers the coefficients in (55) by a second computation. All three local lengths are two. Their weighted contribution is 12.
- The dimension and proper-cut results of [1] and the estimates of [3] remain premises. The calculation gives (2(8 × 117 − 4) − 52 − 12) × 9 = 16,200. The total of 72,900 assumes finiteness. The local propositions leave both classes at fifteen moving roots open.

## Reproduction and development notes

The two earlier release archives and the eleven inherited files were compared against data/source_sha256.txt. The four titles and DOI strings match the earlier releases. The comparison concerns the supplied metadata only. The input PDF matched its ZIP entry. The nine original logs were reproduced. Two clean builds of the original source matched the recorded native digest. A separate robustness run reversed the order of the graph vertices in the deletion tests and recovered the same counts, ordinary pool and exceptional neighborhoods. A trial reversing the order of the input equations was stopped before completion and contributes no result.

During preparation of the initial draft, one preliminary expression inverted the factor c/2 and another omitted the term from tBF in (23). Both were corrected before the draft was circulated. A proposed sign condition at the last L mark in the second order was dropped. Searches on unrestricted contact cones did not give exclusions for the two remaining classes. A preliminary check used the wrong dimensions for the N graph and an early document test ran before the Japanese source existed. The successful runs use the 52-coordinate, 36-row system and both complete manuscripts. Numerical optimization was used to find candidate integer weights. The proof uses exact identities.

Record 129 reports corrections to exploratory checks of endpoint equations, polynomial remainders, simultaneous substitution and log comparison. In the revised tests, 23 changes produced an explicit failure and a further change stopped a checker. Twelve controls reproduced their baseline results. These tests are separate from the certificate checks in the archive.

The release replay compares ten logs. Local TeX format and font maps were generated before rebuilding. The first layout with the added clique explanation separated (10) from its introduction. Placing the common argument in Section 1 keeps the final paper at 28 pages. The two clean builds agree byte for byte. The distributed PDF differs in internal representation. Its text and RGB pixels at 100 dpi match both builds on all pages. The PDF here is the retrieved standalone copy. See results/pdf_check.json for page digests.

## SHA-256

| Item | Digest |
|---|---|
| Input ZIP | cbbf5ed5f23383500e6c11e0b7a5155dba1c7a2e8c80eb63466d5a6117bc2140 |
| Input PDF | a3772ad39911952ed0f5354cf7b6d52ce35ff348113cd79edfcf845773c4d30d |
| Record 129 | 7e10c2eb8e65049933b45045a1578711c3fb85528c24bda7e376bc332ea57663 |
| Release source | e2d68bddcec3ab5d57f5f2455c8d6cd56de35373f0b09ae73b4bc4728c489262 |
| Release native builds A and B | 96171752f0e0f78f68c1baed0e3ff2c5d7bc0cd2cb2c488dbe9cf1f9fa0852a4 |
| Release PDF | 055ca8668d23856947137cf551cad935f15f1319eb411a661ae2353ab38f3788 |
