# GST v3.106 · Proof review and release notes

21 December 2026 · DOI 10.5281/zenodo.25450215

## Scope of the review

Record 121 concerned the first research draft. The proposal review concerned the additional arguments. Record 121d2 concerned the integrated second research draft. The last record reported no findings. These checks were part of manuscript preparation. They do not amount to external peer review.

The second-draft check recovered the 155,811 labelled inequalities, the 22 exclusions and the 47 feasible assignments using integer arithmetic. It checked the cubic columns of (40a) and the identities for the additional planes symbolically. The three sampled ranks for the matrix in Corollary 1 are illustrations. Its proof uses thirteen distinct points, the determinant of degree twelve and coprimality. The height lemma, the boundary analysis and the common choice of cuts require the general arguments in the paper.

## What changed for release

The English source changes only the running header. The Japanese source changes only the edition designation. The 77 numbered displays, proofs, registration text, movement tables and both height certificate files are unchanged. The build and document checks use the distribution filenames. The PDF, build records, comparison data and manifest have been regenerated. The code for the four planes has an updated introductory comment.

The exact rank check in code/identities.py now also covers the system with every cubic row. The log identifies the rows used in each test. The following ranks hold over the rational function field at the generic point of each of V4, V5 and V6. For each system the appended column is the coefficient of the square of the arc parameter along the same normalized kernel vector.

| Rows used | Jacobian rank | Rank with second Taylor column |
| --- | ---: | ---: |
| First eight equations | 7 | 7 |
| First eight with the two test cuts in (50) | 9 | 9 |
| All seventeen equations | 9 | 10 |

The two test cuts have zero-based indices 10 and 12 in code/diagonal_family.py. The earlier log entry giving augmented ranks 7 and 9 referred to the first two systems. In (52) the rank 9 of the full Jacobian precedes augmentation. After (52a) the first eight equations admit a second-order correction. The two general cuts induce a surjection from the kernel of those eight rows onto the two remaining coordinates. Adjusting the correction in that kernel solves the ten equations. No common correction for all seventeen equations is required.

## Proof checklist

The following points identify arguments to check alongside the finite calculations.

1. In (25a) through (25c) normalize the two quotient entries together at each place. Explain why a positive minimum for the first projection forces primitivity of the other projection. Check the unit ratios at all chosen marks, including infinity. Justify the count of at most b_0 distinct zeros after reduction and the divisor sum for each unscaled evaluation. Compare the stationary-double safeguard in (25e) with the code.
2. Rebuild the 155,811 labelled inequalities using the 69 intermediate vectors. Verify 22 nonnegative integer combinations and 47 feasible assignments without rounding. Check the example 011222200, the table in (5) and the two reflection pairs at epsilon one with four full labels. Separate the general lemma from the finite verification.
3. In Corollary 1 recover the thirteen distinct marked parameters from the projective row. Check the triple mark, the local frames at infinity, the two cubic columns and their independence everywhere. With a primitive solution, deduce that the degree-twelve determinant vanishes identically, then use coprimality to prove rank thirteen. Keep the fixed-coordinate hypothesis.
4. Reconstruct the chart of Pi3 in (57b) with I_1 invertible and L_0 allowed to vanish. Check both boundary codimensions, the four planes, all chart ranks and the passage to common general cuts. At Pi2 verify +489888 in the order of (51) and -489888 in the program order. Verify the four lengths 2,4,2,2.
5. Derive the second Taylor column and the left-kernel identity in (52a) at the generic points of V4 through V6. At Gamma prime show that the quadratic part of z vanishes for general cuts from (56a). Recompute n_2 and both initial forms in (57) with the three parameters free. Distinguish the identities from the specialization at (2,7,11).
6. Check (58) through (63) for the combined contribution of all fourteen centers. In particular, verify separation from the previously discarded and later centers and preservation of local lengths under intermediate cuts. Recompute the global estimates under their precise hypotheses.

## Quartic projections and descent

1. Verify the input distribution identity in data/source_sha256.txt. From the 48 words and 212 assignments recover 358 vectors, 151 intermediate entries and 141 retained entries. Distinguish the two inherited double-interpolation reasons.
2. From (1) through (6) check the field hypotheses of the previous two-root theorem and parity test. In particular check the three outside full labels and the role of a moving double root.
3. Reconstruct all indicator spans, including all labels lying on each center. Check the 52 lines, 45 planes and the degree and determinant orders in (7) through (9), including a stationary double mark and infinity.
4. Verify the pencil dimension, absence of additional base factors and reality of the equations in (10). Check why the reduced scalar cover is irreducible of the stated degree.
5. Derive the orbit counts in (11) by regular simple graphs. Check the intersection test for fourteen vectors, the compositum obstruction for nine and the two cubics over a real field.
6. Verify the double-root descent from nine vanishing orders, ten degree-one exclusions and the last two cubics in (13). Recount the 38 occurrences, including the unique overlap 112202011.

## Heights and the finite list

7. Verify (14) and (15) over the normalized projective function-field curve. Check product additivity for a tuple and pole bounds for monic factors in (19).
8. Prove (16) with coincident stationary marks, including possible residual factors at infinity. Check that the extra orders are additive to the prescribed ones.
9. Verify both cases of (17) and (18), especially when the number of outside stationary orders equals the degree. Explain why specialization of a moving square to a stationary root or infinity still forces a double zero.
10. Independently exclude the four cases (20) through (22), checking the relabelling and the height comparison for FILNO using the difference identity.
11. Rebuild every row in (23). Verify the 35 nonnegative integer combinations in (24) and the 69 recorded solutions of this intermediate system. Check both examples near (25) and the stage counts in (5). Distinguish consistency of the inequalities from existence of a map.

## The degree-six branch

12. Check the imported quintic-row and real-root hypotheses in (26) through (28). Confirm the dependence of four unmarked quintics and the normalizations used only on the two excluded ranges.
13. Derive (29) through (31), including nonvanishing denominators, the four distinct parameters, determinant content and the 222 terms after division.
14. Verify full coverage of both intervals in (32) and the sixteen positive coefficient tests. Check ties across intervals and the strictly positive pure term.
15. Redo (34) through (37) with the lower endpoint included. Confirm exact division only for the two specified coefficients in cases one and three. Verify a strictly positive unaffected term when the divisor is zero.
16. Check (38) through (40) even if either slope is zero. Verify the primitive wedge argument, the degree sums six and nine and the assertion about all minimal syzygies.

## Components at infinity and global estimates

17. From the 13 coordinates rederive the 17 equations and the local presentations (44), (45) and (57b). Check codimensions, the graph on the open set and the absence of embedded boundary components.
18. For (46) through (53) check the two initial forms for Gamma, all eight parametrizations, degrees, generic ranks and the rank after adjoining the quadratic column. Recompute all eight signed test minors and coefficients.
19. Check Gamma prime in (54) through (57) including the second chart, common tangents, minor -152768, orders before specialization and the coprime initial forms. Verify the simultaneous genericity of all choices.
20. Reconstruct (58) through (63). Check separation from the earlier four-plane and later five planes, proper intermediate cuts and the hyperplane order. Recompute 42 + 10 = 52, the decrease 52 times 9 = 468 from v3.105, the bounds 30420, 106470, 91260, 136890, 304200 and the exponent 91261. Check all hypotheses for finite counts and analytic arcs.

## Document checks

Run the three verification commands in README.md from a clean extraction. If rebuilding, use an external empty location. Compare the two PDF hashes with the corresponding files in the provenance table. Check the 28 pages, 77 numbered displays in both sources and PDF, six section bookmarks, six link targets, font embedding and exact ZENODO.md fields. Confirm that the two standalone deliverables are the English PDF and the ZIP, with the same PDF inside it. The external ZIP checksum is provided separately to avoid self-reference.
