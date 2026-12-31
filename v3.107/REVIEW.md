# GST v3.107 · Proof review and release notes

Koji Okino · SD Lab LLC · 21 December 2026 · DOI 10.5281/zenodo.25450230

## Review 122

Record 122 covered research draft 01 and reported no findings. It was part of manuscript preparation. The scope of that record is distinct from the reproduction checks on the distribution.

| Method in record 122 | Scope |
| --- | --- |
| Exact recomputation | The 2,200 and 3,960 columns, 17 and 24 contradictions, 30 and six assignments, identities in Sections 4 and 5, determinant specializations, the general solution in (38) and the numerical bounds |
| Separate derivation | The repeated minimum behind (11) and the free basis of (37) |
| Sample checks | Branch orders, coefficients and length at the test parameters, examples of the cubic space and Hankel kernel including a double root |
| Reading of the proofs | Coverage of all local vectors, rank 23 at a realization, pushforward of the local contribution and inherited height directions |

The review did not run the distribution scripts or rebuild the PDF. The floating-point experiments in that review play no role in the proof. The integer certificates establish the exclusions over the reals. Feasible assignments establish consistency only for the tested systems.

## Changes since review 122

1. The predecessor is the GST v3.106 distribution. Its sixteen inherited files agree byte for byte with those of the reviewed package. The updated archive digest appears in data/source_sha256.txt and code/replay.py. The earlier clarification about augmented ranks concerns the two selected cuts versus all seventeen rows at the earlier centers. The cycle calculation uses the two cuts.
2. The proof identifies the coefficient field of the normalized column by the uniqueness argument in Section 4. The Japanese text clarifies the selection of stationary marks and the containment of the cubic image in the space of multiples of F.
3. For 101220202 the proof uses the vanishing of K1.A. The stored certificate uses G1.F. Both vanish on every one of the 40 columns. The text now states both contradictions, and code/summary.py verifies both. The certificate is unchanged.
4. Section 4 explains the one-dimensional kernel in (30). The quotients are unique and the map from the four-dimensional space W has a three-dimensional image. Section 5 identifies the open graph on the chart where cT is nonzero.
5. After (40) the proof gives the weight-four terms of p and z at the test cuts before restricting to either branch. The reported fourth-order coefficients on the second branch follow after substituting x = -6y^2/23 + O(y^3). The two values in (40) are for 2Y_0 times g_2. The additional calculation in code/nodes.py checks the bivariate terms exactly. The passage to general parameters uses (38) and the nonvanishing argument in the manuscript.
6. All 43 numbered displays, all ten TSV files, all four JSON certificate files and the registration text agree with the reviewed draft. The README identifies final.tsv as an input. Replay verifies the inventory of ten tables and regenerates the other nine. The preprint headers, document checks, build records and checksums reflect the distribution.

## Proof checklist

### 1. Input and scope

Compare the v3.106 distribution digest and the sixteen inherited files. Recompute the starting split counts from the 47 rows. Check the earlier height inequalities and their exact direction, especially the stationary-double exception in the earlier transfer rows. Distinguish a motion count from an order of the real roots. Check that the transcendence and ten-root assumptions end after Section 3.

### 2. Five projections and generators

Independently rebuild the five scalar projections in (8) using (2). Derive (9) through (13) with one common local scale for the column and separate primitive moving factors. Check infinity, multiple roots, the root of a partial split, the single choice for stationary F and the number of positive mark entries for a moving square. Verify the sign of the E differences before adding height equations.

Check that all minimal positive dependencies and all independent-column solutions are covered, including the empty support. Justify the two independent vanishing forms at a vertex after intersecting the cone with the unit section of an orthant. Check support preservation on its boundary. Rebuild the 2,200 columns and confirm all 17 rejections and 30 assignments. In (14) verify the three value counts 42,6,5 and the comparisons in (15) and (16).

### 3. Six linear residuals

Verify (18) through (20) with the same marks. Count eligible marks for all 180 tests. Reconstruct the intersection rule (21) for equality and inequality. Verify that each quota discard is safe during the formation of pairs, and that a union followed by a nonnegative span is sufficient for the implication used. Check the order of the six planes and all six added height equations. Recompute 3,960 columns, the 24 contradictions and the six assignments over the integers. Check G1.B on the first 40-column list and both K1.A and G1.F on the second. Verify the H,J conclusion for all six rows and the reflection pairs.

### 4. Rational recovery and syzygies

For (23) through (28) verify the exact projected gcd, including repeated roots. Check the reduction modulo I and L, the signs in (26), the exclusion of a nonzero quadratic row killing the direction of F, and the isomorphisms at A and B. Prove that the image of the cubic syzygies at F fills F times the linear forms. Check the rank-two Hankel kernel in (29) at a double root and the final reconstruction up to the fixed scale. In (30) through (32) verify the rank 23 claim at a realization, the two test determinants of -50, and both minimal degree arguments.

### 5. Two further three-planes

In (33) through (37) verify the involution and the span of the transformed cubics. Check the finite birational lift, the units, the free basis and exclusion of boundary torsion. Derive the common solution to (38) for general parameters and cuts. Verify the two branches in (39) and the precise multiplier 2Y_0 of g_2 used in (40). Confirm that higher branch terms cannot change the displayed leading coefficients. Check the length 3 + 6 - 1 and why the pushforward gives multiplicity eight on each plane even though the fiber of the lift may be nonreduced.

### 6. Degree estimates and distribution

Check separation from all previously removed components and simultaneous genericity. Recompute 52 + 16 = 68 and the saving of 144 in (42). Verify the bounds 30276, 105966, 90828, 136242, 302760 and the exponent 90829 with the required assumptions. The total count requires finiteness. Compare the stored PDF with the standalone one, the two builds with the README hashes, all 43 numbered displays, six bookmarks, five links and three references. Run manifest.py, replay.py and pdf_check.py. Use the v3.106 distribution for the optional predecessor comparison.
