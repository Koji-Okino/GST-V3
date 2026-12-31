# GST v3.45 · Verification checklist
Section 2 begins after the proof of Lemma 2. Lemma 4 now identifies the cells for both column cases.

1. Check why the index (a−1)(b−1) forces every path under the cap to visit T.
2. Verify the first split, first meeting and strict cap at j, including earlier blocks.
3. Check the local RC/CR reductions, height equalities, square exceptions and the contradiction at the final reduction.
4. Verify that the actual dimensions stay fixed within every original block even at delayed closures, including simultaneous changes in the extracted path.
5. Check the first differing coordinate and the reversibility of OD for all routes.
6. Reconstruct the strict first-closure test on both sides and check every prerequisite and label. Include unit cases.
7. Verify time reversal for the last-closure test and that every escape dominates one of the two tests.
8. Check disjointness, binomial weights, the square product, and the distinction between paths and path lists.
9. Recompute the four-row position bounds, diagonal sum, generating function and closed form, including b = 4 and 5.
10. Check the 21 grids, 95 tops, 1,701 distinct tests within minima, and the traversal of 139 minimizers on eight grids. Compare the recurrence and four-row formula through b = 100.
