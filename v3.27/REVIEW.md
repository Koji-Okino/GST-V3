# GST v3.27 · Preprint · Verification checklist

DOI 10.5281/zenodo.25125092

Koji Okino · SD Lab LLC · 13 December 2026

For any discrepancy, identify the first failing input, expected and observed values, and the affected claim. Distinguish a proof issue from an implementation issue. The archive contains author-side checks. The source comparison uses the released GST v3.26 files.

1. **Input and scope.** Compare the five tables and height-four classes against GST v3.26. Reconstruct the 89 nongraded intervals. Check the conditions for removing other records as events, including matching graded paths.
2. **Theorem 1.** Test all 23 variable rows with the row itself removed. Check both sides under each internal setting. Look for a connector that changes length or touches the exterior. Review the two directions of simulation, exact minimum length and the shortest substitution counts 1, 2, 4, 3 in row 626 under digits 0, 1, 2, 3.
3. **Theorem 2, completeness.** Rebuild the walks and check root coverage, attainability, incomparability and every one-step image. Test the two-sided update on length-decreasing substitutions. Verify that pooling the fixed lists uses only valid entries of the matrices.
4. **Theorem 2, sharpness.** Recalculate minimal empty intersections directly from the lists. Check repeated conditions, vacuous conditions and the distinction between a failed full grid and a failed subset. Look specifically for a minimal failure with four or more marks, or a failed grid without a failed pair. Recompute the 91 classes among 243 indexed families under permutations of the minimal matrices.
5. **Theorem 3 and Section 5.** Derive the cover bound separately from the union of eligible paths. Compare all 92,327,087 fixed entries. Check the five exceptional intervals and the free counts. Recompute the 832, 640 and 48 cases using the actual digits and substitution depth of the 1,520 former failures.
6. **Theorem 4.** Test the predicate on every ordered pair, including equal paths. Restrict h to the shortest length of the interval. Check both inclusions and the first-step counts for all five endpoints.
7. **Section 7.** Use a separate graph with three labeled cuts and four costs. Check all 7,642 states, four minimal vectors, the three compatible pairs and the incompatible triple. Check the attaining sets in certificate order and the additional pair (0,4), (1,2). A check that stops at the first arrival at path 31 can miss necessary vectors.
8. **Theorem 5 and release.** Review the 41-event capacity, the inequalities ruling out a gap of 20, and the actual placements at multiplicities (14,19,6). Test the equality case below. Recheck the distances with GST v3.26 and the smallest by full breadth-first search. Check PDF identity, metadata, manifest, proof logs and a fresh regeneration. A gap of 19 is asserted only in the stated family.

## Supplementary checks for the release

- For every nonnegative integer triple with sum at most 41, check the gap formula. At gap 19 subtract (14,19,6) and verify the counts 1, 3 and 6 at sums 39, 40 and 41. These counts refer to multiplicities. The count does not enumerate histories.
- Confirm that reserving positions {12,16}, {7} and {12,16,18} for C uses exactly 6, 7 and 8 events. Check every available length on the other records. A and B may share a record. Their order must agree on both sides.
- Decode results/routes.json directly. Check the two endpoint histories, marks, inversion count, applicability of each move, total length and final word. Compare 23 distances against results/v326_distances.log. A different optimal decomposition for equal01 is allowed. The 6,252 moves are witnesses for 23 inputs.
- Compare a clean regeneration with the stored forest and run the optional readback in README.md. Distinguish inspection, package replay and separate computation. Record outstanding issues and limitations.
