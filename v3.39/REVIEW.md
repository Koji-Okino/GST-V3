# GST v3.39 - Comparison checklist

Final version - 15 December 2026 - DOI 10.5281/zenodo.25192956

1. Verify the metric's domain: only endpoints have cost 22, while the intervening walk may use any feasible tuple for the same profile. All local endpoints, the retained ordered pair and the common record-3 path are fixed. Cuts and interleavings may reset without charge.
2. Verify that every cost-22 endpoint is parametrized by one orientation, minimum signed internal orders at 7 and 17, and matched paths elsewhere. Check the 108,864 choices per orientation and the class restrictions.
3. Check the definitions of E and X, their additivity, the choice of side used for internal order, and the unrestricted distances. Distinguish full path distance at 15 from its component-internal distance.
4. Prove the lower bound 40+2*delta15 for a record-15 route from (w,w) to (z,z) visiting a nonzero sign. In particular, consider cross pairs whose endpoint orders agree and those whose orders differ; count moves on the two sides separately.
5. Check the six-stage constructor for arbitrary internal orders and arbitrary interleavings w,z. At the cost-30 stage, are every paired internal swap and every neutral adjustment legal? Does the target preparation at 7 and 17 have the correct block orientation?
6. Check simultaneous sharpness of length, peak cost and peak changed-record count. For the two-record lower bound, confirm that a feasible one-record move cannot switch the active special pair without a three-record intermediate vertex.
7. Check all integer ranges and the diameters 66 and 110. These are distances between minimum endpoints measured in the full feasible graph, not diameters of the full graph or of its cost-22 induced subgraph.
8. Derive the internal polynomials, the full record-15 distribution, the factor 126 squared, and the ordered diameter multiplicities 128 and 2,032,128. Note that the leading coefficient of the full record-15 polynomial is eight, whereas the internal one has leading coefficient four.
9. Reproduce the C++ BFS and the 2,286,144 exact signed-visit minimizations over 144 signed pairs. Compare the joint table and distance distribution with Python. Neither program directly searches all 47,405,481,984 endpoint pairs per fixed D profile and common path in the tuple graph.
10. Check the structured walk sweep, endpoint transports and complete-history reconstructions; distinguish repetitions and vertex occurrences from distinct cases. Inspect invalid-input handling and the disconnected case of different common record-3 paths.
11. Extract the saved numerical-input ZIP and rerun. Reopen the delivered distribution, verify every manifest entry, compare its PDF with the standalone PDF and inspect all seven pages. Record any unexecuted checks separately.

Comparison record 53 reported no mathematical discrepancy. Its separate calculations did not execute the distributed programs. The abstract and registration text now specify the counting unit for both totals, as suggested in R1. No numerical inputs or results changed. The direct mathematical dependency is the final v3.38 paper. This comparison is part of manuscript preparation and does not constitute independent validation.
