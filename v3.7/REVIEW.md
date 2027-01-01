# Review scope for GST v3.7

Date: 2026-12-12  
DOI 10.5281/zenodo.25073527

1. The exact finite prefix criterion: capacity bounds at each depth, forced
   bipartite next-bit graphs, independence of child subproblems, and the symmetry
   that permits fixing the first component orientation.
2. Completeness of the 22-state / 54-cell obstruction input, including equality
   at completion, row/triangle deduplication, the bound of four prefix bits, and
   the embedding for every N>=151 at storage 78 and 79.
3. Exhaustiveness of all 25 proof nodes and 87 orientations. Verify that the
   separately supplied proper colorings at levels 1..4 do not constitute a
   compatible refinement sequence.
4. The positive catalog reduction for all 76<=N<=152 and all future times,
   including visible-first cases, the m<=2 interval construction, the seven
   empty-layer controls, odd storage times, and terminal time intervals.
5. The horizon-aware theorem: hidden-first cells form a nested chain, while
   visible-first layers are disjoint; the encoder identifies its layer without
   using the actual history. Its use of the future horizon must remain explicit.
6. The 45-state / 151-cell supplemental obstruction for N>=155 at storage 66
   and 67. It has 484 proof nodes and 4,020 orientations and precedes loss of
   full-checkpoint-assisted initial recovery. It bounds, but does not determine,
   the universal early-storage guarantee endpoint (55 through 65).
7. The mathematical claims are conditional on earlier GST classifications.
   Distinguish exact finite certificate validity, finite codebook witnesses,
   inherited graph helpers, direct lane evolution, and independent verification.

The public registration wording in ZENODO.md is canonical. Publication is by
Koji Okino. The original draft is retained separately. The supplied review report
and the final-release changes are summarized in RELEASE_NOTES.md; neither is
asserted to constitute independent scientific verification.
