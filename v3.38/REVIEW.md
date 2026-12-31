# GST v3.38 — Questions for comparison

Final version · 15 December 2026 · DOI 10.5281/zenodo.25155746

1. Check the graph definition. One move changes one local path, and every tuple must realize the same profile. Cuts and interleavings may be reset without charge. The claimed 84 is not a rewrite distance between fixed complete histories.
2. Check Lemma 1 for arbitrary prescribed paths, including nonzero-distance zero signs and interleaved common paths in a free record. Does every region vertex descend, and do the paired internal swaps connect all minimum vertices with precisely one unit of slack?
3. Check that a feasible edge must lie in a common region. In particular, a single move cannot change a plus sign directly to minus; zero-to-nonzero can only add pattern memberships. This excludes unrecorded connections below 42.
4. Check the six-cycle of region intersections in class D and the empty intersections not shown. Verify that every nonempty intersection of distinct regions first occurs at 42.
5. Independently derive the component counts, especially the isolated vertices born at ceilings 30 and 32. Verify 108,864, 30,240 and 18,144 minimum vertices per region, with the common record-3 path fixed. Check the eight/two-copy rule when it is not fixed.
6. For Theorem 3, check that every cost-22 D tuple has the claimed minimum pairs and a matched record 15. Prove that an arbitrary feasible route must activate a nonzero sign at 15, and check the 44 + 40 lower bound even if other records are allowed to change.
7. Check stable sorting of an arbitrary common record-15 path: each of the twenty cross pairs changes on exactly one side, internal orders are preserved, and the cost increases by one at every move. Verify every phase of the 84-move construction and both orientations.
8. Check all endpoint transports and the fact that the retained pair is not reversed. The reversal theorem applies to class D only; the component theorem applies to all thirteen profiles.
9. Reproduce the local BFS tables, 54,432 essential walks and 40,800 complete-history reconstructions. Distinguish all essential walks from the standard walk used in the history sweep. The huge full tuple graph is not enumerated.
10. Reopen the saved archive, check the manifest and standalone PDF identity, and inspect the PDF. Record unexecuted checks separately.

The user supplied a summary of comparison record 52, reporting zero findings of contradiction, insufficient support or insufficient explanation. This is a drafting-side comparison, not independent validation. The ten questions above are retained as the review checklist. The original record and its 55 checking artifacts were not retrieved in this finalization session; their reported results and hashes are not represented as locally verified. See RELEASE.md for the received summary and the finalization checks performed here.
