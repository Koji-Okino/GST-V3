# GST v3.21 · Verification checklist

DOI 10.5281/zenodo.25124158 · 13 December 2026

The following eight questions separate the finite tests from the mathematical arguments. The results in this archive are preparation checks. They share the inherited inputs and assumptions. Independent scientific verification remains open.

1. **Model and catalogues.** Check recovery of the 65 positions at both ends, downward closure, the unit costs, the 771 rows and all 23 variable choices. Verify the two bit conventions and the mixed-radix indices. Confirm that a single catalogue remains fixed along each route.
2. **Grouping and graded formula.** Verify the complementary inversion counts even for unequal lengths. Check local projection, reversal, the equality case and the criterion for a graded product.
3. **Exclusion bounds.** Rebuild the components using forced moves only. Test the contracted-graph bound, all 14 heights, the loss from a deficient height, and the exclusion of every nonmaximizing lower choice in I. Examine the mixed-length penalty in II separately.
4. **Interval from 383 to 302.** Check the 56 vertices, 126 covers, 335 paths, 750 forced edges, binary rows, and four distinct short anchors with disjoint long options. Verify the 16 mixed bounds and witness minima. Compare with the direct scan of 104,976 assignments.
5. **Exchange lower bound.** Try to defeat Lemma 3 by shortening and re-expanding the position-7 block. Check invariance for local changes on either coordinate, the Hasse distance seven and additivity across different coordinate pairs. Reconstruct the four maximizing endpoint pairs and verify both ideals I and II.
6. **Simultaneous optimality.** Check all 5,640 graded intervals and 72 variable cases. Verify the nine sensitive intervals, necessity of alternation, the 32 graded functions, the reduced-endpoint restriction and the background counts by inclusion-exclusion.
7. **Programs and certificates.** Test system indexing and histories with permuted endpoints. Replay the five saved transformations, check offsets and both rule directions, and compare the lower and upper bounds. Check the meaning of a false optimality flag. Test invalid requests.
8. **Scope and documents.** Check the width transfer, inheritance hashes, separate reproduction modes, all English and Japanese tables, the diagrams, the PDF commands, the references and registration text. Keep the arbitrary-block metric, ideal III alone and the unrestricted order distinct from the two theorems.

## Evidence and limits

- Items 1, 3, 4 and 6 use the inherited local order, the rule catalogue and the checks in `code/census.py`, `code/critical.py`, `validation/audit.py` and `validation/scan.py`. The complete local scan concerns the single interval in item 4.
- Items 2 and 5 use the proofs of Lemmas 1 and 3. The two additional programs `validation/check_graded.py` and `validation/check_cuts.py` test the graded formula on explicit pairs and the marker argument on a finite relaxation. The global theorems rely on the product and exclusion arguments.
- Item 7 uses `code/witness.py`, the substitution checks in `validation/audit.py` and the examples. A false optimality flag records an unresolved gap.
- Item 8 uses the inherited isomorphism, the document checker and the PDF inspection record. DOI strings were compared as text. No online resolution is asserted.

## Review finding O1

The earlier report mentioned an additional 2,880 graded cases and a local run after readback taking 24.068 seconds with a maximum child RSS of 84,873,216 bytes. Neither original log accompanied the input. These figures are historical reports only. The original case selection cannot be reconstructed from the report.

This release supplies a new deterministic test of 2,880 distinct endpoint pairs, with its own program and log. It also records a new local calculation from a fresh extraction of the supplied archive. The release measurements are listed separately in `README.md`. No theorem depends on the historical figures.
