# GST v3.25 · Preprint · Verification checklist

Koji Okino · SD Lab LLC · 2026-12-13  
DOI 10.5281/zenodo.25125069

The preprint uses five inputs from the v3.24 release. Distinguish proofs checked by reading, results reproduced with the supplied programs and calculations reconstructed separately. The tests share finite inputs. Independent scientific verification is pending.

1. **Setting and Proposition 1.** Check the common graded background, the persistence of ordinal slots under substitution and the distinction between the local rewrite distance and the undirected cover distance. Does the two-block threshold follow for both digits? Check the failed prediction of 28 on the nongraded example.
2. **Individual distances.** For each of the 298 class and endpoint choices, verify that a single shortest local walk works for every cut pair. Check both endpoints of a substituted segment, the length change, and the case where a short path is an input.
3. **Simultaneous attainment.** Check the relaxation allowing swaps of labels at one position, the removal of two swaps of a pair by interchanging their intervening roles and the return to legal shuffles. Check the 64 penalties in Figure 2, the two distances with 54 inversions, and the stationary token.
4. **Block permutations.** Check the exact running minimum in the definition of each local cost. Test the filtered cover graph condition including the five intervals with three lengths. In the signed sum check both length-changing substitutions, telescoping and disjoint charging to inverted position pairs.
5. **Theorem 4.** Check all equality cells of the two cut matrices and the necessity of opposite background blocks. Prove that a position cannot use both directions. Verify the two suffix bounds for short endpoints, negative, zero and positive t, and an empty background.
6. **Theorem 5.** Check the two upper bounds with matching paths even when an input is shorter than its interval height. Check the use of v3.24 for the positive local costs of nongraded intervals and the diagonal lists. Distinguish a diagonal pair being possible at height seven from its uniqueness at eight for digit 1.
7. **Counts.** Check that repeated lengths still refer to named positions, that equal endpoints at different vertices are counted separately, and that length-zero positions are never permuted. Reconstruct the height rows, ordered pair totals and the 10,160,640 pairs for nine unit positions. Distinguish distance 62 for a specified pair from diameter 98.
8. **Reproduction and records.** Check the five input digests, 62,838,682 ordered pairs, 100,457,060 class distances, 1,200 maximum and multiplicity checks, 768 packed placements and 341,088 block comparisons. Compare the PDF, three figures, Japanese proof, three references, metadata and manifest. Check that the two common paths at position 2 multiply counts within each of the 200 two-position groups. Compare the recomputed log digests with results/readback.json. The classes of tests can overlap.

Theorems 2 and 4 require matching graded background paths. Theorem 3 instead requires contiguous blocks in both inputs. Theorem 5 characterizes diametral pairs with matching projections at every position. Section 9 counts them.
