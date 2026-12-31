# Review record 34 and response · GST v3.20

Final version · 13 December 2026 · DOI 10.5281/zenodo.25124149

## Finding and response

Review record 34 concerns research draft 01. The report `literature_check_34.md` was read during finalization. It has 40,965 bytes and SHA-256 `68218cf6d40aceceba03e88231fee3ef0983c1f3af7bf7794213c9d9505bb897`. The report and the supporting review files remain in the author's review directories. It reports no counterexample, gap in the proof or numerical discrepancy.

**W1.** The reviewer observed that the description of the 9,800-state test overstated what it establishes. In `code/check_global.py`, the function `small_product` applies the product criterion to classify pairs and compares the totals with the formulas. It does not compute the interior components directly. The fifth paragraph of `discovery/README.md` now says “applies the product criterion” and distinguishes the 84-state direct test. Section 5 proves the criterion. The new supplementary test described below separately computes connectivity for every pair on the larger product.

The English paper and Japanese proof change only the version marking. The theorems, numerical results, scope and registration fields are unchanged. The original review predates the supplementary validation scripts.

## Evidence in the review report

The reviewer used separate programs with shared finite inputs and an earlier reconstruction of the cap tables. The following entries summarize the report. They distinguish calculations by the reviewer from arguments or distributed code examined by reading.

| Item | Evidence reported |
|---|---|
| 1. Unordered profiles | The finite check confirmed the active choices at every position, the overlap test for I and II and the disjointness of III. The 630-entry dictionary contains 593 regional vertices and 37 other reduced sets. The completeness of the inherited local lists remains a premise. |
| 2. Open intervals | For all 4,026 nonempty interiors, the components agreed with the classes of chains under proper replacements. Removing any one of the 771 chosen bridges split its own interval. The proof for general finite orders was read. |
| 3. Local classification | The reviewer recomputed all 593 violation sets, 1,110 covers, 5,729 intervals and 41,832 chains. The 771 disconnected cases, the 89 intervals of unequal lengths, the 17 minimal ones and all 28 edges of Figure 1 agreed. |
| 4. Block length | Allowing any rules within bounds two, three and four left 104, 15 and zero disconnected local chain graphs. At three, each of the six fourteen-element witnesses split into one and nine chains. The unrestricted lower bound was checked by reading the closure argument. |
| 5. Rule systems | Both rule conventions, all six concrete counts and both pairs of exponents agreed. Direct graph tests checked the product criterion on 84 states and on a separate three-factor product of 168 states. |
| 6. Lengths and pairs | Local supports were consecutive. Ordinary products for endpoint counts agreed coefficient by coefficient under disjoint addition and inclusion–exclusion. Shuffle products recovered the example multiplicities. |
| 7. Reconstruction | Separate calculations recovered eight example ranks and replayed four transformations of 2, 4, 30 and 48 changes. The reviewer read the supplied rank tests and rejection logic. |
| 8. Scope and documents | The reviewer checked the 175 inherited files against the original v3.19 ZIP, both earlier full-run files, the draft manifest, document tables, references, registration text and PDF metadata. The width transfer relies on the inherited decomposition. |

The reviewer did not execute the distributed programs, repeat the default rank samples or compute components on 9,800 states. Sections 10 and 11 of the review report describe corrections to the review utilities and the final control tests. Fifteen changes were detected as expected and two content-preserving changes passed. Those utilities were not rerun for this release.

## Checks performed during finalization

- The original draft ZIP and PDF matched the supplied sizes and SHA-256 digests. The 217 manifest entries passed and the PDF inside the ZIP matched the standalone file. The 175 inherited inputs were compared byte for byte with the final v3.19 archive. The research programs, main run script, inherited inputs, data, examples and original manuscript checker comprise 204 files unchanged from the draft.
- The default replay and the optional full replay were run separately. Their records are in `results/final_replay.*` and `results/final_replay_full.*`. The default output matches the draft log. The full output contains the v3.19 full log between the initial v3.20 hash check and the v3.20 calculations. These runs include 1,803 permuted pair ranks, 9,786 history ranks, 18 additional transformations and 16 rejected inputs.
- `validation/check_interiors.py` reconstructs the local paths from cell inclusion. For a bound on both sides of a change, it groups paths with matching retained prefixes and suffixes, including the two block endpoints. This allows every admissible replacement. The numbers of local failures were 104, 15 and zero. On 84 states the full interval split into 50 and 765 chains at bound three and one component of 815 at bound four. A separate pairwise comparison of common prefixes and suffixes agreed on all 986 intervals at all three bounds.
- On the product of caps 0 and 5, the same supplementary program constructs strict upper and lower sets for the 9,800 states. For each comparable pair, it intersects the corresponding strict sets and traverses the induced undirected comparability graph. There were 54,550 empty interiors, 1,145,921 connected nonempty interiors and 85,737 interiors with two components. The calculated set of disconnected pairs and their interval sizes matched the prediction exactly. No bridge list or square criterion enters the traversal. As a control, omitting the bridge for 349 to 299 from the prediction in memory caused the comparison to fail while the measured count remained 85,737.
- `validation/check_path_order.py` compares selection and ranking against explicitly sorted paths in 65-coordinate embeddings. The comparison covered all 41,832 one-coordinate paths and all 6,984 paths on the 84-state product, including empty paths. The program also checked 1,786 pair ranks at the ends of the nonempty upper classes, including both sides of 489 internal boundaries. It uses the supplied source rows and tests the distributed indexing routines.
- All eight English tables, seven Japanese tables and Figure 1 agreed with the data. All eleven pages of the final PDF were rendered and inspected. The saved PDF matched the build in extracted text and rendering. The rendered body below the header matched the draft on every page. All three examples printed in the paper and the two additional README examples returned the expected results. The seven link targets were checked as strings. Online DOI resolution was not tested.

The review and release checks share the inherited mathematical premises. They are preparation checks. Independent scientific verification remains open. The proof gives a lower bound of four in the unrestricted order. The upper bound of four, the maximum spread of three and the counts are confined to the specified union.

## Original questions for research draft 01

1. **Unordered endpoints and downward closure.** Check Section 1 against v3.17–v3.19. Do the active reduced sets give unique matching even for upper endpoints shared by I and II? Is every intermediate profile in the same ideal? Verify the distinction between the 593 regional vertices and the 630 entries used in the inherited implementation.

2. **Open intervals and necessity.** Check Lemmas 1 and 2 for singleton, cover and longer intervals. Explain whether a proper rewrite always preserves at least one interior vertex and whether comparable interior vertices always extend to a common saturated chain. Test necessity and sufficiency of one bridge for each two-component interval, allowing both orientations of each rule.

3. **Complete local classification.** Recover the inclusion order from the cell sets or labels. Recheck 1,110 covers, 5,729 intervals and the 748, 5, 6, 6, 6 cases in Proposition 1. Distinguish 89 local intervals with unequal lengths from the 17 inclusion-minimal ones. Inspect the vertex IDs, edges and path multiplicities of both drawings.

4. **Optimal block length.** Verify the adjacent-exchange construction. Is a 3-step bound impossible even with arbitrary rules and with a reduced lower profile? In particular, try to bypass the distinction between the 3-step and 4-step chains of 349 → 299. Check why the lower bound passes to the unrestricted setting and why the proof gives no unrestricted upper bound.

5. **Minimum numbers and counts of systems.** Check the rule conventions separately. Recover the 771 reusable rules and the product of choices. Verify the square criterion for products of nontrivial intervals and the formula for exchanges with fixed backgrounds. Check all six concrete counts, both exponents and the 56,704,499,712,000 minimal non-graded profile intervals. Restrict II outside I only at the upper endpoint.

6. **Lengths and endpoint census.** Check additivity of shortest and longest lengths, sharpness at the three sources and absence of gaps at fixed ends. Recompute the ordinary products and compare the disjoint sum with inclusion–exclusion, including equality. Verify that products for counting histories instead require interleaving factors. Check the two maximum-spread examples and the distinct 84-state product.

7. **Reconstruction and changes.** Exercise the two index conventions after permuting both endpoint lists and at boundary ranks. Inspect the eight paths and four transformations. Check step validity, offsets after changing lengths, each swap or bridge, and the final path. Try a skipped cover, unequal endpoints and a nonterminal lower profile in terminal mode. Distinguish a length bound per replacement from the number of replacements.

8. **Scope and reproducibility.** Check the width transfer and the dependence on the inherited completeness results. Distinguish the default v3.20 run, the optional inherited v3.19 log, the separate document checks and any new runs. Compare the PDF, source, Japanese proof, metadata and checksums. Flag any overstatement about unrestricted results, distinct labels, review or scientific verification.
