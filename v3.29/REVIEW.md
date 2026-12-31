# Review of GST v3.29 · Final release

DOI 10.5281/zenodo.25149677

## Supplement 01 for the final release

Review record 43 reported no new mathematical finding. Its presentation note R1 is addressed in the one-mark paragraph of Section 6 by displaying the subtraction as minimum cost minus the parenthesized sum. Check this rendering in the final English PDF.

The draft handoff mentioned 41,730,048 nine-row comparisons but included no program or result for them. The final package now includes a newly written check and a new execution record: code/nine_rows.py, code/nine_rows.cpp, results/nine_rows.log and results/nine_rows.json. It selects all nine local digits before searching and compares all entries with results/scores.bin. This does not authenticate the missing historical run. Please examine the added check as a supplementary shared-input comparison.

The standard run, complete certificate regeneration, all thirteen direct split checks, and the GST v3.26 solver on all 260 examples were repeated for the release. See RELEASE.md and the measurement records. Theorems and existing finite certificates are unchanged. Confirm the final manifest and equality of the standalone and enclosed English PDFs, then issue supplement 01. Independent scientific verification remains open.

## Original review scope

The central assertion fixes both full histories before choosing any rule digit. A different maximizer for each system would be a weaker conclusion. Please distinguish mathematical gaps from errors in a checking program or in the presentation.

1. **Domain and inherited formulas, Sections 1 and 4.** Check event eligibility, the cancellation of K, the maximization over exact minimum levels and the use of GST v3.27 for crossing minima. Check that the capacity 41 is applied only to the five intervals in ideal III at position 6. Other intervals use a zero slope.
2. **Coverage, Section 4.** Reconstruct the 89 union graphs from the five inputs, including the common internal setting for both connector costs. Verify 639,158 cases, the 636,611 weighted proofs and all 2,547 remaining cases. Check ordered counts, the diagonal and the end of the byte stream.
3. **Lemma 1, Section 5.** For every remaining pair confirm the level H−1, the single-option H graph and its shortest walk. Evaluate every crossing entry. Derive the two selected cuts from the level minima and verify the excess of one. Distinguish a shortest walk restricted to height H from a shortest walk visiting H−1.
4. **Lower bound, Section 6.** Justify the relaxed unit-price graph and the two labeled cuts. Verify the edge inequalities of the endpoint potentials. Check that the affine argument applies to every fixed route, and that the 13 splits are realizable with the displayed capacities. Compare the optional sparse calculation. Check the single-mark upper bound of eight.
5. **Theorems 1 and 2, Sections 2, 3 and 7.** Verify the visited-level bit, the six active rows, the 512 settings and the extension counts. Check that the same column for paths 2 and 139 always reaches the row maximum. Confirm the five necessary rows, four counts, exact distance 575 and the two-row condition for 43.
6. **Theorem 3, Section 8.** Compare exact sets of maximizing columns. Check the 78 sets, 97 value-set combinations, 139,324 incidences and six necessity examples. Confirm that row 736 can preserve the value and enlarge the set from 252 to 504 by inclusion. A column with score below 39 has a bound only.
7. **Theorems 4 and 5, Sections 9 and 10.** Compare the 20 common columns with the vertex conditions. Check the fixed placements, all 260 examples and the two explicit walks excluding the outer multiplicities. Distinguish the all-zero values 39 for paths 2 and 138 and 41 for paths 2 and 139. The sharp range is stated for one pair and two specified marks.
8. **Distribution and scope, Section 11.** Check the English and Japanese texts, metadata, figures, manifest, PDF equality, solver comparisons and log receipts. Record which programs you ran. Separate reproduction using shared inputs from independent scientific verification. Keep the two-retained-record case and the unrestricted placement classification open.
