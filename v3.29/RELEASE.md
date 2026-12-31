# GST v3.29 final release

Koji Okino · SD Lab LLC · 14 December 2026  
DOI 10.5281/zenodo.25149677

## Changes from research draft 01

1. Addressed presentation note R1 in review record 43. Section 6 now explicitly subtracts the parenthesized quantity rho_h + 41 M_h(e) from the minimum cost. The Japanese proof already specified that subtraction.
2. Changed the release status and PDF filename. Rebuilt and inspected the English PDF. The archive contains no Japanese PDF.
3. Added a new supplementary check over all 16,384 full nine-row settings and all 2,547 remaining pairs, giving 41,730,048 comparisons. Its code, log, and resource receipt are included. The prior handoff's numerical claim was not supported by a distributed program or log; this release does not certify that historical execution.
4. Repeated the standard verification, complete certificate regeneration, 33,111 direct two-cut comparisons, and all 260 comparisons with the final GST v3.26 distance program. Updated the execution receipts and manifest.

The theorem statements, five inherited tables, upper certificate, candidate list, score array, classification tables, and 260 examples are unchanged. The final source adds the supplementary comparison to Section 11; it does not add a theorem. The paper has five theorems, one lemma and three figures. It cites only the three direct proof dependencies, GST v3.26, v3.27 and v3.28.

## Review record 43

The supplied record reports no new mathematical finding. It reports matching checks on the upper witnesses, all thirteen splits, system-dependent scores, crossing minima, maximizing sets, universal pairs and multiplicity boundaries. It distinguishes those shared-input checks from independent scientific verification. The record itself is not republished in this archive. Its exact filename, size and SHA-256 are retained in results/release.json.

The final release repeats the distributed verification programs that the record had not executed, including certificate regeneration and the older distance solver. The additional nine-row check shares the graph builder and finite input tables with the primary computation. None of these checks is represented as independent scientific verification.

## Files for supplement 01

Review the corrected formula in Section 6; the new nine-row programs and their output; the final source/PDF correspondence; and the manifest and readback receipt. REVIEW.md contains the original eight review points and the supplement handoff. results/release.json records source digests and unchanged payload identities. The final readback record excludes only itself and the manifest from its payload digest.
