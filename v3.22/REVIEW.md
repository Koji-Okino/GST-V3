# GST v3.22 · Verification checklist

DOI 10.5281/zenodo.25124176 · 13 December 2026

Distinguish proofs read, supplied routines executed and calculations rebuilt from definitions. Record the inputs shared by any two checks. Please flag any gap that could change a maximum or an equality case.

1. **Inherited model.** Check the mapping from unordered profiles to positions, closure, numbering and minimum systems. Compare the 238 inherited files with the final v3.21 archive and identify exactly which conclusions are inherited.
2. **Grouping with a shorter prefix.** Test the exchange cost for an arbitrary interleaving. Check the inverse of the last shortening move, the need for B after restoration, the integer rounding and the derivation of Km greater than Q in Lemma 2.
3. **Focal intervals.** Reconstruct the four forced components of 571 to 443 and both components of 584 to 443. Check the uniform connecting edges, all 17 plus one exceptional pairs and every option in the prefix certificates. Test the two sufficient thresholds without assuming sharpness.
4. **Maxima and equality.** Check the deficient-height bounds, both types of background, the loss for shorter inputs, and the lower bound using vertices 381 and 356. Determine whether any further endpoint pair attains the maximum in II or III.
5. **Counting and local scans.** Count the two disjoint background families, their reduced subsets and the system multiplicities. Recompute the 16,384 local graphs and distinguish all-path diameter from maximum distance between two long paths.
6. **One marked cut.** Examine whether every local and exchange move projects correctly when a graded background block splits. Check the minimum over names argument, lifting a shortest path, and the restriction on admissible lengths.
7. **Distances and witnesses.** Rebuild the 3,780 states and the crossing-count calculation. Replay the six lists, check the minimum lengths visited, and test the necessity of 1,008 exchanges and 78 local moves on every shortest unrestricted route for the fixed block example.
8. **Scope and records.** Compare English and Japanese proofs, diagrams, registration text, references and log coverage. Check the transfer to each fixed width of at least seven and the distinction between a fixed system, arbitrary short replacements and unrestricted profiles.

## Evidence for the release

- Items 1 and 4 use the recovery and closure arguments of Sections 1 and 8 and inherited facts from v3.18–3.21. The 238 inherited files were compared against the separate v3.21 release archive. The full command reruns the inherited calculations.
- Items 2 and 3 combine a proof for arbitrary interleavings with finite prefix certificates. The separate `validation/links.py` checks every option and every context of the active rows. Each row connects one fixed pair of forced components. The numerical thresholds are sufficient.
- Item 5 uses coefficient convolution, a second integer evaluation and two enumerations of the local assignments. The product comparison is a theorem about these backgrounds. Its proof does not enumerate the product graphs individually.
- Items 6 and 7 use projection and lifting. Section 11 now gives the equality argument by averaging over all 41 names. The additional `validation/equality.py` propagates all optimal triples of crossing count, local cost and minimum focal length in the marked graph. The proof explains why these constrain every shortest route in the original graph.
- Item 8 uses the width transfer, the document checks, the PDF inspection and the record checks described in `README.md`. The registration field can be checked separately with `validation/description.py`.

## Review status

The preparation review of the input found no discrepancy affecting a theorem or a numerical result. Section 11 spells out the move counts, and a separate test enforces the single component pair for each option. These clarifications preserve the claims and the original certificate files. The checks share finite inputs. Independent scientific verification remains pending.
