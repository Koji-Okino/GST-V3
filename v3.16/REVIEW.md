# GST v3.16 verification checklist

2026-12-13 · DOI 10.5281/zenodo.25107710

Please distinguish mathematical implications, finite computations, inherited assumptions and any checks that were not performed. The seven questions below can be investigated separately.

1. **Object counted.** Reconstruct the 45 states and 140 cells. Does minimum size force pairwise incomparable violation sets, including inequality? Check that multiplying record counts needs no factorial and that no label or state symmetry is divided out. Verify both query bounds and the claim for one fixed canonical word.

2. **One-record enumeration.** Derive the binary split capacity from the deadline of each cell. Check sufficiency at the deadline, the empty and singleton blocks, left/right multiplicity, future incidence classes and the second enumeration by component orientations. Do all 138 ordinary counts agree, with 78 distinct values? Explain why a positive requirement gives an exact set for reduced records only.

3. **Length transfer.** Check the forced singleton violation at cell 139 before any reduction. Inspect cells 137 and 138, the pair and triple terminal weights, and all coefficients of the exceptional polynomial. Verify the exponent 2964, the degree-six identity and the seven-bit factor. Does the formula hold for an arbitrary collection of minimum profiles even if reduction is optional?

4. **Weighted profiles.** Rebuild the 46 fixed and 19 selected ordinary records using the v3.15 product. Check zero weights, the 49-test recursion, the 23-test inclusion–exclusion with 8,676 merged terms and the six free groups, including Q14. Compare all 36 coefficients, the odd 190-digit factor, both tie counts, first and last indices, the violation totals at each extreme, the two modes and the least-cost probability.

5. **All repairs at maximum retention.** Check the distinction between original IDs and dictionary IDs. Recover the 36 uncovered queries and 44-cell union. Verify the exact total, the eight nine-violation sets, their two different multiplicities, and the fraction 11/271779840. Check why just the added record receives free suffixes.

6. **Nonunique reduction.** Check uniqueness for each retained record and containment for each of the eight possible reductions of the addition. Compare all 27 positive counts, inversion and direct cell marks. Verify the removal of states 8 and 16, the factor 420, the three impossible statuses and the joint law. Test the 42-violation example against the original cells and all eight v3.15 indices. Consider the consequences for unrestricted counting.

7. **Constructive access and evidence.** Check the weighted interval lengths, digit order, exceptional suffix selection, first and last indices and invalid inputs. Examine all 24 repair examples. Check the 55 inherited files, six inherited tests, resource record, paper and registration metadata. Separate checks of representative graphs from claims about newly counted assignments. Note any gaps, including untested implementation assumptions.

A review of the supplied finite inputs and matching implementations is distinct from independent scientific verification.


## Scope of the accompanying results

The 23-test enumeration factors the 2,288,053,248 profiles into 458,344 feasible choices and 4,992 free choices. The counts of tied profiles are 32 × 128 at the minimum and 192 × 128 at the maximum. A separate recurrence with 49 tests checks both counts, the endpoint indices and the violation totals.

The first profile attaining the minimum and the last attaining the maximum are representatives. The rank ranges in `data/extrema.json` give endpoints. They do not assert that all intervening profiles attain the same extreme.

The implementation checks cover 1,000 weighted intervals, 12 labelled covers, nine repairs and 12 rejected indices. A separate inverse calculation tests 414 ordinary and nine exceptional record indices. The optional search for the original 24 examples is distinct from the direct verification of their labels. Replaying inherited proof certificates needs no SAT solver.

The exact number of all six-bit minimum covers with reduction optional remains open. None of the implementation checks constitutes independent scientific verification.
