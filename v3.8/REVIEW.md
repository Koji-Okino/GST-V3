# Review record and scope for GST v3.8

Date: 2026-12-12  
DOI 10.5281/zenodo.25073539

1. Check the fixed-history laminar argument: evolution merges fibers, eligibility
   for a fixed d is a fixed subset, and every future horizon is covered by the
   finite event reduction. Confirm that no actual history enters the encoder.
2. Check the classical two-matching bisection proof and its recursive use inside
   prefix classes. In particular, justify the ceiling identity, global length,
   singleton cells, and the distinction between globally injective storage and
   storage constrained only by the listed cells.
3. Check the GST layer decomposition at storage 56 and 57, reuse of codewords
   between visible-first and hidden-first layers, the full-record lower bound
   from the terminal d=0 cell, and all common-horizon lengths. The balancing
   lemma itself is classical; do not treat it as a new discrepancy theorem.
4. Reconstruct the 45-state / 146-cell input by row and triangle formulas and
   check the 726-node / 7,888-orientation certificate. Check all 2,048 root
   orientations after fixing the first component; do not use a solver status
   as a substitute for the finite proof trace.
5. Check the embedding for every N>=155 and every storage time 64..77. At 76
   and 77 only second-coordinate value zero is hidden, so the renaming must be
   bijective. Verify the first supporting horizon is 78, and separately check
   why full-checkpoint-assisted initial recovery still holds through 77.
6. Distinguish six complete initial families from five fixed-word coordinate
   families, direct lane evolution from inherited exact jump controls, and
   independently implemented checking from independent scientific verification.
7. Check the claims of scope: the endpoint is bounded by 57..63, not identified;
   the abstract three-family triangle is not a GST storage-58 obstruction; the
   reference enumeration limit of 4,096 is not a bound on the existence theorem.

## Received review summary (record 22)

The user supplied a review summary dated 2026-12-12 for research draft 01.
The summary reports no mathematical discrepancy in the four requested focus
areas. It reports 304 fixed-history laminar families, 46 nonlaminar unions
among 60 two-history pairs, 112 codebooks and 8,587 cells without violations,
and a separate recursion confirming incompatibility of the 146-cell instance.
It also reports 182 embedding cases across B_3=8..20 and storage 64..77,
with the state renaming bijective at 76 and 77 but not at 78.

These statements describe the supplied summary. The original record 22 and
its 24 companion files were not supplied with this release and were not
re-executed here. The summary explicitly says that the research programs were
not run in that review and that it was author-side checking, not independent
scientific verification. A separate brute-force method stopped at its
2,000,000-node resource guard and supplies no conclusion. Its first mutation
control attempt failed because of its own design; the reported corrected
attempt detected all 18 intended defects.

W1 and W2 were addressed as documented in RELEASE_NOTES.md. O1 was addressed
by correcting both table-command behavior and its description. The manuscript
was rebuilt; delivered PDF metadata is assessed separately in CHECKS.txt.
The review's mathematical conclusions concern draft 01, not a subsequent
independent examination of the release changes. The final-release commands
were freshly run by the preparing side; see reproduction/ and CHECKS.txt.

Independent scientific verification remains open. The v3.7 review report is
not counted as a review of the new v3.8 results.
