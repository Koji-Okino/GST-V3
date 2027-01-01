# Review focus and disposition for GST v3.9

Date: 2026-12-12  
DOI 10.5281/zenodo.25073559

1. Reconstruct all 140 three-coordinate cells at s=62, B_3=8 by the row and
   triangle formulas. Check that they are saved-state sets, not initial-state
   multisets, and that all integer horizons and odd storage partners are covered.
2. Check the 1,137-node trace: 29,622 component orientations, 16,384 at the root,
   all child references and the child-label symmetry. Confirm that the inherited
   verifier checks complete enumeration rather than a solver status.
3. Check the embedding for every N>=155 and s=62..77, including the bijective
   state renaming at 76 and 77 and the earliest nonsingleton horizon 78.
4. Check the positive threshold proof: N<=154 implies m<=3 and B_3<=7; hidden
   m=2 cells are intervals; all eight m=3 codebooks work for earlier storage by
   restriction of eligible histories. Verify layer identification, codeword reuse,
   minimum full length and minimum public-horizon common length.
5. Check that the B_3=8,s=60 witness proves endpoint exactly 61 only on N=155,156.
   The universal endpoint is bounded by 57..61 and remains open.
6. Check the forced-triple argument: if a valid five-bit prefix had occupancy
   at most two everywhere, one appended bit would make all 45 states distinct,
   satisfying both size-36 cells as well. Check the 21/9/2 occupancy counts,
   explicit seven-bit table and conditional storage optimum. Do not identify
   seven bits with the unconstrained storage minimum, which is six.
7. Check graph coverage, exact candidate sets, frozen records, common lengths,
   one-extra-bit cells, source hashes and negative controls. Separate direct
   graph evolution from inherited jump controls. Prior version reviews do not
   independently verify these new results.

No claim is made for the optimum read excess with full storage restricted to
six bits, for seven-bit sufficiency on arbitrary larger rings, or for the
smallest obstruction across all storage times. Exploration timeouts are not
negative results. Independent scientific verification remains open.

## Disposition for release v3.9

The user supplied a summary of review record 23. It reports no mathematical
discrepancy and identifies one required wording correction (W1) in PROOF_ja.md.
W1 is corrected by invoking Theorem 1 for impossibility at any record length,
in agreement with the existing English argument. Optional observation O1 is
confirmed directly from the table and added to both proof texts: T_{8,1}
needs only six read bits for this code, whereas T_{7,0} and T_{8,0} need seven.
The reference API and the theorem statements are unchanged.

The original record 23 and its checking programs were not supplied with these
attachments. Their reported results were not independently rerun here. The
review and all reproduction runs are preparation-side work; independent
scientific verification remains open. See REVISION.md for the actual checks.
